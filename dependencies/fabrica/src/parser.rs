//! Reading a setup.
//!
//! A port of `configuration_parser.hpp`. This belongs to the framework, not
//! to any model: every model asks for its parameters the same way, with a
//! default for anything the setup is silent about, and optional bounds.
//!
//! ```ignore
//! let mass = configuration.get("chassis.m", 800.0);
//! let bias = configuration.get_bounded("brakes.r_bias", 0.5, 0.0, 1.0)?;   // refuses
//! let ratio = configuration.get_clamped("aero.C_d", 1.0, Some(0.0), None); // pulls in
//! ```
//!
//! Values are kept by kind — scalars, integers, vectors, matrices, strings,
//! string lists — so a setup that gives a vector where a number is wanted is
//! a mistake rather than a silent zero.
//!
//! Every key asked for is remembered, with what it resolved to, which is what
//! lets a run report the configuration it actually used rather than the file
//! it was handed.

use crate::logging::Logger;
use std::collections::BTreeMap;
use std::fmt;

/// Why a setting could not be used.
#[derive(Clone, Debug, PartialEq)]
pub enum ConfigurationError {
    /// The value lies outside bounds that were required, not merely wished
    /// for.
    OutOfBounds { key: String, value: String, low: String, high: String },
    /// The setup could not be read.
    Malformed { reason: String },
}

impl fmt::Display for ConfigurationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ConfigurationError::OutOfBounds { key, value, low, high } => write!(
                f,
                "the value for `{key}` ({value}) is outside the required bounds [{low}, {high}]"
            ),
            ConfigurationError::Malformed { reason } => {
                write!(f, "the setup could not be read: {reason}")
            }
        }
    }
}

impl std::error::Error for ConfigurationError {}

/// A setup, flattened to dotted names and kept by kind.
#[derive(Clone, Default)]
pub struct ConfigurationParser {
    scalars: BTreeMap<String, f64>,
    integers: BTreeMap<String, i64>,
    booleans: BTreeMap<String, bool>,
    vectors: BTreeMap<String, Vec<f64>>,
    matrices: BTreeMap<String, Vec<Vec<f64>>>,
    strings: BTreeMap<String, String>,
    string_vectors: BTreeMap<String, Vec<String>>,
    /// Every key asked for, and what it resolved to.
    searched: std::cell::RefCell<BTreeMap<String, String>>,
    /// The text it was built from.
    setup: String,
    logger: Logger,
}

impl fmt::Debug for ConfigurationParser {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "ConfigurationParser({} settings, {} asked for)",
            self.len(),
            self.searched.borrow().len()
        )
    }
}

impl ConfigurationParser {
    pub fn new() -> Self {
        Self::default()
    }

    /// Read a setup from JSON.
    pub fn from_json(text: &str) -> Result<Self, ConfigurationError> {
        let mut parser = Self { setup: text.to_string(), ..Default::default() };
        let mut reader = Reader { bytes: text.as_bytes(), at: 0 };
        reader.skip_space();
        reader
            .expect(b'{')
            .and_then(|()| reader.object("", &mut parser))
            .map_err(|reason| ConfigurationError::Malformed { reason })?;
        Ok(parser)
    }

    /// Send this parser's warnings somewhere.
    pub fn set_logger(&mut self, logger: Logger) {
        self.logger = logger;
    }

    /// The text the setup was read from.
    pub fn setup_string(&self) -> &str {
        &self.setup
    }

    /// How many settings it holds.
    pub fn len(&self) -> usize {
        self.scalars.len()
            + self.integers.len()
            + self.booleans.len()
            + self.vectors.len()
            + self.matrices.len()
            + self.strings.len()
            + self.string_vectors.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Every key asked for, and what it resolved to.
    ///
    /// A model's `parametrise` walks every parameter it has, so this is the
    /// configuration the run actually used — including the defaults, which
    /// the setup file does not record.
    pub fn searched_parameters(&self) -> BTreeMap<String, String> {
        self.searched.borrow().clone()
    }

    pub fn clear_searched_parameters(&self) {
        self.searched.borrow_mut().clear();
    }

    /// Every name the setup holds, sorted.
    pub fn names(&self) -> Vec<String> {
        let mut names: Vec<String> = self
            .scalars
            .keys()
            .chain(self.integers.keys())
            .chain(self.booleans.keys())
            .chain(self.vectors.keys())
            .chain(self.matrices.keys())
            .chain(self.strings.keys())
            .chain(self.string_vectors.keys())
            .cloned()
            .collect();
        names.sort();
        names
    }

    // ---- reading ---------------------------------------------------------

    /// A number, or the default.
    pub fn get(&self, key: &str, default: f64) -> f64 {
        let value = self
            .scalars
            .get(key)
            .copied()
            .or_else(|| self.integers.get(key).map(|v| *v as f64));
        self.record(key, value, default)
    }

    /// A number, with a warning when the setup is silent.
    pub fn get_or_warn(&self, key: &str, default: f64) -> f64 {
        if !self.scalars.contains_key(key) && !self.integers.contains_key(key) {
            self.logger
                .print_with(|| format!("`{key}` is not in the setup; using {default}"));
        }
        self.get(key, default)
    }

    /// A number pulled inside bounds, with a warning if it had to be.
    ///
    /// This is the forgiving form: a setup slightly out of range still runs.
    pub fn get_clamped(
        &self,
        key: &str,
        default: f64,
        low: Option<f64>,
        high: Option<f64>,
    ) -> f64 {
        let value = self.get(key, default);
        let mut clamped = value;
        if let Some(low) = low {
            clamped = clamped.max(low);
        }
        if let Some(high) = high {
            clamped = clamped.min(high);
        }
        if clamped != value {
            self.logger.print_with(|| {
                format!("`{key}` was {value}, outside its bounds; using {clamped}")
            });
            self.searched.borrow_mut().insert(key.to_string(), format!("{clamped} (clamped)"));
        }
        clamped
    }

    /// A number that must be inside bounds, or the setup is wrong.
    ///
    /// This is the strict form: a value out of range stops the run rather
    /// than being quietly adjusted.
    pub fn get_bounded(
        &self,
        key: &str,
        default: f64,
        low: f64,
        high: f64,
    ) -> Result<f64, ConfigurationError> {
        let value = self.get(key, default);
        if value < low || value > high {
            return Err(ConfigurationError::OutOfBounds {
                key: key.to_string(),
                value: value.to_string(),
                low: low.to_string(),
                high: high.to_string(),
            });
        }
        Ok(value)
    }

    pub fn get_integer(&self, key: &str, default: i64) -> i64 {
        let value = self
            .integers
            .get(key)
            .copied()
            .or_else(|| self.scalars.get(key).map(|v| *v as i64));
        self.record(key, value, default)
    }

    pub fn get_bool(&self, key: &str, default: bool) -> bool {
        let value = self.booleans.get(key).copied();
        self.record(key, value, default)
    }

    pub fn get_vector(&self, key: &str, default: &[f64]) -> Vec<f64> {
        let value = self.vectors.get(key).cloned();
        let found = value.is_some();
        let result = value.unwrap_or_else(|| default.to_vec());
        self.note(key, &format!("[{} values]", result.len()), found);
        result
    }

    pub fn get_matrix(&self, key: &str, default: &[Vec<f64>]) -> Vec<Vec<f64>> {
        let value = self.matrices.get(key).cloned();
        let found = value.is_some();
        let result = value.unwrap_or_else(|| default.to_vec());
        self.note(key, &format!("[{} rows]", result.len()), found);
        result
    }

    pub fn get_string(&self, key: &str, default: &str) -> String {
        let value = self.strings.get(key).cloned();
        let found = value.is_some();
        let result = value.unwrap_or_else(|| default.to_string());
        self.note(key, &result, found);
        result
    }

    pub fn get_string_vector(&self, key: &str, default: &[String]) -> Vec<String> {
        let value = self.string_vectors.get(key).cloned();
        let found = value.is_some();
        let result = value.unwrap_or_else(|| default.to_vec());
        self.note(key, &format!("[{} entries]", result.len()), found);
        result
    }

    // ---- writing, for a setup built in code ------------------------------

    pub fn set(&mut self, key: &str, value: f64) -> &mut Self {
        self.scalars.insert(key.to_string(), value);
        self
    }

    pub fn set_integer(&mut self, key: &str, value: i64) -> &mut Self {
        self.integers.insert(key.to_string(), value);
        self
    }

    pub fn set_bool(&mut self, key: &str, value: bool) -> &mut Self {
        self.booleans.insert(key.to_string(), value);
        self
    }

    pub fn set_vector(&mut self, key: &str, value: Vec<f64>) -> &mut Self {
        self.vectors.insert(key.to_string(), value);
        self
    }

    pub fn set_matrix(&mut self, key: &str, value: Vec<Vec<f64>>) -> &mut Self {
        self.matrices.insert(key.to_string(), value);
        self
    }

    pub fn set_string(&mut self, key: &str, value: &str) -> &mut Self {
        self.strings.insert(key.to_string(), value.to_string());
        self
    }

    /// Record what a key resolved to, and return it.
    fn record<T: Copy + fmt::Display>(&self, key: &str, found: Option<T>, default: T) -> T {
        let value = found.unwrap_or(default);
        self.note(key, &value.to_string(), found.is_some());
        value
    }

    fn note(&self, key: &str, value: &str, found: bool) {
        let text = if found { value.to_string() } else { format!("{value} (default)") };
        self.searched.borrow_mut().insert(key.to_string(), text);
    }
}

/// A reader for the JSON a setup file contains.
struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn skip_space(&mut self) {
        while self.at < self.bytes.len() && self.bytes[self.at].is_ascii_whitespace() {
            self.at += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.at).copied()
    }

    fn expect(&mut self, byte: u8) -> Result<(), String> {
        self.skip_space();
        if self.peek() == Some(byte) {
            self.at += 1;
            Ok(())
        } else {
            Err(format!(
                "expected `{}` at byte {}, found {}",
                byte as char,
                self.at,
                self.peek()
                    .map(|b| format!("`{}`", b as char))
                    .unwrap_or_else(|| "the end".into())
            ))
        }
    }

    fn string(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let start = self.at;
        while self.at < self.bytes.len() && self.bytes[self.at] != b'"' {
            self.at += 1;
        }
        let text = String::from_utf8_lossy(&self.bytes[start..self.at]).into_owned();
        self.expect(b'"')?;
        Ok(text)
    }

    fn number(&mut self) -> Result<f64, String> {
        self.skip_space();
        let start = self.at;
        while self.at < self.bytes.len()
            && matches!(self.bytes[self.at], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E')
        {
            self.at += 1;
        }
        let text = std::str::from_utf8(&self.bytes[start..self.at]).map_err(|e| e.to_string())?;
        text.parse::<f64>().map_err(|_| format!("`{text}` is not a number, at byte {start}"))
    }

    /// Whether a number was written as a whole number, which decides whether
    /// it is kept as an integer or as a scalar.
    fn looks_whole(text: &str) -> bool {
        !text.contains('.') && !text.contains('e') && !text.contains('E')
    }

    fn object(&mut self, prefix: &str, out: &mut ConfigurationParser) -> Result<(), String> {
        loop {
            self.skip_space();
            if self.peek() == Some(b'}') {
                self.at += 1;
                return Ok(());
            }
            let key = self.string()?;
            let name = if prefix.is_empty() { key } else { format!("{prefix}.{key}") };
            self.expect(b':')?;
            self.skip_space();

            match self.peek() {
                Some(b'{') => {
                    self.at += 1;
                    self.object(&name, out)?;
                }
                Some(b'[') => self.array(&name, out)?,
                Some(b't') | Some(b'f') => {
                    let value = self.peek() == Some(b't');
                    self.at += if value { 4 } else { 5 };
                    out.booleans.insert(name, value);
                }
                Some(b'"') => {
                    let value = self.string()?;
                    out.strings.insert(name, value);
                }
                Some(b'n') => {
                    // `null`: the setup says nothing, so the default stands.
                    self.at += 4;
                }
                _ => {
                    let start = self.at;
                    let value = self.number()?;
                    let text = std::str::from_utf8(&self.bytes[start..self.at]).unwrap_or("");
                    if Self::looks_whole(text) {
                        out.integers.insert(name, value as i64);
                    } else {
                        out.scalars.insert(name, value);
                    }
                }
            }

            self.skip_space();
            if self.peek() == Some(b',') {
                self.at += 1;
            }
        }
    }

    /// An array: of numbers, of strings, or of arrays.
    fn array(&mut self, name: &str, out: &mut ConfigurationParser) -> Result<(), String> {
        self.expect(b'[')?;
        self.skip_space();

        match self.peek() {
            Some(b']') => {
                self.at += 1;
                out.vectors.insert(name.to_string(), Vec::new());
            }
            Some(b'[') => {
                let mut rows = Vec::new();
                loop {
                    self.skip_space();
                    if self.peek() == Some(b']') {
                        self.at += 1;
                        break;
                    }
                    self.expect(b'[')?;
                    let mut row = Vec::new();
                    loop {
                        self.skip_space();
                        if self.peek() == Some(b']') {
                            self.at += 1;
                            break;
                        }
                        row.push(self.number()?);
                        self.skip_space();
                        if self.peek() == Some(b',') {
                            self.at += 1;
                        }
                    }
                    rows.push(row);
                    self.skip_space();
                    if self.peek() == Some(b',') {
                        self.at += 1;
                    }
                }
                out.matrices.insert(name.to_string(), rows);
            }
            Some(b'"') => {
                let mut values = Vec::new();
                loop {
                    self.skip_space();
                    if self.peek() == Some(b']') {
                        self.at += 1;
                        break;
                    }
                    values.push(self.string()?);
                    self.skip_space();
                    if self.peek() == Some(b',') {
                        self.at += 1;
                    }
                }
                out.string_vectors.insert(name.to_string(), values);
            }
            _ => {
                let mut values = Vec::new();
                loop {
                    self.skip_space();
                    if self.peek() == Some(b']') {
                        self.at += 1;
                        break;
                    }
                    values.push(self.number()?);
                    self.skip_space();
                    if self.peek() == Some(b',') {
                        self.at += 1;
                    }
                }
                out.vectors.insert(name.to_string(), values);
            }
        }
        Ok(())
    }
}
