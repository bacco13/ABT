//! Where a model's messages go.
//!
//! A port of `logging.hpp`. A model does not know whether anything is
//! listening: it prints, and a host that wants the messages sets a callback —
//! from Python, from a simulation's own log, or not at all.

use std::sync::Arc;

/// What a message is handed to.
pub type Callback = Arc<dyn Fn(&str) + Send + Sync>;

/// A logger with a callback that can be set, replaced or taken away.
///
/// Silent by default: with no callback, printing costs a branch and nothing
/// else, which is what lets a model log freely in a real-time loop.
#[derive(Clone, Default)]
pub struct Logger {
    callback: Option<Callback>,
}

impl Logger {
    pub fn new() -> Self {
        Self::default()
    }

    /// Send messages to `callback`.
    pub fn set_callback(&mut self, callback: impl Fn(&str) + Send + Sync + 'static) {
        self.callback = Some(Arc::new(callback));
    }

    /// Send messages to the same place as another logger.
    pub fn share(&mut self, callback: Option<Callback>) {
        self.callback = callback;
    }

    /// The callback, for passing to a submodel.
    pub fn callback(&self) -> Option<Callback> {
        self.callback.clone()
    }

    /// Stop sending messages anywhere.
    pub fn disable(&mut self) {
        self.callback = None;
    }

    /// Whether anything is listening.
    pub fn is_enabled(&self) -> bool {
        self.callback.is_some()
    }

    /// Print one message, if anything is listening.
    pub fn print(&self, message: &str) {
        if let Some(callback) = &self.callback {
            callback(message);
        }
    }

    /// Print a message that costs something to build, only if it will be
    /// seen.
    ///
    /// The closure is not called when no callback is set, so a formatted
    /// message in a hot loop costs nothing when nobody is listening.
    pub fn print_with(&self, message: impl FnOnce() -> String) {
        if let Some(callback) = &self.callback {
            callback(&message());
        }
    }
}

impl core::fmt::Debug for Logger {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Logger({})", if self.is_enabled() { "listening" } else { "silent" })
    }
}
