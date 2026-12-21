//! Polynomials, and their derivatives.
//!
//! A port of `OneDimensionalPolynomial` and `TwoDimensionalPolynomial`. These
//! are what a reduced model's generated code calls: the dependent coordinates
//! and every partial derivative come from a polynomial fitted offline, so the
//! model carries no constraint solve at run time.
//!
//! Coefficients are in ascending order — `c[i]` multiplies `x^i` — and
//! evaluation is by Horner's method from the top, as the C++ does. The
//! derivative coefficients are formed once, when the polynomial is built, so
//! `DerivativeAt` costs no more than `At`.
//!
//! Evaluation is generic in its argument: a polynomial of `f64` coefficients
//! evaluates at a plain number or at an active value, and in the second case
//! the derivative comes out with it. That is how the C++ templates `At` on
//! `U` rather than on the coefficient type.

use prodeodiff::Scalar;

/// A polynomial in one variable.
#[derive(Clone, Debug, PartialEq)]
pub struct OneDimensionalPolynomial<S: Scalar> {
    coefficients: Vec<S>,
    first: Vec<S>,
    second: Vec<S>,
}

impl<S: Scalar> Default for OneDimensionalPolynomial<S> {
    fn default() -> Self {
        Self::new(vec![S::ZERO])
    }
}

impl<S: Scalar> OneDimensionalPolynomial<S> {
    /// From coefficients in ascending order: `c[0] + c[1] x + c[2] x² + ...`
    ///
    /// # Panics
    ///
    /// If given no coefficients, as the C++ throws `invalid_argument`.
    pub fn new(coefficients: Vec<S>) -> Self {
        assert!(!coefficients.is_empty(), "polynomial coefficients cannot be empty");
        let first = differentiate(&coefficients);
        let second = differentiate(&first);
        Self { coefficients, first, second }
    }

    /// The coefficients, ascending.
    pub fn coefficients(&self) -> &[S] {
        &self.coefficients
    }

    /// The degree: one less than the number of coefficients.
    pub fn degree(&self) -> usize {
        self.coefficients.len() - 1
    }

    /// The value at `x`.
    #[inline]
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner(&self.coefficients, x)
    }

    /// The first derivative at `x`.
    #[inline]
    pub fn derivative_at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner(&self.first, x)
    }

    /// The second derivative at `x`.
    #[inline]
    pub fn second_derivative_at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner(&self.second, x)
    }
}

/// Horner's method, from the highest coefficient down.
#[inline]
fn horner<S, U>(coefficients: &[S], x: U) -> U
where
    S: Scalar,
    U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
{
    let mut result = U::from(coefficients[coefficients.len() - 1]);
    for i in (0..coefficients.len() - 1).rev() {
        result = result * x + coefficients[i];
    }
    result
}

/// The coefficients of the derivative: `c[i] * i`, dropping the constant.
///
/// A constant polynomial differentiates to the zero polynomial rather than to
/// nothing, so the result is never empty.
fn differentiate<S: Scalar>(coefficients: &[S]) -> Vec<S> {
    if coefficients.len() <= 1 {
        return vec![S::ZERO];
    }
    (1..coefficients.len())
        .map(|i| coefficients[i] * S::from_f64(i as f64))
        .collect()
}

/// A polynomial in two variables.
///
/// Coefficients are a row-major grid: `c[i][j]` multiplies `x^i y^j`.
#[derive(Clone, Debug, PartialEq)]
pub struct TwoDimensionalPolynomial<S: Scalar> {
    coefficients: Vec<Vec<S>>,
    dx: Vec<Vec<S>>,
    dy: Vec<Vec<S>>,
    dxx: Vec<Vec<S>>,
    dxy: Vec<Vec<S>>,
    dyy: Vec<Vec<S>>,
}

impl<S: Scalar> Default for TwoDimensionalPolynomial<S> {
    fn default() -> Self {
        Self::new(vec![vec![S::ZERO]])
    }
}

impl<S: Scalar> TwoDimensionalPolynomial<S> {
    /// From a grid of coefficients, `c[i][j]` for `x^i y^j`.
    ///
    /// # Panics
    ///
    /// If the grid is empty or ragged.
    pub fn new(coefficients: Vec<Vec<S>>) -> Self {
        assert!(!coefficients.is_empty(), "polynomial coefficients cannot be empty");
        let cols = coefficients[0].len();
        assert!(cols > 0, "polynomial coefficients cannot be empty");
        assert!(
            coefficients.iter().all(|row| row.len() == cols),
            "every row of coefficients must be the same length"
        );
        let dx = differentiate_rows(&coefficients);
        let dy = differentiate_columns(&coefficients);
        let dxx = differentiate_rows(&dx);
        let dxy = differentiate_columns(&dx);
        let dyy = differentiate_columns(&dy);
        Self { coefficients, dx, dy, dxx, dxy, dyy }
    }

    pub fn coefficients(&self) -> &[Vec<S>] {
        &self.coefficients
    }

    /// The value at `(x, y)`.
    #[inline]
    pub fn at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.coefficients, x, y)
    }

    /// `d/dx` at `(x, y)`.
    #[inline]
    pub fn derivative_x_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.dx, x, y)
    }

    /// `d/dy` at `(x, y)`.
    #[inline]
    pub fn derivative_y_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.dy, x, y)
    }

    /// `d²/dx²` at `(x, y)`.
    #[inline]
    pub fn derivative_xx_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.dxx, x, y)
    }

    /// `d²/dx dy` at `(x, y)`.
    #[inline]
    pub fn derivative_xy_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.dxy, x, y)
    }

    /// `d²/dy²` at `(x, y)`.
    #[inline]
    pub fn derivative_yy_at<U>(&self, x: U, y: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        horner_2d(&self.dyy, x, y)
    }
}

/// Horner in `x` over rows, each row evaluated by Horner in `y`.
#[inline]
fn horner_2d<S, U>(coefficients: &[Vec<S>], x: U, y: U) -> U
where
    S: Scalar,
    U: Copy + core::ops::Mul<Output = U> + core::ops::Add<Output = U> + core::ops::Add<S, Output = U> + From<S>,
{
    let last = coefficients.len() - 1;
    let mut result = horner(&coefficients[last], y);
    for i in (0..last).rev() {
        result = result * x + horner(&coefficients[i], y);
    }
    result
}

/// Differentiate with respect to `x`: the row index falls by one.
fn differentiate_rows<S: Scalar>(coefficients: &[Vec<S>]) -> Vec<Vec<S>> {
    if coefficients.len() <= 1 {
        return vec![vec![S::ZERO; coefficients[0].len()]];
    }
    (1..coefficients.len())
        .map(|i| {
            let factor = S::from_f64(i as f64);
            coefficients[i].iter().map(|c| *c * factor).collect()
        })
        .collect()
}

/// Differentiate with respect to `y`: the column index falls by one.
fn differentiate_columns<S: Scalar>(coefficients: &[Vec<S>]) -> Vec<Vec<S>> {
    let cols = coefficients[0].len();
    if cols <= 1 {
        return vec![vec![S::ZERO]; coefficients.len()];
    }
    coefficients
        .iter()
        .map(|row| (1..cols).map(|j| row[j] * S::from_f64(j as f64)).collect())
        .collect()
}

/// A polynomial in even powers only: `c[0] + c[1] x² + c[2] x⁴ + ...`
///
/// A port of `EvenOneDimensionalPolynomial`. Storing only the even
/// coefficients halves the fit and makes the symmetry exact rather than
/// approximate — a curve that must be even in its argument, such as one in a
/// squared distance, stays so however the fit was made.
#[derive(Clone, Debug, PartialEq)]
pub struct EvenPolynomial<S: Scalar> {
    full: OneDimensionalPolynomial<S>,
    even: Vec<S>,
}

impl<S: Scalar> EvenPolynomial<S> {
    /// From the even coefficients alone.
    ///
    /// # Panics
    ///
    /// If given none.
    pub fn new(even: Vec<S>) -> Self {
        assert!(!even.is_empty(), "polynomial coefficients cannot be empty");
        // Expanded with zeros in the odd places, so everything below works
        // unchanged — which is how the C++ derives from the general form.
        let mut full = vec![S::ZERO; even.len() * 2 - 1];
        for (i, c) in even.iter().enumerate() {
            full[i * 2] = *c;
        }
        Self { full: OneDimensionalPolynomial::new(full), even }
    }

    /// The even coefficients.
    pub fn even_coefficients(&self) -> &[S] {
        &self.even
    }

    #[inline]
    pub fn at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        self.full.at(x)
    }

    #[inline]
    pub fn derivative_at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        self.full.derivative_at(x)
    }

    #[inline]
    pub fn second_derivative_at<U>(&self, x: U) -> U
    where
        U: Copy + core::ops::Mul<Output = U> + core::ops::Add<S, Output = U> + From<S>,
    {
        self.full.second_derivative_at(x)
    }
}

/// One term of a sparse polynomial: a coefficient and an exponent per
/// dimension.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Term<S> {
    pub coefficient: S,
    pub exponents: Vec<u8>,
}

/// A polynomial in many variables, holding only the terms that are there.
///
/// A port of `SparseNDPolynomial`. A dense fit in six variables to degree
/// five would be 46,656 coefficients, nearly all zero; a sparse one holds
/// only what the fit produced.
///
/// Terms are sorted at construction into the shapes the C++ separates —
/// constant, linear in one variable, a power of one variable, and everything
/// else — because the first three are most of a real fit and are far cheaper
/// to evaluate than the general case.
#[derive(Clone, Debug, PartialEq)]
pub struct SparsePolynomial<S: Scalar> {
    dimensions: usize,
    constant: S,
    /// `(coefficient, dimension)`
    linear: Vec<(S, usize)>,
    /// `(coefficient, dimension, exponent)`
    powers: Vec<(S, usize, u8)>,
    /// Everything with more than one variable in it.
    general: Vec<Term<S>>,
}

impl<S: Scalar> SparsePolynomial<S> {
    /// From terms, each with one exponent per dimension.
    ///
    /// # Panics
    ///
    /// If a term's exponents do not match the stated number of dimensions.
    pub fn new(dimensions: usize, terms: Vec<Term<S>>) -> Self {
        assert!(dimensions > 0, "a polynomial needs at least one variable");
        let mut constant = S::ZERO;
        let mut linear = Vec::new();
        let mut powers = Vec::new();
        let mut general = Vec::new();

        for term in terms {
            assert_eq!(
                term.exponents.len(),
                dimensions,
                "a term needs one exponent per variable"
            );
            let live: Vec<(usize, u8)> = term
                .exponents
                .iter()
                .enumerate()
                .filter(|(_, e)| **e > 0)
                .map(|(d, e)| (d, *e))
                .collect();
            match live.as_slice() {
                [] => constant = constant + term.coefficient,
                [(d, 1)] => linear.push((term.coefficient, *d)),
                [(d, e)] => powers.push((term.coefficient, *d, *e)),
                _ => general.push(term),
            }
        }
        Self { dimensions, constant, linear, powers, general }
    }

    /// How many variables it takes.
    pub fn dimensions(&self) -> usize {
        self.dimensions
    }

    /// How many terms it holds, in total.
    pub fn terms(&self) -> usize {
        usize::from(self.constant != S::ZERO)
            + self.linear.len()
            + self.powers.len()
            + self.general.len()
    }

    /// The value at a point.
    ///
    /// # Panics
    ///
    /// If given the wrong number of coordinates.
    pub fn at<U>(&self, point: &[U]) -> U
    where
        U: Copy + Scalar + core::ops::Mul<S, Output = U> + core::ops::Add<S, Output = U>,
    {
        assert_eq!(point.len(), self.dimensions, "one coordinate per variable");
        let mut total = U::ZERO + self.constant;
        for (coefficient, d) in &self.linear {
            total = total + point[*d] * *coefficient;
        }
        for (coefficient, d, exponent) in &self.powers {
            total = total + power(point[*d], *exponent) * *coefficient;
        }
        for term in &self.general {
            let mut product = U::ONE;
            for (d, exponent) in term.exponents.iter().enumerate() {
                if *exponent > 0 {
                    product = product * power(point[d], *exponent);
                }
            }
            total = total + product * term.coefficient;
        }
        total
    }

    /// The derivative with respect to one variable, at a point.
    pub fn derivative_at<U>(&self, point: &[U], direction: usize) -> U
    where
        U: Copy + Scalar + core::ops::Mul<S, Output = U> + core::ops::Add<S, Output = U>,
    {
        assert_eq!(point.len(), self.dimensions, "one coordinate per variable");
        let mut total = U::ZERO;
        for (coefficient, d) in &self.linear {
            if *d == direction {
                total = total + U::ONE * *coefficient;
            }
        }
        for (coefficient, d, exponent) in &self.powers {
            if *d == direction {
                let scaled = *coefficient * S::from_f64(f64::from(*exponent));
                total = total + power(point[*d], exponent - 1) * scaled;
            }
        }
        for term in &self.general {
            let exponent = term.exponents[direction];
            if exponent == 0 {
                continue;
            }
            let mut product = power(point[direction], exponent - 1);
            for (d, other) in term.exponents.iter().enumerate() {
                if d != direction && *other > 0 {
                    product = product * power(point[d], *other);
                }
            }
            total = total + product * (term.coefficient * S::from_f64(f64::from(exponent)));
        }
        total
    }
}

/// `x^n` for a small whole exponent, by repeated multiplication.
///
/// Spelled out rather than calling `powf`, which would cost a logarithm and
/// an exponential for what is at most a handful of multiplies — the same
/// reasoning the code generator uses for small exponents.
#[inline]
fn power<U: Copy + Scalar>(x: U, exponent: u8) -> U {
    match exponent {
        0 => U::ONE,
        1 => x,
        2 => x * x,
        3 => x * x * x,
        4 => {
            let square = x * x;
            square * square
        }
        5 => {
            let square = x * x;
            square * square * x
        }
        n => {
            let mut result = U::ONE;
            for _ in 0..n {
                result = result * x;
            }
            result
        }
    }
}
