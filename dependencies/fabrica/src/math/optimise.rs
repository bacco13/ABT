//! Finding where a function is smallest.
//!
//! The C++ models call `scipy.optimize.minimize` through their Python
//! tooling, or Eigen's solvers; what a model actually needs at parametrise
//! time is this: the minimum of a smooth function of one variable over a
//! known interval, with no derivatives and no dependency.

/// Find where a function of one variable is smallest, by golden section.
///
/// The Python calls `scipy.optimize.minimize`; the two places it is used —
/// the tyre's slip peaks and the engine's peak-power speed — are smooth
/// functions of one variable over a known interval, where this needs no
/// derivatives and no dependency.
pub fn minimise(f: impl Fn(f64) -> f64, low: f64, high: f64) -> f64 {
    const RATIO: f64 = 0.618_033_988_749_894_9;
    let (mut low, mut high) = (low, high);
    let mut c = high - RATIO * (high - low);
    let mut d = low + RATIO * (high - low);
    let (mut fc, mut fd) = (f(c), f(d));

    for _ in 0..200 {
        if (high - low).abs() < 1e-12 {
            break;
        }
        if fc < fd {
            high = d;
            d = c;
            fd = fc;
            c = high - RATIO * (high - low);
            fc = f(c);
        } else {
            low = c;
            c = d;
            fc = fd;
            d = low + RATIO * (high - low);
            fd = f(d);
        }
    }
    0.5 * (low + high)
}
