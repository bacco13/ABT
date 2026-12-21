//! Models, and the derivatives taken through them.
//!
//! A model owns a bus and knows how to evaluate itself. Everything else —
//! a derivative, a gradient, a Jacobian — comes from seeding directions on
//! the bus, evaluating, and reading the results back off it, `N` directions
//! at a time. The model itself never knows it is being differentiated.

use crate::bus::{Bus, BusData, ScalarHandle};
use crate::types::ModelType;
use prodeodiff::Scalar;

/// What a model exposes to whatever runs it.
///
/// The lists are names on the bus. Adding two descriptions merges them
/// without repeating a name, as `operator+` does in the C++.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ModelDescription {
    pub states: Vec<String>,
    pub controls: Vec<String>,
    pub parameters: Vec<String>,
    pub derivatives: Vec<String>,
}

impl ModelDescription {
    /// Merge another description into this one, keeping the first occurrence
    /// of each name and the order they were added in.
    pub fn merge(&mut self, other: &ModelDescription) {
        merge_unique(&other.states, &mut self.states);
        merge_unique(&other.controls, &mut self.controls);
        merge_unique(&other.parameters, &mut self.parameters);
        merge_unique(&other.derivatives, &mut self.derivatives);
    }
}

impl core::ops::Add for ModelDescription {
    type Output = ModelDescription;
    fn add(mut self, rhs: ModelDescription) -> ModelDescription {
        self.merge(&rhs);
        self
    }
}

fn merge_unique(src: &[String], dst: &mut Vec<String>) {
    if src.is_empty() {
        return;
    }
    let existing: std::collections::HashSet<&String> = dst.iter().collect();
    let mut adding: Vec<String> =
        src.iter().filter(|s| !existing.contains(s)).cloned().collect();
    adding.dedup();
    dst.append(&mut adding);
}

/// Anything that is a model.
pub trait BaseModel {
    fn name(&self) -> &str;
    fn description(&self) -> ModelDescription;
}

/// A part of a model, evaluated by the model that owns it.
///
/// The C++ has `SubModel` take its bus by shared pointer. Here a submodel is
/// handed the bus it should work on, which keeps ownership in one place: the
/// top-level model owns the data, and a submodel borrows it for the duration
/// of a call.
pub trait SubModel<M: ModelType, B: BusData<M>>: BaseModel {
    /// Read the configuration and set up whatever the submodel needs.
    fn parametrize(&mut self, bus: &mut Bus<B>);

    /// Advance the submodel by one evaluation.
    fn evaluate(&mut self, bus: &mut Bus<B>);
}

/// A model that owns its bus and can be differentiated.
///
/// Implement `evaluate` and `parametrize`; the derivative family comes with
/// the trait and needs nothing else.
pub trait TopLevelModel<M: ModelType, B: BusData<M>>: BaseModel {
    fn bus(&self) -> &Bus<B>;
    fn bus_mut(&mut self) -> &mut Bus<B>;

    fn parametrize(&mut self, configuration: Option<&str>);

    /// One evaluation of the whole model, reading and writing the bus.
    fn evaluate(&mut self);

    /// `dy/dx`.
    ///
    /// Seeded when the model type carries derivatives, and by a central
    /// difference when it does not — so the call means the same thing whether
    /// the model is running on active values or on plain doubles, as the two
    /// `requires` overloads do in the C++.
    fn derivative(&mut self, y: &str, x: &str) -> M::Scalar {
        if !M::DIFFERENTIABLE {
            let rows = self.derivative_by_differences(
                core::slice::from_ref(&y.to_string()),
                core::slice::from_ref(&x.to_string()),
                M::Scalar::from_f64(1e-6),
            );
            return rows[0][0];
        }
        let (Some(xh), Some(yh)) = (self.bus().scalar_handle(x), self.bus().scalar_handle(y))
        else {
            return M::Scalar::ZERO;
        };
        seed::<M, B>(self.bus_mut(), xh, 0);
        self.evaluate();
        let result = M::derivative(self.bus().get::<M>(yh), 0);
        clear::<M, B>(self.bus_mut(), xh);
        clear::<M, B>(self.bus_mut(), yh);
        result
    }

    /// `dy/dx` for many `x` at once: `N` directions per evaluation, so
    /// `ceil(len / N)` evaluations in all.
    fn gradient(&mut self, y: &str, xs: &[String]) -> Vec<M::Scalar> {
        if !M::DIFFERENTIABLE {
            return self
                .derivative_by_differences(
                    core::slice::from_ref(&y.to_string()),
                    xs,
                    M::Scalar::from_f64(1e-6),
                )
                .remove(0);
        }
        let mut out = vec![M::Scalar::ZERO; xs.len()];
        let Some(yh) = self.bus().scalar_handle(y) else {
            return out;
        };
        let handles: Vec<Option<ScalarHandle>> =
            xs.iter().map(|x| self.bus().scalar_handle(x)).collect();

        for batch in 0..batches(xs.len(), M::DIRECTIONS) {
            let start = batch * M::DIRECTIONS;
            let width = M::DIRECTIONS.min(xs.len() - start);
            for (i, handle) in handles[start..start + width].iter().enumerate() {
                if let Some(h) = handle {
                    seed::<M, B>(self.bus_mut(), *h, i);
                }
            }

            self.evaluate();

            let value = self.bus().get::<M>(yh);
            for i in 0..width {
                out[start + i] = M::derivative(value, i);
            }

            for handle in handles[start..start + width].iter().flatten() {
                clear::<M, B>(self.bus_mut(), *handle);
            }
            clear::<M, B>(self.bus_mut(), yh);
        }
        out
    }

    /// The Jacobian of several outputs against several inputs, row-major.
    ///
    /// The inputs are seeded `N` at a time and every output is read after
    /// each evaluation, so the cost is `ceil(inputs / N)` evaluations
    /// whatever the number of outputs — which is the whole point of carrying
    /// `N` directions.
    fn jacobian(&mut self, ys: &[String], xs: &[String]) -> Vec<Vec<M::Scalar>> {
        if !M::DIFFERENTIABLE {
            return self.derivative_by_differences(ys, xs, M::Scalar::from_f64(1e-6));
        }
        let mut out = vec![vec![M::Scalar::ZERO; xs.len()]; ys.len()];
        let x_handles: Vec<Option<ScalarHandle>> =
            xs.iter().map(|x| self.bus().scalar_handle(x)).collect();
        let y_handles: Vec<Option<ScalarHandle>> =
            ys.iter().map(|y| self.bus().scalar_handle(y)).collect();

        for batch in 0..batches(xs.len(), M::DIRECTIONS) {
            let start = batch * M::DIRECTIONS;
            let width = M::DIRECTIONS.min(xs.len() - start);
            for (i, handle) in x_handles[start..start + width].iter().enumerate() {
                if let Some(h) = handle {
                    seed::<M, B>(self.bus_mut(), *h, i);
                }
            }

            self.evaluate();

            for (row, handle) in y_handles.iter().enumerate() {
                let Some(h) = handle else { continue };
                let value = self.bus().get::<M>(*h);
                for i in 0..width {
                    out[row][start + i] = M::derivative(value, i);
                }
            }

            for handle in x_handles[start..start + width].iter().flatten() {
                clear::<M, B>(self.bus_mut(), *handle);
            }
            for handle in y_handles.iter().flatten() {
                clear::<M, B>(self.bus_mut(), *handle);
            }
        }
        out
    }

    /// The Jacobian of a set of outputs against *groups* of inputs.
    ///
    /// Every input in a group is seeded into the same direction, so the
    /// result holds one column per group rather than per input. That is what
    /// a colouring algorithm wants: inputs that no single output depends on
    /// together can share a column, and a sparse Jacobian of hundreds of
    /// inputs can come back in a handful of passes.
    ///
    /// The caller reconstructs the full matrix from the colouring it chose;
    /// this only does the seeding, as the C++ does.
    fn compressed_jacobian(
        &mut self,
        ys: &[String],
        groups: &[Vec<String>],
    ) -> Vec<Vec<M::Scalar>> {
        let mut out = vec![vec![M::Scalar::ZERO; groups.len()]; ys.len()];
        if !M::DIFFERENTIABLE || M::DIRECTIONS == 0 {
            return out;
        }
        let y_handles: Vec<Option<ScalarHandle>> =
            ys.iter().map(|y| self.bus().scalar_handle(y)).collect();

        for batch in 0..batches(groups.len(), M::DIRECTIONS) {
            let start = batch * M::DIRECTIONS;
            let width = M::DIRECTIONS.min(groups.len() - start);

            // One direction per group, every member of the group seeded into
            // it.
            let mut seeded: Vec<ScalarHandle> = Vec::new();
            for (direction, group) in groups[start..start + width].iter().enumerate() {
                for name in group {
                    if let Some(handle) = self.bus().scalar_handle(name) {
                        seed::<M, B>(self.bus_mut(), handle, direction);
                        seeded.push(handle);
                    }
                }
            }

            self.evaluate();

            for (row, handle) in y_handles.iter().enumerate() {
                let Some(h) = handle else { continue };
                let value = self.bus().get::<M>(*h);
                for i in 0..width {
                    out[row][start + i] = M::derivative(value, i);
                }
            }

            for handle in seeded {
                clear::<M, B>(self.bus_mut(), handle);
            }
            for handle in y_handles.iter().flatten() {
                clear::<M, B>(self.bus_mut(), *handle);
            }
        }
        out
    }

    /// Where this model's messages go.
    ///
    /// A model that holds a logger overrides this; the default drops them,
    /// which is what a model with nothing to say wants.
    fn set_logger_callback(&mut self, _callback: Option<crate::logging::Callback>) {}

    /// What this model is made of, for a caller listing a build.
    ///
    /// The default reports the model itself; one with submodels overrides it
    /// and adds theirs, which is how `GetModelTree` composes.
    fn model_tree(&self) -> Vec<crate::factory::ComponentMetadata> {
        Vec::new()
    }

    /// The same by central differences, for checking the one above.
    ///
    /// The C++ keeps this alongside the automatic version for exactly that
    /// purpose, and so does the test suite here.
    fn derivative_by_differences(
        &mut self,
        ys: &[String],
        xs: &[String],
        step: M::Scalar,
    ) -> Vec<Vec<M::Scalar>> {
        let mut out = vec![vec![M::Scalar::ZERO; xs.len()]; ys.len()];
        let two = M::Scalar::from_f64(2.0);
        for (col, x) in xs.iter().enumerate() {
            let Some(xh) = self.bus().scalar_handle(x) else {
                continue;
            };
            let original = self.bus().get::<M>(xh);
            let base = M::value(original);

            let mut shifted = original;
            M::set_value(&mut shifted, base + step);
            self.bus_mut().set::<M>(xh, shifted);
            self.evaluate();
            let plus: Vec<M::Scalar> = ys
                .iter()
                .map(|y| match self.bus().scalar_handle(y) {
                    Some(h) => M::value(self.bus().get::<M>(h)),
                    None => M::Scalar::ZERO,
                })
                .collect();

            M::set_value(&mut shifted, base - step);
            self.bus_mut().set::<M>(xh, shifted);
            self.evaluate();
            for (row, y) in ys.iter().enumerate() {
                let minus = match self.bus().scalar_handle(y) {
                    Some(h) => M::value(self.bus().get::<M>(h)),
                    None => M::Scalar::ZERO,
                };
                out[row][col] = (plus[row] - minus) / (two * step);
            }

            self.bus_mut().set::<M>(xh, original);
        }
        out
    }
}

/// The next multiple of the direction count at or above `length`.
///
/// A caller sizing a workspace for a batched seeding wants this: with eight
/// directions, thirteen inputs occupy sixteen slots.
pub const fn closest_multiple_direction(length: usize, directions: usize) -> usize {
    if directions == 0 {
        return length;
    }
    length.div_ceil(directions) * directions
}

/// How many evaluations a set of inputs needs.
pub const fn batches(inputs: usize, directions: usize) -> usize {
    if directions == 0 {
        return 0;
    }
    inputs.div_ceil(directions)
}

/// Seed one direction of one input.
fn seed<M: ModelType, B: BusData<M>>(bus: &mut Bus<B>, handle: ScalarHandle, direction: usize) {
    M::seed(bus.at::<M>(handle), direction);
}

/// Clear every direction of one value, so the next batch starts clean.
fn clear<M: ModelType, B: BusData<M>>(bus: &mut Bus<B>, handle: ScalarHandle) {
    M::clear(bus.at::<M>(handle));
}
