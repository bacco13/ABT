//! Driving a model from outside it.
//!
//! A port of `binding_model_wrapper_helper.hpp`. Everything a host needs
//! around a model and does not want to write itself: handles resolved once,
//! a time step, and a sparse Jacobian found by colouring the pattern.
//!
//! It lives in the framework rather than in the bindings because none of it
//! is about Python. The C++ puts it under `binding/` because that is its only
//! caller today; a simulation driving a model from Rust wants exactly the
//! same.

use crate::bus::ScalarHandle;
use crate::model::{BaseModel, ModelDescription, TopLevelModel};
use crate::types::ModelType;
use crate::bus::BusData;
use prodeodiff::Scalar;

/// A model, its description, and the handles for driving it.
///
/// Names are resolved once at construction: a step then costs no hashing.
pub struct ModelWrapper<M: ModelType, B: BusData<M>, Model> {
    model: Model,
    description: ModelDescription,
    /// Handles for the states and their derivatives, in the description's
    /// order.
    states: Vec<ScalarHandle>,
    derivatives: Vec<ScalarHandle>,
    /// Scratch for the integrator, so a step allocates nothing.
    start: Vec<M::Scalar>,
    k1: Vec<M::Scalar>,
    k2: Vec<M::Scalar>,
    k3: Vec<M::Scalar>,
    /// The sparsity of a Jacobian, when one has been declared.
    sparsity: Option<Sparsity>,
    marker: core::marker::PhantomData<fn() -> B>,
}

/// A declared Jacobian sparsity, and the colouring derived from it.
#[derive(Clone, Debug, Default)]
pub struct Sparsity {
    pub outputs: Vec<String>,
    pub inputs: Vec<String>,
    /// `pattern[row][column]`: whether that output depends on that input.
    pub pattern: Vec<Vec<bool>>,
    /// The columns sharing each colour.
    pub colour_groups: Vec<Vec<usize>>,
    /// The same, as names, ready to seed.
    pub grouped_names: Vec<Vec<String>>,
}

impl<M, B, Model> ModelWrapper<M, B, Model>
where
    M: ModelType,
    B: BusData<M>,
    Model: TopLevelModel<M, B>,
{
    /// Wrap a model, resolving every handle its description names.
    pub fn new(model: Model) -> Self {
        let description = BaseModel::description(&model);
        let resolve = |names: &[String]| -> Vec<ScalarHandle> {
            names.iter().filter_map(|n| model.bus().scalar_handle(n)).collect()
        };
        let states = resolve(&description.states);
        let derivatives = resolve(&description.derivatives);
        let width = states.len();

        Self {
            model,
            description,
            states,
            derivatives,
            start: vec![M::Scalar::ZERO; width],
            k1: vec![M::Scalar::ZERO; width],
            k2: vec![M::Scalar::ZERO; width],
            k3: vec![M::Scalar::ZERO; width],
            sparsity: None,
            marker: core::marker::PhantomData,
        }
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    pub fn model_mut(&mut self) -> &mut Model {
        &mut self.model
    }

    pub fn description(&self) -> &ModelDescription {
        &self.description
    }

    /// One evaluation.
    pub fn evaluate(&mut self) {
        self.model.evaluate();
    }

    // ---- the bus, by name and in bulk ------------------------------------

    pub fn get(&self, name: &str) -> Option<M::Scalar> {
        self.model.bus().scalar_handle(name).map(|h| M::value(self.model.bus().get::<M>(h)))
    }

    pub fn set(&mut self, name: &str, value: M::Scalar) -> bool {
        match self.model.bus().scalar_handle(name) {
            Some(handle) => {
                let mut current = self.model.bus().get::<M>(handle);
                M::set_value(&mut current, value);
                self.model.bus_mut().set::<M>(handle, current);
                true
            }
            None => false,
        }
    }

    /// Resolve a list of names once, for repeated reading or writing.
    ///
    /// This is `ResolvePointers`: a caller that reads the same hundred
    /// signals every step pays for the lookup once.
    pub fn resolve(&self, names: &[String]) -> Vec<ScalarHandle> {
        names.iter().filter_map(|n| self.model.bus().scalar_handle(n)).collect()
    }

    /// Read through resolved handles.
    pub fn get_via(&self, handles: &[ScalarHandle], out: &mut Vec<M::Scalar>) {
        out.clear();
        out.extend(handles.iter().map(|h| M::value(self.model.bus().get::<M>(*h))));
    }

    /// Write through resolved handles, leaving any derivative alone.
    pub fn set_via(&mut self, handles: &[ScalarHandle], values: &[M::Scalar]) {
        for (handle, value) in handles.iter().zip(values) {
            let mut current = self.model.bus().get::<M>(*handle);
            M::set_value(&mut current, *value);
            self.model.bus_mut().set::<M>(*handle, current);
        }
    }

    /// Every scalar name the bus holds, sorted.
    pub fn bus_names(&self) -> Vec<String> {
        self.model.bus().scalar_names().into_iter().map(str::to_string).collect()
    }

    /// Every scalar value on the bus, in the order of [`Self::bus_names`].
    pub fn bus_vector(&self) -> Vec<M::Scalar> {
        self.bus_names().iter().filter_map(|n| self.get(n)).collect()
    }

    /// The states, as a caller's integrator sees them.
    pub fn state_vector(&self) -> Vec<M::Scalar> {
        self.states.iter().map(|h| M::value(self.model.bus().get::<M>(*h))).collect()
    }

    pub fn set_state_vector(&mut self, values: &[M::Scalar]) {
        let handles = self.states.clone();
        self.set_via(&handles, values);
    }

    /// The derivatives the last evaluation produced.
    pub fn derivative_vector(&self) -> Vec<M::Scalar> {
        self.derivatives.iter().map(|h| M::value(self.model.bus().get::<M>(*h))).collect()
    }

    // ---- stepping ---------------------------------------------------------

    /// Advance the states by `dt`, by classical Runge–Kutta.
    ///
    /// Four evaluations, and a fifth at the end so the bus is left holding
    /// the outputs that belong to the new state rather than to the last
    /// stage — which is what a caller reading a signal after a step expects.
    ///
    /// The first stage uses the derivatives already on the bus, so a caller
    /// that has just evaluated does not pay for it twice.
    pub fn step(&mut self, dt: M::Scalar) {
        let n = self.states.len();
        let two = M::Scalar::from_f64(2.0);
        let half = dt / two;
        let sixth = dt / M::Scalar::from_f64(6.0);

        for i in 0..n {
            let x = M::value(self.model.bus().get::<M>(self.states[i]));
            let k = M::value(self.model.bus().get::<M>(self.derivatives[i]));
            self.start[i] = x;
            self.k1[i] = k;
            self.write_state(i, x + half * k);
        }

        self.model.evaluate();
        for i in 0..n {
            let k = M::value(self.model.bus().get::<M>(self.derivatives[i]));
            self.k2[i] = k;
            self.write_state(i, self.start[i] + half * k);
        }

        self.model.evaluate();
        for i in 0..n {
            let k = M::value(self.model.bus().get::<M>(self.derivatives[i]));
            self.k3[i] = k;
            self.write_state(i, self.start[i] + dt * k);
        }

        self.model.evaluate();
        for i in 0..n {
            let k4 = M::value(self.model.bus().get::<M>(self.derivatives[i]));
            let step = self.k1[i] + two * self.k2[i] + two * self.k3[i] + k4;
            self.write_state(i, self.start[i] + sixth * step);
        }

        self.model.evaluate();
    }

    fn write_state(&mut self, index: usize, value: M::Scalar) {
        let handle = self.states[index];
        let mut current = self.model.bus().get::<M>(handle);
        M::set_value(&mut current, value);
        self.model.bus_mut().set::<M>(handle, current);
    }

    // ---- derivatives ------------------------------------------------------

    pub fn derivative(&mut self, y: &str, x: &str) -> M::Scalar {
        self.model.derivative(y, x)
    }

    pub fn gradient(&mut self, y: &str, xs: &[String]) -> Vec<M::Scalar> {
        self.model.gradient(y, xs)
    }

    pub fn jacobian(&mut self, ys: &[String], xs: &[String]) -> Vec<Vec<M::Scalar>> {
        self.model.jacobian(ys, xs)
    }

    /// Declare which entries of a Jacobian can be non-zero, and colour it.
    ///
    /// Columns that no single output depends on together can share a seeding
    /// direction, so a Jacobian of hundreds of inputs costs as many passes as
    /// there are colours rather than as there are inputs.
    pub fn set_sparsity(&mut self, outputs: &[String], inputs: &[String], pattern: Vec<Vec<bool>>) {
        let (colour_groups, grouped_names) = colour(&pattern, inputs);
        self.sparsity = Some(Sparsity {
            outputs: outputs.to_vec(),
            inputs: inputs.to_vec(),
            pattern,
            colour_groups,
            grouped_names,
        });
    }

    pub fn unset_sparsity(&mut self) {
        self.sparsity = None;
    }

    pub fn sparsity(&self) -> Option<&Sparsity> {
        self.sparsity.as_ref()
    }

    /// The colours, as a caller inspecting the grouping wants them.
    pub fn colour_groups(&self) -> Vec<Vec<usize>> {
        self.sparsity.as_ref().map(|s| s.colour_groups.clone()).unwrap_or_default()
    }

    /// Whether a declared sparsity covers this request.
    ///
    /// It does when the names asked for are exactly the ones declared; asking
    /// for anything else falls back to the dense route rather than returning
    /// a wrong answer.
    pub fn is_sparsity_applicable(&self, ys: &[String], xs: &[String]) -> bool {
        match &self.sparsity {
            Some(s) => s.outputs == ys && s.inputs == xs,
            None => false,
        }
    }

    /// The Jacobian, through the colouring when one applies.
    ///
    /// The answer is the same either way; the difference is how many
    /// evaluations it costs.
    pub fn sparse_jacobian(&mut self, ys: &[String], xs: &[String]) -> Vec<Vec<M::Scalar>> {
        if !self.is_sparsity_applicable(ys, xs) {
            return self.model.jacobian(ys, xs);
        }
        let sparsity = self.sparsity.clone().expect("checked just above");
        let compressed = self.model.compressed_jacobian(ys, &sparsity.grouped_names);

        // Spread each colour's column back over the entries the pattern
        // allows.
        let mut full = vec![vec![M::Scalar::ZERO; xs.len()]; ys.len()];
        for (group_index, group) in sparsity.colour_groups.iter().enumerate() {
            for column in group {
                for row in 0..ys.len() {
                    if sparsity.pattern[row][*column] {
                        full[row][*column] = compressed[row][group_index];
                    }
                }
            }
        }
        full
    }

    /// The Hessian of each output against the inputs.
    ///
    /// A central difference of the Jacobian, which is itself taken by
    /// automatic differentiation: perturb one input, take the Jacobian either
    /// side, and the difference is a row of second derivatives. That is what
    /// the C++ does, and it is why second-order AD is not needed.
    ///
    /// Only the upper triangle is computed; the matrix is symmetric by
    /// construction, as a Hessian of a smooth function is. A declared
    /// sparsity is used for the inner Jacobians when it applies.
    ///
    /// One matrix per output, each `inputs x inputs`.
    pub fn hessian(
        &mut self,
        ys: &[String],
        xs: &[String],
        step: M::Scalar,
    ) -> Vec<Vec<Vec<M::Scalar>>> {
        let n = xs.len();
        let mut out = vec![vec![vec![M::Scalar::ZERO; n]; n]; ys.len()];
        let handles: Vec<Option<ScalarHandle>> =
            xs.iter().map(|x| self.model.bus().scalar_handle(x)).collect();
        let two = M::Scalar::from_f64(2.0);

        for j in 0..n {
            let Some(handle) = handles[j] else { continue };
            let original = self.model.bus().get::<M>(handle);
            let base = M::value(original);

            let mut shifted = original;
            M::set_value(&mut shifted, base + step);
            self.model.bus_mut().set::<M>(handle, shifted);
            let plus = self.jacobian_for_hessian(ys, xs);

            M::set_value(&mut shifted, base - step);
            self.model.bus_mut().set::<M>(handle, shifted);
            let minus = self.jacobian_for_hessian(ys, xs);

            self.model.bus_mut().set::<M>(handle, original);

            // The upper triangle, mirrored: a Hessian is symmetric, and
            // computing both halves would only disagree by rounding.
            for i in 0..=j {
                for (k, matrix) in out.iter_mut().enumerate() {
                    let second = (plus[k][i] - minus[k][i]) / (two * step);
                    matrix[i][j] = second;
                    matrix[j][i] = second;
                }
            }
        }
        out
    }

    /// The Jacobian the Hessian takes differences of: through the colouring
    /// when one applies, dense otherwise.
    fn jacobian_for_hessian(&mut self, ys: &[String], xs: &[String]) -> Vec<Vec<M::Scalar>> {
        if self.is_sparsity_applicable(ys, xs) {
            self.sparse_jacobian(ys, xs)
        } else {
            self.model.jacobian(ys, xs)
        }
    }

    /// Where this model's messages go.
    pub fn set_logger_callback(&mut self, callback: Option<crate::logging::Callback>) {
        self.model.set_logger_callback(callback);
    }
}

/// Group columns so that no two in a group are needed by the same output.
///
/// Greedy, largest-degree first, as the C++ does: build the conflict graph —
/// two columns conflict when some row holds both — then give each column the
/// lowest colour none of its neighbours has.
pub fn colour(pattern: &[Vec<bool>], names: &[String]) -> (Vec<Vec<usize>>, Vec<Vec<String>>) {
    let columns = names.len();
    if columns == 0 {
        return (Vec::new(), Vec::new());
    }

    let mut adjacency: Vec<Vec<usize>> = vec![Vec::new(); columns];
    for row in pattern {
        let present: Vec<usize> =
            (0..columns).filter(|j| row.get(*j).copied().unwrap_or(false)).collect();
        for (i, u) in present.iter().enumerate() {
            for v in &present[i + 1..] {
                if !adjacency[*u].contains(v) {
                    adjacency[*u].push(*v);
                }
                if !adjacency[*v].contains(u) {
                    adjacency[*v].push(*u);
                }
            }
        }
    }

    // Largest degree first: the hardest columns are placed while there is
    // still room, which is what keeps the number of colours down.
    let mut order: Vec<usize> = (0..columns).collect();
    order.sort_by(|a, b| adjacency[*b].len().cmp(&adjacency[*a].len()));

    let mut colours = vec![usize::MAX; columns];
    for u in order {
        let taken: Vec<usize> = adjacency[u]
            .iter()
            .filter_map(|v| (colours[*v] != usize::MAX).then_some(colours[*v]))
            .collect();
        let mut candidate = 0;
        while taken.contains(&candidate) {
            candidate += 1;
        }
        colours[u] = candidate;
    }

    let total = colours.iter().max().map(|m| m + 1).unwrap_or(0);
    let mut groups = vec![Vec::new(); total];
    for (column, colour) in colours.iter().enumerate() {
        groups[*colour].push(column);
    }
    let grouped_names = groups
        .iter()
        .map(|group| group.iter().map(|c| names[*c].clone()).collect())
        .collect();
    (groups, grouped_names)
}
