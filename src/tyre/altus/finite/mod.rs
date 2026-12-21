//! Finite-geometry normal contact, used at loaded-radius initialisation.
mod minimise;
mod strain;

use self::strain::{Strip, Vec3};
use crate::tyre::{
    contact_patch::projection::modal_stiffness,
    natural::{solver::factor_positive, ContactMeridian, NaturalSection},
};
use std::f64::consts::PI;

const MODES: usize = 24;
const QUADRATURE: usize = 65;
const ROAD_STATIONS: usize = 33;
const ROAD_SPAN: f64 = 0.55;
const HEIGHT_SCALE: f64 = 0.01;

pub(super) struct FiniteContact {
    strips: Vec<Strip>,
    lower: Vec<Vec<Vec<f64>>>,
    radians: Vec<Angle>,
    road: Vec<Angle>,
    gap: Vec<f64>,
    pressure: f64,
}

struct Angle {
    cosine: [f64; MODES + 1],
    sine: [f64; MODES + 1],
    weight: f64,
}

impl Angle {
    fn new(phi: f64, weight: f64) -> Self {
        Self {
            cosine: std::array::from_fn(|n| (n as f64 * phi).cos()),
            sine: std::array::from_fn(|n| (n as f64 * phi).sin()),
            weight,
        }
    }
}

#[derive(Default)]
pub(super) struct State {
    displacement: Vec<f64>,
    reaction: Vec<f64>,
}

impl FiniteContact {
    pub(super) fn new(
        meridian: &ContactMeridian,
        section: &NaturalSection,
        omega: f64,
    ) -> Result<Self, &'static str> {
        let centre = meridian.inflated.len() / 2;
        let free = 3 * (centre - 1) + 2;
        // Positive-half meridian nodal DOFs, with centre axial displacement
        // excluded. The mirrored radial/hoop translations have even phase.
        let indices: Vec<_> = (0..free)
            .map(|j| {
                let local = if j == 0 { 0 } else { j + 1 };
                (centre + local / 3 - 1, local % 3)
            })
            .collect();
        let lower = (0..=MODES)
            .map(|n| {
                let modal = modal_stiffness(meridian, section.pressure, n as f64, omega);
                let mut reduced = vec![vec![0.0; free]; free];
                let scale = if n == 0 { 2.0 * PI } else { PI };
                let reflected = |i: usize, axis: usize| {
                    let mirror = 2 * (centre - 1) - i;
                    let sign = if axis == 1 { -1.0 } else { 1.0 };
                    [
                        (3 * i + axis, 1.0),
                        (3 * mirror + axis, if i == mirror { 0.0 } else { sign }),
                    ]
                };
                for (row, &(i, axis_i)) in indices.iter().enumerate() {
                    if n == 0 && axis_i == 2 {
                        reduced[row][row] = 1.0;
                        continue;
                    }
                    for (col, &(j, axis_j)) in indices.iter().enumerate().take(row + 1) {
                        if n == 0 && axis_j == 2 {
                            continue;
                        }
                        let mut entry = 0.0;
                        for (a, wa) in reflected(i, axis_i) {
                            for (b, wb) in reflected(j, axis_j) {
                                entry += wa * wb * modal[a][b];
                            }
                        }
                        reduced[row][col] = scale * entry;
                    }
                }
                factor_positive(&reduced, 0.0).ok_or("unstable finite-shell modal tangent")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let radians = (0..QUADRATURE)
            .map(|i| {
                let spacing = PI / (QUADRATURE - 1) as f64;
                // Full azimuth and full meridian from their mirror halves,
                // together with the meridian Gauss weight of 1/2.
                let weight = if i == 0 || i + 1 == QUADRATURE {
                    spacing
                } else {
                    2.0 * spacing
                };
                Angle::new(spacing * i as f64, weight)
            })
            .collect();
        let road = (0..ROAD_STATIONS)
            .map(|i| Angle::new(ROAD_SPAN * i as f64 / (ROAD_STATIONS - 1) as f64, 0.0))
            .collect::<Vec<_>>();
        let tread = section.radius - section.inflated[0][0];
        let mut gap = Vec::with_capacity(road.len() * centre);
        for angle in &road {
            for (j, node) in meridian.inflated[centre..2 * centre].iter().enumerate() {
                let radius = node[0]
                    + if j <= section.shoulder_index {
                        tread
                    } else {
                        0.0
                    };
                gap.push(section.radius - radius * angle.cosine[1]);
            }
        }
        Ok(Self {
            strips: Strip::mesh(meridian, centre),
            lower,
            radians,
            road,
            gap,
            pressure: section.pressure,
        })
    }

    pub(super) fn compression(&self, load: f64, state: &mut State) -> Result<f64, &'static str> {
        let count = self.lower[0].len() * (MODES + 1) + 1;
        state.displacement.resize(count, 0.0);
        state.reaction.resize(self.gap.len(), 0.0);
        let mut field = Field::new(self.strips.len() + 1, self.lower[0].len());
        let mut residual = vec![0.0; self.gap.len()];
        let mut penalty = 2.0e6;
        for iteration in 0..30 {
            let stationarity = minimise::minimise(&mut state.displacement, |x, gradient| {
                self.objective(x, &state.reaction, penalty, load, gradient, &mut field)
            });
            self.road_residual(&mut field, &state.displacement, &mut residual);
            let mut force = 0.0;
            let mut overlap = 0.0_f64;
            let mut active_gap = 0.0_f64;
            for (r, &gap) in state.reaction.iter_mut().zip(&residual) {
                *r = (*r + penalty * gap).max(0.0);
                if *r > 0.5 {
                    active_gap = active_gap.max(gap.abs());
                }
                overlap = overlap.max(gap);
                force += *r;
            }
            if overlap < 7.0e-6
                && active_gap < 14.0e-6
                && (force - load).abs() < 6.0
                && stationarity < 0.065
            {
                return Ok(state.displacement[count - 1] * HEIGHT_SCALE);
            }
            if iteration == 7 || iteration == 15 {
                penalty *= 2.0;
            }
        }
        Err("finite loaded-radius shell contact failed to equilibrate")
    }

    fn objective(
        &self,
        x: &[f64],
        reaction: &[f64],
        penalty: f64,
        load: f64,
        gradient: &mut [f64],
        field: &mut Field,
    ) -> f64 {
        let (height_parameter, x) = x.split_last().expect("finite shell needs a height");
        let (d_height, gradient) = gradient
            .split_last_mut()
            .expect("finite shell needs a height");
        let compression = height_parameter * HEIGHT_SCALE;
        field.unwhiten(x, &self.lower);
        field.g_modal.fill([0.0; 3]);
        let mut value = -load * compression;
        for angle in &self.radians {
            field.forward(angle, true);
            for (j, strip) in self.strips.iter().enumerate() {
                value += strip.correction(
                    &field.u[j..j + 2],
                    &field.du[j..j + 2],
                    angle.weight,
                    self.pressure,
                    &mut field.g_u[j..j + 2],
                    &mut field.g_du[j..j + 2],
                );
            }
            field.backward(angle, true);
        }
        let mut force = 0.0;
        let free_nodes = self.strips.len();
        for (k, angle) in self.road.iter().enumerate() {
            field.forward(angle, false);
            let offset = k * free_nodes;
            for j in 0..free_nodes {
                let [r, _, v] = field.u[j];
                let signed =
                    compression - self.gap[offset + j] + r * angle.cosine[1] - v * angle.sine[1];
                let old = reaction[offset + j];
                let trial = old + penalty * signed;
                if trial > 0.0 {
                    value += signed * (old + 0.5 * penalty * signed);
                    force += trial;
                    field.g_u[j][0] += trial * angle.cosine[1];
                    field.g_u[j][2] -= trial * angle.sine[1];
                } else {
                    value -= old * old / (2.0 * penalty);
                }
            }
            field.backward(angle, false);
        }
        *d_height = (force - load) * HEIGHT_SCALE;
        field.whiten_gradient(gradient, &self.lower);
        for (g, &q) in gradient.iter_mut().zip(x) {
            value += 0.5 * q * q;
            *g += q;
        }
        value
    }

    fn road_residual(&self, field: &mut Field, x: &[f64], residual: &mut [f64]) {
        let (height_parameter, x) = x.split_last().expect("finite shell needs a height");
        let compression = height_parameter * HEIGHT_SCALE;
        field.unwhiten(x, &self.lower);
        for (k, angle) in self.road.iter().enumerate() {
            field.forward(angle, false);
            for (j, [r, _, v]) in field.u.iter().take(self.strips.len()).copied().enumerate() {
                let i = k * self.strips.len() + j;
                residual[i] = compression - self.gap[i] + r * angle.cosine[1] - v * angle.sine[1];
            }
        }
    }
}

struct Field {
    u: Vec<Vec3>,
    du: Vec<Vec3>,
    g_u: Vec<Vec3>,
    g_du: Vec<Vec3>,
    modal: Vec<Vec3>,
    g_modal: Vec<Vec3>,
    work: Vec<f64>,
    nodes: usize,
}

impl Field {
    fn new(nodes: usize, free: usize) -> Self {
        Self {
            u: vec![[0.0; 3]; nodes],
            du: vec![[0.0; 3]; nodes],
            g_u: vec![[0.0; 3]; nodes],
            g_du: vec![[0.0; 3]; nodes],
            modal: vec![[0.0; 3]; (MODES + 1) * nodes],
            g_modal: vec![[0.0; 3]; (MODES + 1) * nodes],
            work: vec![0.0; free],
            nodes,
        }
    }

    fn unwhiten(&mut self, values: &[f64], lower: &[Vec<Vec<f64>>]) {
        let size = self.work.len();
        self.modal.fill([0.0; 3]);
        for (n, factor) in lower.iter().enumerate() {
            let values = &values[n * size..(n + 1) * size];
            self.work.copy_from_slice(values);
            for j in (0..size).rev() {
                let q = self.work[j] / factor[j][j];
                for (v, &f) in self.work[..j].iter_mut().zip(&factor[j][..j]) {
                    *v -= f * q;
                }
                let local = if j == 0 { 0 } else { j + 1 };
                if n != 0 || local % 3 != 2 {
                    self.modal[n * self.nodes + local / 3][local % 3] = q;
                }
            }
        }
    }

    fn whiten_gradient(&mut self, output: &mut [f64], lower: &[Vec<Vec<f64>>]) {
        let size = self.work.len();
        for (n, factor) in lower.iter().enumerate() {
            let dst = &mut output[n * size..(n + 1) * size];
            for j in 0..size {
                let local = if j == 0 { 0 } else { j + 1 };
                let q = self.g_modal[n * self.nodes + local / 3][local % 3];
                let v = if n == 0 && local % 3 == 2 { 0.0 } else { q };
                let known: f64 = factor[j][..j]
                    .iter()
                    .zip(&dst[..j])
                    .map(|(a, b)| a * b)
                    .sum();
                dst[j] = (v - known) / factor[j][j];
            }
        }
    }

    fn forward(&mut self, angle: &Angle, angular_derivative: bool) {
        self.u.fill([0.0; 3]);
        self.g_u.fill([0.0; 3]);
        if angular_derivative {
            self.du.fill([0.0; 3]);
            self.g_du.fill([0.0; 3]);
        }
        for (n, shape) in self.modal.chunks_exact(self.nodes).enumerate() {
            let c = angle.cosine[n];
            let s = -angle.sine[n];
            for (u, q) in self.u.iter_mut().zip(shape) {
                u[0] += c * q[0];
                u[1] += c * q[1];
                u[2] += s * q[2];
            }
            if angular_derivative {
                let dc = n as f64 * s;
                let ds = -(n as f64) * c;
                for (du, q) in self.du.iter_mut().zip(shape) {
                    du[0] += dc * q[0];
                    du[1] += dc * q[1];
                    du[2] += ds * q[2];
                }
            }
        }
    }

    fn backward(&mut self, angle: &Angle, angular_derivative: bool) {
        for (n, modal) in self.g_modal.chunks_exact_mut(self.nodes).enumerate() {
            let c = angle.cosine[n];
            let s = -angle.sine[n];
            for (point, g) in modal.iter_mut().zip(&self.g_u) {
                point[0] += c * g[0];
                point[1] += c * g[1];
                point[2] += s * g[2];
            }
            if angular_derivative {
                let dc = n as f64 * s;
                let ds = -(n as f64) * c;
                for (point, g) in modal.iter_mut().zip(&self.g_du) {
                    point[0] += dc * g[0];
                    point[1] += dc * g[1];
                    point[2] += ds * g[2];
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::shell::{ShellLoadedRadius, ShellModel};
    use crate::{
        bus::Corner,
        tyre::{natural::NaturalConstruction, CornerSetup},
    };
    use fabrica::ConfigurationParser;

    #[test]
    fn finite_front_agrees_with_independent_shell_reference() {
        let parser =
            ConfigurationParser::from_json(include_str!("../../../../setup_01.json")).unwrap();
        let setup = CornerSetup {
            parser: &parser,
            corner: Corner::FrontLeft,
        };
        let construction = NaturalConstruction::from_setup(&setup, 0.003);
        let section = construction.solve(25.0 * 6894.757293168).unwrap();
        let meridian = construction.contact_meridian(&section).unwrap();
        let shell = FiniteContact::new(&meridian, &section, 0.0).unwrap();
        let mut state = State::default();
        for (load, expected_height) in [(4000.0, 0.33436), (6000.0, 0.32760), (8000.0, 0.32171)] {
            let height = section.radius - shell.compression(load, &mut state).unwrap();
            assert!(
                (height - expected_height).abs() < 0.00035,
                "at {load} N: {height} m"
            );
        }
    }

    #[test]
    fn two_spin_samples_track_the_finite_shell_at_road_speeds() {
        let parser =
            ConfigurationParser::from_json(include_str!("../../../../setup_01.json")).unwrap();
        let pressure = 25.0 * 6894.757293168;
        for corner in [Corner::FrontLeft, Corner::RearLeft] {
            let setup = CornerSetup { parser: &parser, corner };
            let construction = NaturalConstruction::from_setup(&setup, 0.003);
            let upright = construction.solve(pressure).unwrap();
            let fit = ShellLoadedRadius::new(&construction, &upright, ShellModel::Finite).unwrap();
            for speed in [150.0, 300.0] {
                let omega = speed / (3.6 * upright.radius);
                let spinning = construction.solve_at_spin(pressure, omega).unwrap();
                let meridian = construction.contact_meridian_at_spin(&spinning, omega).unwrap();
                let shell = FiniteContact::new(&meridian, &spinning, omega).unwrap();
                let mut state = State::default();
                for load in [4000.0, 6000.0, 8000.0] {
                    let reference_height = spinning.radius - shell.compression(load, &mut state).unwrap();
                    let mut lo = reference_height - 0.002;
                    let mut hi = reference_height + 0.002;
                    assert!(fit.evaluate(lo, pressure, omega).1 > load);
                    assert!(fit.evaluate(hi, pressure, omega).1 < load);
                    for _ in 0..23 {
                        let mid = 0.5 * (lo + hi);
                        if fit.evaluate(mid, pressure, omega).1 > load {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    let error_mm = (0.5 * (lo + hi) - reference_height).abs() * 1000.0;
                    eprintln!("{} {speed} km/h {load} N: {error_mm:.4} mm", corner.name());
                    assert!(error_mm < 0.25);
                }
            }
        }
    }
}
