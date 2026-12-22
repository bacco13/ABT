//! Contact-frame transformations for internally enveloped road planes.
//!
//! The tyre laws retain their normal load and tangential force convention.
//! Only kinematics and the reaction applied to the vehicle are transformed.

use crate::bus::{Corner, TyreData};
use crate::world::rotate;
use fabrica::ModelType;
use prodeodiff::Scalar;

#[inline]
fn dot<V: Scalar>(a: [V; 3], b: [V; 3]) -> V {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross<V: Scalar>(a: [V; 3], b: [V; 3]) -> [V; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Orthonormal tyre-road frame, expressed in the chassis yaw frame (Z up).
/// The wheel axle projected onto the road gives the lateral tangent; its
/// cross product with the unit road normal gives the rolling direction.
/// The signed camber is the angle between the wheel axle and road plane.
#[derive(Clone, Copy, Debug)]
pub struct ContactFrame<V> {
    pub longitudinal: [V; 3],
    pub lateral: [V; 3],
    pub normal: [V; 3],
    pub camber: V, // [rad] signed about the longitudinal contact axis
}

impl<V: Scalar> ContactFrame<V> {
    /// n is an upward unit normal in the chassis yaw frame [-]; steer
    /// and signed camber [rad] define the actual wheel axle.
    pub fn new(normal: [V; 3], steer: V, signed_camber: V) -> Self {
        let (ss, cs) = (steer.sin(), steer.cos());
        let (sg, cg) = (signed_camber.sin(), signed_camber.cos());
        let axle = [-ss * cg, cs * cg, sg];
        let along_normal = dot(axle, normal);
        let forward = cross(axle, normal);
        // A nearly vertical axle is outside the tyre model's normal
        // operating range, but do not divide by zero at that singularity.
        let length = dot(forward, forward)
            .max(V::from_f64(1e-20))
            .sqrt();
        let longitudinal = forward.map(|v| v / length);
        let lateral = cross(normal, longitudinal);
        Self {
            longitudinal,
            lateral,
            normal,
            camber: (along_normal / length).atan(),
        }
    }

    /// Project a hub velocity [m/s] onto the rolling and lateral tangents.
    pub fn tangent_velocity(&self, velocity: [V; 3]) -> (V, V) {
        (
            dot(velocity, self.longitudinal),
            dot(velocity, self.lateral),
        )
    }

    /// Reconstruct the 3D reaction [N] from contact-frame Fx, Fy, Fz.
    /// Rotation preserves force magnitude and the normal/tangential split.
    pub fn reaction(&self, force: [V; 3]) -> [V; 3] {
        resolve_reaction(
            self.longitudinal,
            self.lateral,
            self.normal,
            force,
        )
    }
}

fn resolve_reaction<V: Scalar>(x: [V; 3], y: [V; 3], n: [V; 3], force: [V; 3]) -> [V; 3] {
    std::array::from_fn(|i| x[i] * force[0] + y[i] * force[1] + n[i] * force[2])
}

/// Signed camber wheel-side convention: both corners report negative static
/// camber for inward tilt, whereas the contact frame uses a single Y-left axis.
fn side<M: ModelType>(corner: Corner) -> M::Value {
    M::c(if corner.is_left() { 1.0 } else { -1.0 })
}

/// Build the basis from the mechanical (not yet road-relative) camber.
/// World-to-body rotation changes X/Y but leaves the vertical axis unchanged.
fn frame<M: ModelType>(t: &TyreData<M>, corner: Corner, yaw: M::Value) -> ContactFrame<M::Value> {
    let (nx, ny) = rotate(t.ground_n_x, t.ground_n_y, -yaw);
    ContactFrame::new(
        [nx, ny, t.ground_n_z],
        t.steer,
        side::<M>(corner) * t.camber,
    )
}

/// Resolve the local tyre velocity and road-relative camber before slip,
/// footprint and normal-load evaluation. Publish the same basis for the
/// later force transformation, so kinematics and forces are adjoint.
pub fn kinematics<M: ModelType>(
    t: &mut TyreData<M>,
    corner: Corner,
    yaw: M::Value,
    hub_velocity: [M::Value; 3],
) {
    if t.ground_profile <= M::c(0.5) {
        return;
    }
    let f = frame(t, corner, yaw);
    (t.u, t.v) = f.tangent_velocity(hub_velocity);
    t.camber = side::<M>(corner) * f.camber;
    t.road_tangent_x = f.longitudinal;
    t.road_tangent_y = f.lateral;
}

/// Publish reaction in body yaw axes [N] and the vertical component of
/// aligning torque [N m]. The externally supplied legacy road planes retain
/// their original planar force convention.
pub fn reaction<M: ModelType>(t: &mut TyreData<M>, yaw: M::Value) {
    if t.ground_profile > M::c(0.5) {
        let (nx, ny) = rotate(t.ground_n_x, t.ground_n_y, -yaw);
        let normal = [nx, ny, t.ground_n_z];
        t.f_contact_body = resolve_reaction(
            t.road_tangent_x,
            t.road_tangent_y,
            normal,
            [t.f_x, t.f_y, t.f_z],
        );
        t.m_aligning_body_z = t.m_z * normal[2];
    } else {
        let (fx, fy) = rotate(t.f_x, t.f_y, t.steer);
        t.f_contact_body = [fx, fy, t.f_z];
        t.m_aligning_body_z = t.m_z;
    }
}

/// Vertical component [N] used in the globally vertical unsprung equation.
/// A standalone tyre rig (no internal road) still uses its prescribed Fz.
pub(crate) fn vertical_reaction<M: ModelType>(t: &TyreData<M>) -> M::Value {
    if t.ground_profile > M::c(0.5) {
        t.f_contact_body[2]
    } else {
        t.f_z
    }
}
