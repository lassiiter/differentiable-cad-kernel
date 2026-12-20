//! First nonlocal contact of normal disks along a finite circular helix.

use std::f64::consts::{PI, TAU};

/// Minimum common disk radius divided by the helix radius. The caller
/// already checks the local radius of curvature. Return None if it is
/// the only possible minimum. The path may wind in either direction.
pub(super) fn turn_limit(radius: f64, height: f64, turns: f64) -> Option<f64> {
    let turns = turns.abs();
    if turns <= 0.5 || height == 0. {
        return None;
    }
    let rise = (height / (TAU * turns * radius)).abs();
    let k = rise * rise;
    if k >= 1. {
        return None;
    }

    // Scale to unit radius and center the pair of sections at angles
    // ±u. Their planes meet at x = -k u/sin(u). The closest point
    // shared by equal disks lies on the x axis by symmetry. The square
    // of the required radius is
    //     F(u) = (1 + k u cot(u))² + k (1+k) u².
    // It suffices to consider u < pi. For later turns either u cot(u)
    // exceeds 1 (worse than u=0), or the same value occurs earlier
    // in (0,pi), with a smaller second term. At multiples of pi the
    // two normal planes are parallel and distinct.
    //
    // On (0,pi), F' has the sign of sin(u) cos(u) + k u. Search
    // backwards from pi using delta = pi-u, avoiding cancellation for
    // closely spaced turns. Positive g means F is decreasing with u.
    let g = |delta: f64| delta.sin() * delta.cos() - k * (PI - delta);
    let peak = (PI - k.acos()) * 0.5;
    if g(peak) <= 0. {
        return None;
    }
    let end = PI * (1. - turns).max(0.);
    if g(end) > 0. {
        // The path ends inside the decreasing interval. The two end
        // disks meet first. A chord-length test alone is insufficient.
        let u = PI - end;
        return Some((1. - k * u / end.tan()).hypot(rise * (1. + k).sqrt() * u));
    }
    if end >= peak {
        return None;
    }

    // The nonlocal minimum occurs at a chord normal to the path at
    // both ends, hence the radius is half the chord length. g is
    // increasing on [end, peak]. Bisection avoids a Newton step
    // across the nearby local maximum of F.
    let (mut lo, mut hi) = (end, peak);
    for _ in 0..64 {
        let mid = (lo + hi) * 0.5;
        if g(mid) > 0. {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let delta = (lo + hi) * 0.5;
    Some(delta.sin().hypot(rise * (PI - delta)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_turn_limit_is_a_doubly_normal_chord() {
        // Choose the half separation and solve sin(u) cos(u) + k u = 0
        // for k. The second root is the minimum for this angle.
        let u = 5. * PI / 6.;
        let k = -u.sin() * u.cos() / u;
        let expected = u.sin().hypot(k.sqrt() * u);
        for turns in [1., 1.25, -2., 8.] {
            for radius in [0.01, 1., 1e5] {
                let height = radius * k.sqrt() * turns * TAU;
                let actual = turn_limit(radius, height, turns).unwrap();
                assert!((actual - expected).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn finite_ends_can_meet_before_one_turn() {
        // The disks are closest at the two end caps in both cases.
        for (turns, limit) in [(0.999, 1.14792087274), (0.99905, 0.89823773574)] {
            let actual = 8. * turn_limit(8., 1.5, turns).unwrap();
            assert!((actual - limit).abs() < 1e-10);
        }
    }

    #[test]
    fn no_nonlocal_minimum_for_short_arcs_or_steep_helix() {
        assert!(turn_limit(1., 0.5, 0.25).is_none());
        assert!(turn_limit(1., 0., 0.75).is_none());
        assert!(turn_limit(1., 12., 2.).is_none());
        assert!(turn_limit(1., -20., -2.).is_none());
    }
}
