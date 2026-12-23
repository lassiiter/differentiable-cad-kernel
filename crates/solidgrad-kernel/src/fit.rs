//! How closely the parts of a solid have to fit together.
//!
//! Everything is compared to the size of the solid. Exact parts fit to about
//! `FINEST`. Drawings from other programs are rounded, so a line that should end on
//! an arc can miss it by a little, and two faces that should be one can lie side by
//! side. Such parts need a looser fit, up to `LOOSEST`. Below it, two things are
//! taken to be the same.
//!
//! The fit in force belongs to the operation that runs. Without being asked, nothing
//! fits looser than `FINEST`, and what would need it is refused. `with_fit` allows
//! more. Every solid records the fit it was made with, and later operations on it
//! start from there.

use std::cell::Cell;

pub(crate) const FINEST: f64 = 1e-9;
pub(crate) const LOOSEST: f64 = 5e-6;

/// The fit in force and the loosest one allowed.
#[derive(Clone, Copy)]
struct Fit {
    now: f64,
    limit: f64,
}

thread_local!(static FIT: Cell<Fit> = const { Cell::new(Fit { now: FINEST, limit: FINEST }) });

/// The fit in force.
pub(crate) fn now() -> f64 {
    FIT.get().now
}

/// Restores the fit from before when it goes.
pub(crate) struct Scope(Fit);

impl Drop for Scope {
    fn drop(&mut self) {
        FIT.set(self.0);
    }
}

/// Use a fit that is no finer than this until the scope ends.
pub(crate) fn at_least(fit: f64) -> Scope {
    let before = FIT.get();
    let now = before.now.max(fit).min(LOOSEST);
    FIT.set(Fit { now, ..before });
    Scope(before)
}

/// Loosen the fit within the current scope, if that is allowed.
pub(crate) fn loosen(fit: f64) -> bool {
    let Fit { now, limit } = FIT.get();
    let now = now.max(fit);
    let allowed = now <= limit.max(FIT.get().now);
    if allowed {
        FIT.set(Fit { now, limit });
    }
    allowed
}

/// The fits to try, from the one in force to the loosest one allowed.
pub(crate) fn steps() -> impl Iterator<Item = f64> {
    let Fit { now, limit } = FIT.get();
    let coarser = [1e-8, 1e-7, 1e-6, LOOSEST].into_iter();
    std::iter::once(now).chain(coarser.filter(move |s| *s > now && *s <= limit))
}

/// Run `make` where parts may fit as loosely as `limit`, as a share of the size of
/// each solid. At most 5e-6 is used.
///
/// An operation loosens the fit only where it fails otherwise. If a part still
/// fails because its steps disagree, `make` runs again with a looser fit for all of
/// them. The error is that of the finest fit.
///
/// What is closer than the fit counts as the same, so values and derivatives are off
/// by about that much. `Solid::fit` tells what a part has used.
pub fn with_fit<T, E>(limit: f64, make: impl Fn() -> Result<T, E>) -> Result<T, E> {
    let _before = Scope(FIT.get());
    let limit = limit.clamp(now(), LOOSEST);
    FIT.set(Fit { now: now(), limit });
    let mut first = None;
    for step in steps() {
        let _at = at_least(step);
        match make() {
            Ok(made) => return Ok(made),
            Err(e) => first = first.or(Some(e)),
        }
    }
    Err(first.expect("there is always a step"))
}
