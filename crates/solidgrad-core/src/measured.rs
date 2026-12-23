//! Distances on a captured part, in world coordinates.

use solidgrad_kernel::{self as kernel, Body, Reach};

use crate::capture::Capture;
use crate::error::CoreError;
use crate::evaluate::{shift, sum};

type Vec3 = [f64; 3];

/// A distance, where it was measured and how it changes.
#[derive(Debug, Clone)]
pub struct Measured {
    pub value: f64,
    pub ends: [Vec3; 2],
    /// The faces at each end.
    pub between: [String; 2],
    /// Per parameter. `None` where there is no derivative.
    pub rates: Vec<Option<f64>>,
    /// The rate as a given point moves. `None` where there is none.
    pub way: Option<Vec3>,
}

fn fail(e: kernel::Error) -> CoreError {
    CoreError::CadBuild(format!("measure: {e}"))
}

impl Capture {
    fn body(&self) -> Result<Body<'_>, CoreError> {
        Body::new(&self.built.part.solid).map_err(fail)
    }

    fn measured(&self, r: Reach) -> Measured {
        let at = self.built.part.at.each_ref().map(|x| x.v);
        let mut rates = r.rates;
        // Parameters that this part does not depend on.
        rates.resize(self.theta.len(), Some(0.0));
        for &k in &self.built.kinks {
            rates[k] = None;
        }
        let names = self.built.names.iter();
        let mut names: Vec<_> = names.map(|(name, own)| (own, name)).collect();
        names.sort_by_key(|(own, _)| std::cmp::Reverse(own.len()));
        // An edge has the names of both its faces.
        let known = |own: &str| {
            let name = |own: &str| {
                let hit = names.iter().find(|(o, _)| *o == own);
                hit.map_or(own.to_string(), |(_, name)| name.to_string())
            };
            own.split(" & ").map(name).collect::<Vec<_>>().join(" & ")
        };
        Measured {
            value: r.size,
            ends: r.ends.map(|p| std::array::from_fn(|k| p[k] + at[k])),
            between: r.between.each_ref().map(|n| known(n)),
            rates,
            way: r.way,
        }
    }

    /// The distance to another part that has the same parameters. Zero if they
    /// touch or overlap.
    pub fn distance(&self, other: &Capture) -> Result<Measured, CoreError> {
        if self.theta != other.theta {
            return Err(CoreError::InvalidSpec(
                "both parts must be built with the same parameters".into(),
            ));
        }
        let (a, b) = (&self.built.part, &other.built.part);
        let moved = b.solid.placed(&shift(sum(&b.at, &a.at, -1.0)));
        let there = Body::new(&moved).map_err(fail)?;
        let mut out = self.measured(self.body()?.distance(&there).map_err(fail)?);
        // The other part has names of its own.
        let theirs = other.measured(Reach {
            size: 0.0,
            ends: out.ends,
            on: [kernel::Feature::Free; 2],
            between: out.between.clone(),
            rates: vec![],
            way: None,
        });
        out.between[1] = theirs.between[1].clone();
        for &k in &other.built.kinks {
            out.rates[k] = None;
        }
        Ok(out)
    }

    /// Distances of points from the surface, negative inside.
    pub fn signed_distances(&self, points: &[Vec3]) -> Result<Vec<Measured>, CoreError> {
        let body = self.body()?;
        let part = &self.built.part;
        let one = |p: &Vec3| {
            let mut out = self.measured(body.signed(&part.local(*p)).map_err(fail)?);
            // As the part moves away, the point moves the other way in it.
            for (k, rate) in out.rates.iter_mut().enumerate() {
                let drift = part.at.each_ref().map(|x| *x.d.get(k).unwrap_or(&0.0));
                if drift != [0.0; 3] {
                    let gain = out
                        .way
                        .map(|w| (0..3).map(|i| w[i] * drift[i]).sum::<f64>());
                    *rate = rate.zip(gain).map(|(r, g)| r - g);
                }
            }
            Ok(out)
        };
        points.iter().map(one).collect()
    }

    /// The least and the greatest coordinate along each axis.
    pub fn extent(&self) -> Result<[[Measured; 2]; 3], CoreError> {
        let mut axis = 0;
        let all = self.body()?.extent().map_err(fail)?;
        Ok(all.map(|both| {
            let at = &self.built.part.at[axis];
            axis += 1;
            both.map(|r| {
                let mut out = self.measured(r);
                out.value += at.v;
                for (rate, d) in out.rates.iter_mut().zip(&at.d) {
                    *rate = rate.map(|r| r + d);
                }
                out
            })
        }))
    }

    /// The thinnest wall, or none if the part has no opposite sides. Sides that
    /// open by up to `opening` radians count as opposite.
    pub fn thinnest(&self, opening: f64) -> Result<Option<Measured>, CoreError> {
        let found = self.body()?.thinnest(opening).map_err(fail)?;
        Ok(found.map(|r| self.measured(r)))
    }
}
