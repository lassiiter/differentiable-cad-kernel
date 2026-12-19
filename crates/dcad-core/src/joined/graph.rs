//! Recognize a subset of validated programs by following references from the
//! output. Unreachable nodes and parameter names carry no geometric meaning.
use super::*;
use crate::{EdgeQuerySpec as Query, Expr, NodeOp as Op, ProgramSpec};

pub(super) struct Graph<'a> {
    pub kind: Rounds,
    pub fields: [&'a Expr; 15],
    pub near_z: Option<&'a Expr>,
}

struct Drill<'a> {
    stock: usize,
    tool: [&'a Expr; 3],
    height: &'a Expr,
}

fn literal(e: &Expr, v: f64) -> bool {
    matches!(e, Expr::Const { value } if *value == v)
}

fn cut(nodes: &[Op], index: usize) -> Result<Drill<'_>, Error> {
    let Op::Difference { a, b } = &nodes[index] else {
        return Err(Error::Graph(index));
    };
    let Op::Translate { target, x, y, z } = &nodes[*b] else {
        return Err(Error::Graph(*b));
    };
    let Op::Cylinder {
        radius,
        height,
        segments: 48,
    } = &nodes[*target]
    else {
        return Err(Error::Graph(*target));
    };
    if !literal(z, -1.) {
        return Err(Error::Graph(*b));
    }
    Ok(Drill {
        stock: *a,
        tool: [radius, x, y],
        height,
    })
}

static ZERO: Expr = Expr::Const { value: 0. };

pub(super) fn match_graph(spec: &ProgramSpec) -> Result<Graph<'_>, Error> {
    let nodes = &spec.nodes;
    let Op::Translate {
        target: yaw,
        x,
        y,
        z,
    } = &nodes[spec.output]
    else {
        return Err(Error::Graph(spec.output));
    };
    let Op::Rotate {
        target: pitch,
        x_deg: a,
        y_deg: b,
        z_deg: rz,
    } = &nodes[*yaw]
    else {
        return Err(Error::Graph(*yaw));
    };
    if !literal(a, 0.) || !literal(b, 0.) {
        return Err(Error::Graph(*yaw));
    }
    let Op::Rotate {
        target: body,
        x_deg: rx,
        y_deg: c,
        z_deg: d,
    } = &nodes[*pitch]
    else {
        return Err(Error::Graph(*pitch));
    };
    if !literal(c, 0.) || !literal(d, 0.) {
        return Err(Error::Graph(*pitch));
    }
    let second = cut(nodes, *body)?;
    let first = cut(nodes, second.stock)?;
    let (cube, kind, r, near_z) = match &nodes[first.stock] {
        Op::Cube { .. } => (first.stock, Rounds::Plain, &ZERO, None),
        Op::Fillet { target, radius } => (*target, Rounds::All, radius, None),
        Op::EdgeBlend {
            target,
            query,
            size,
            shape,
        } if literal(shape, 1.) => match query {
            Query::Near { point: [u, v, w] } if literal(u, 0.) && literal(v, 0.) => {
                (*target, Rounds::Origin, size, Some(w))
            }
            Query::Direction {
                axis: [u, v, w],
                tol_deg,
            } if literal(u, 0.) && literal(v, 0.) && literal(w, 1.) && literal(tol_deg, 5.) => {
                (*target, Rounds::Vertical, size, None)
            }
            _ => return Err(Error::Graph(first.stock)),
        },
        _ => return Err(Error::Graph(first.stock)),
    };
    let Op::Cube { sx, sy, sz } = &nodes[cube] else {
        return Err(Error::Graph(cube));
    };
    // The kernel constructs exactly this through extent. Equality of the
    // current numbers alone would silently turn some blind edits into holes.
    for drill in [&first, &second] {
        if !matches!(drill.height, Expr::Add { a,b } if **a == *sz && literal(b,2.)) {
            return Err(Error::Depth);
        }
    }
    let [r1, x1, y1] = first.tool;
    let [r2, x2, y2] = second.tool;
    Ok(Graph {
        kind,
        near_z,
        fields: [sx, sy, sz, r, r1, x1, y1, r2, x2, y2, rx, rz, x, y, z],
    })
}
