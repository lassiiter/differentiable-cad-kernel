//! A grid index alone cannot identify the support of a moving sample.
//! Distinct pairs can move separate intervals of the same line.
use std::ops::RangeInclusive;

pub(super) struct Divider {
    pub pair: [usize; 2],
    pub axis: usize,
    pub line: u32,
    pub mid: f64,
    pub span: RangeInclusive<u32>,
    pub web: Option<(u32, u32)>,
}

pub(super) fn intersects(a: [u32; 4], b: [u32; 4]) -> bool {
    a[0] < b[1] && b[0] < a[1] && a[2] < b[3] && b[2] < a[3]
}

/// Pair only isolated overlaps that can be separated along one axis.
/// Do not modify any other window or attach two drivers to one node.
pub(super) fn partition(
    boxes: &mut [[u32; 4]],
    rims: &[[f64; 4]],
    index: impl Fn(f64) -> f64,
    n: u32,
) -> Option<Vec<Divider>> {
    let mut occupied = vec![false; boxes.len()];
    let mut cuts = Vec::new();
    for (i, &b) in boxes.iter().enumerate() {
        for (j, &a) in boxes[..i].iter().enumerate() {
            if !intersects(a, b) {
                continue;
            }
            if occupied[i] || occupied[j] {
                return None;
            }
            occupied[i] = true;
            occupied[j] = true;
            let axis =
                (0..2).find(|&k| rims[i][k + 2] < rims[j][k] || rims[j][k + 2] < rims[i][k])?;
            let [lo, hi] = if rims[i][axis] < rims[j][axis] {
                [i, j]
            } else {
                [j, i]
            };
            let mid = (rims[lo][axis + 2] + rims[hi][axis]) / 2.;
            let line = index(mid).round() as u32;
            let k = 2 * (1 - axis);
            // The facing arcs must share a projection across the strip.
            if line == 0
                || line >= n
                || rims[i][3 - axis].min(rims[j][3 - axis])
                    <= rims[i][1 - axis].max(rims[j][1 - axis])
            {
                return None;
            }
            cuts.push(Divider {
                pair: [lo, hi],
                axis,
                line,
                mid,
                span: a[k].min(b[k])..=a[k + 1].max(b[k + 1]),
                web: None,
            });
        }
    }
    for cut in &cuts {
        let [a, b] = cut.pair;
        let k = 2 * cut.axis;
        if boxes[a][k] >= cut.line || boxes[b][k + 1] <= cut.line {
            return None;
        }
        boxes[a][k + 1] = cut.line;
        boxes[b][k] = cut.line;
        for h in cut.pair {
            boxes[h][2 - k] = *cut.span.start();
            boxes[h][3 - k] = *cut.span.end();
        }
    }
    for cut in &cuts {
        let k = 2 * cut.axis;
        for (h, b) in boxes.iter().enumerate() {
            if cut.pair.contains(&h) {
                continue;
            }
            if cut.pair.iter().any(|&j| intersects(boxes[j], *b))
                || (b[k] <= cut.line
                    && cut.line <= b[k + 1]
                    && b[2 - k] <= *cut.span.end()
                    && b[3 - k] >= *cut.span.start())
            {
                return None;
            }
        }
    }
    Some(cuts)
}
