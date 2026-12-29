//! Fiber (push-cutter) contours for the quad tree (#46).
//!
//! The quad tree stops at boundary cells of a coarse size. On each such cell
//! edge (a fiber at the level) where the ball's centre crosses from inside the
//! offset to outside it, the crossing is found exactly (to the tolerance) by
//! bracketing the distance to the part. The crossings are joined across each
//! cell as in marching squares, chords that miss the contour by more than the
//! contour error get exact contour points added, and every cell is then proven
//! in full: the part of it outside the contour is clear of the part at the
//! protected radius (filled triangles), the part inside is within the inflated
//! radius plus the contour error of the part (a single-prism witness, whose
//! distance is convex). A cell that cannot be proven is split into quarters,
//! which keep the crossings on its own edges, so its neighbours still meet it.
//! Where the contour turns out to cross an edge twice, the edge is halved for
//! both of its cells. Where that does not do either, the level tries again on
//! cells half the size, down to the quad tree's finest cells.
use super::*;
use std::collections::{BTreeSet, HashMap, HashSet};

pub(super) struct Fiber<'a> {
    pub surface: &'a PreparedSurface,
    pub origin: Point,
    pub cell: f64,
    pub z: f64,
    pub radius: f64,
    pub protected: f64,
    pub error: f64,
    pub tolerance: f64,
}

/// A cell edge, in finest-grid units: horizontal (y fixed) or vertical (x
/// fixed), from `a` to `a + size` along the free axis. Both cells sharing an
/// edge look it up by the same key, so their chords meet exactly.
type EdgeKey = (bool, u32, u32, u32);

/// A cell's chords (start edge, end edge, points from the start crossing to
/// the end one) and how far they leave the part at most.
type CellPieces = (Vec<(EdgeKey, EdgeKey, Vec<Point>)>, f64);

pub(super) struct Solved {
    pub loops: Vec<Vec<Point>>,
    pub excess: f64,
    pub points: usize,
}

/// Why a level could not be finished at this cell size.
pub(super) enum Refine {
    Cell,
    Fatal(String),
}
impl From<String> for Refine {
    fn from(e: String) -> Self {
        Refine::Fatal(e)
    }
}

const MAX_SEGMENT_DEPTH: u32 = 10;
const MAX_PROOF_DEPTH: u32 = 8;
/// Convex corners move out to this share of the contour error.
const PUSH_OUT: f64 = 0.85;

impl Fiber<'_> {
    fn bound(&self) -> f64 {
        self.radius + self.error - 16. * self.tolerance
    }
    fn at(&self, p: [u32; 2]) -> Point {
        [
            self.origin[0] + p[0] as f64 * self.cell,
            self.origin[1] + p[1] as f64 * self.cell,
        ]
    }
    fn p3(&self, p: Point) -> Vec3 {
        [p[0], p[1], self.z]
    }
    /// Distance from the ball centre at `p` to the part, past reach = far.
    fn distance(
        &self,
        p: Point,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<(f64, Option<DistanceWitnessRef>), String> {
        Ok(
            match self
                .surface
                .level_distance(self.p3(p), self.radius, work, cancel)?
            {
                Some(d) => (d.distance_mm, Some(DistanceWitnessRef(d.witness))),
                None => (f64::INFINITY, None),
            },
        )
    }
    /// The level set the crossings lie on: halfway into the contour error
    /// outside the inflated radius, so a chord between two crossings may
    /// sag towards the part by up to half the error plus the safety margin
    /// (as the quad tree's cell corners, which lie between the two).
    pub(super) fn level(&self) -> f64 {
        self.radius + self.error / 2.
    }
    fn inside(&self, d: f64) -> bool {
        d < self.level()
    }
    /// The contour crossing on the segment from `a` (inside) to `b`
    /// (outside), returned on the outside side of the bracket: its distance
    /// is at least the radius, and the true crossing is within the
    /// tolerance of it.
    fn crossing(
        &self,
        a: Point,
        b: Point,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<Point, String> {
        let point = |t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
        let length = metallic::hypot(b[0] - a[0], b[1] - a[1]);
        let far = self.level() + length + 1.;
        let g = |t: f64, work: &mut SurfaceWork| -> Result<f64, String> {
            let d = self.distance(point(t), work, cancel)?.0;
            Ok(d.min(far) - self.level())
        };
        let (mut lo, mut hi) = (0f64, 1f64);
        let (mut glo, mut ghi) = (g(lo, work)?, g(hi, work)?);
        if !(glo < 0. && ghi >= 0.) {
            return Err("waterline fiber crossing is not bracketed".into());
        }
        let xtol = (self.tolerance / length.max(1e-9)).max(f64::EPSILON * 8.);
        let mut side = 0i32;
        for _ in 0..200 {
            if hi - lo <= xtol {
                break;
            }
            // Illinois regula falsi, kept inside the bracket.
            let mut t = (lo * ghi - hi * glo) / (ghi - glo);
            if !(t > lo && t < hi) || !t.is_finite() {
                t = (lo + hi) / 2.;
            }
            let gt = g(t, work)?;
            if gt < 0. {
                lo = t;
                glo = gt;
                if side == -1 {
                    ghi /= 2.;
                }
                side = -1;
            } else {
                hi = t;
                ghi = gt;
                if side == 1 {
                    glo /= 2.;
                }
                side = 1;
            }
        }
        if hi - lo > xtol {
            return Err("waterline fiber crossing did not converge".into());
        }
        Ok(point(hi))
    }

    /// Solve a level from its boundary cells of size `size` (finest units).
    pub(super) fn solve(
        &self,
        cells: &[(u32, u32)],
        size: u32,
        workers: usize,
        cancel: &impl CancelSignal,
    ) -> Result<(Result<Solved, Refine>, SurfaceWork), String> {
        let mut work = SurfaceWork::default();
        // Corner distances, each computed once.
        let mut corner_keys: Vec<[u32; 2]> = cells
            .iter()
            .flat_map(|&(x, y)| [[x, y], [x + size, y], [x + size, y + size], [x, y + size]])
            .collect();
        corner_keys.sort_unstable();
        corner_keys.dedup();
        let values = crate::roughing::parallel::ordered(
            corner_keys.len().div_ceil(256),
            workers,
            cancel,
            |chunk, signal| {
                let mut w = SurfaceWork::default();
                let mut out = vec![];
                for k in &corner_keys[chunk * 256..((chunk + 1) * 256).min(corner_keys.len())] {
                    let stop = || signal.is_cancelled();
                    out.push(self.distance(self.at(*k), &mut w, &stop)?.0);
                }
                Ok((out, w))
            },
            |_| Ok(()),
        )?;
        let mut corners: HashMap<[u32; 2], f64> = HashMap::with_capacity(corner_keys.len());
        let mut flat = vec![];
        for (v, w) in values {
            flat.extend(v);
            work = sum(work, w);
        }
        for (k, d) in corner_keys.iter().zip(flat) {
            corners.insert(*k, d);
        }
        // Crossings on every edge whose ends differ.
        let mut edge_keys: Vec<EdgeKey> = vec![];
        for &(x, y) in cells {
            for key in [
                (true, y, x, size),
                (true, y + size, x, size),
                (false, x, y, size),
                (false, x + size, y, size),
            ] {
                let (a, b) = ends(key);
                if self.inside(corners[&a]) != self.inside(corners[&b]) {
                    edge_keys.push(key);
                }
            }
        }
        edge_keys.sort_unstable();
        edge_keys.dedup();
        let values = crate::roughing::parallel::ordered(
            edge_keys.len().div_ceil(64),
            workers,
            cancel,
            |chunk, signal| {
                let mut w = SurfaceWork::default();
                let mut out = vec![];
                for key in &edge_keys[chunk * 64..((chunk + 1) * 64).min(edge_keys.len())] {
                    let stop = || signal.is_cancelled();
                    let (a, b) = ends(*key);
                    let (a, b) = if self.inside(corners[&a]) {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    out.push(self.crossing(self.at(a), self.at(b), &mut w, &stop)?);
                }
                Ok((out, w))
            },
            |_| Ok(()),
        )?;
        let mut crossings: HashMap<EdgeKey, Point> = HashMap::with_capacity(edge_keys.len());
        let mut flat = vec![];
        for (v, w) in values {
            flat.extend(v);
            work = sum(work, w);
        }
        for (k, p) in edge_keys.iter().zip(flat) {
            crossings.insert(*k, p);
        }
        // Every cell: its chords, refined and proven. A cell that finds an
        // edge crossed twice asks for it to be halved, and both of the edge's
        // cells are done again, until no cell asks.
        let index: HashMap<(u32, u32), usize> =
            cells.iter().enumerate().map(|(i, c)| (*c, i)).collect();
        let mut done: Vec<Option<CellPieces>> =
            std::iter::repeat_with(|| None).take(cells.len()).collect();
        let mut halved: HashSet<EdgeKey> = HashSet::new();
        let mut todo: Vec<usize> = (0..cells.len()).collect();
        while !todo.is_empty() {
            let results = crate::roughing::parallel::ordered(
                todo.len().div_ceil(16),
                workers,
                cancel,
                |chunk, signal| {
                    let mut w = SurfaceWork::default();
                    let (mut out, mut asked) = (vec![], vec![]);
                    for &i in &todo[chunk * 16..((chunk + 1) * 16).min(todo.len())] {
                        let stop = || signal.is_cancelled();
                        let (x, y) = cells[i];
                        let before = asked.len();
                        let r = self.cell(
                            [x, y, size],
                            &corners,
                            &crossings,
                            &halved,
                            &mut asked,
                            &mut w,
                            &stop,
                        )?;
                        if r.is_none() && asked.len() == before {
                            return Ok((None, asked, w));
                        }
                        out.push((i, r));
                    }
                    Ok((Some(out), asked, w))
                },
                |_| Ok(()),
            )?;
            let mut proven = true;
            let mut again = BTreeSet::new();
            for (r, asked, w) in results {
                // Every chunk's work counts, proven or not.
                work = sum(work, w);
                match r {
                    Some(r) => {
                        for (i, r) in r {
                            done[i] = r;
                        }
                    }
                    None => proven = false,
                }
                for key in asked {
                    if halved.insert(key) {
                        again.extend(
                            beside(key, size)
                                .into_iter()
                                .flatten()
                                .filter_map(|c| index.get(&c)),
                        );
                    }
                }
            }
            if !proven {
                return Ok((Err(Refine::Cell), work));
            }
            todo = again.into_iter().collect();
        }
        let mut pieces = vec![];
        let mut excess = 0f64;
        for cell in done {
            let Some((cell_pieces, e)) = cell else {
                return Ok((Err(Refine::Cell), work));
            };
            excess = excess.max(e);
            pieces.extend(cell_pieces);
        }
        // Join the chords into loops at their shared crossings.
        let mut by_start: HashMap<EdgeKey, usize> = HashMap::with_capacity(pieces.len());
        for (i, p) in pieces.iter().enumerate() {
            if by_start.insert(p.0, i).is_some() {
                return Ok((
                    Err(Refine::Fatal("waterline fiber chords share a start".into())),
                    work,
                ));
            }
        }
        let mut seen = vec![false; pieces.len()];
        let mut loops = vec![];
        let mut points = 0;
        for first in 0..pieces.len() {
            if seen[first] {
                continue;
            }
            let mut ring: Vec<Point> = vec![];
            let mut i = first;
            loop {
                cancelled(cancel)?;
                if seen[i] {
                    return Ok((
                        Err(Refine::Fatal("waterline fiber chord repeated".into())),
                        work,
                    ));
                }
                seen[i] = true;
                let piece = &pieces[i];
                // Each chord's last point is the next chord's first.
                ring.extend_from_slice(&piece.2[..piece.2.len() - 1]);
                // Every crossing lies on two boundary cells' edges, so a
                // loop closes; if one does not, the level is not proven at
                // this size and is tried on smaller cells.
                let Some(&next) = by_start.get(&piece.1) else {
                    return Ok((Err(Refine::Cell), work));
                };
                if next == first {
                    break;
                }
                i = next;
            }
            ring.dedup();
            if ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            if ring.len() < 3 {
                return Ok((Err(Refine::Cell), work));
            }
            if self.scrap(&ring, size, &mut work, cancel)? {
                continue;
            }
            // Start at the lowest point (then leftmost), and list the loops
            // by their starts, as the grid boundary's trace does: where a
            // loop starts decides how slope limits split it and the order
            // its pieces are cut in.
            let start = (0..ring.len())
                .min_by(|&a, &b| {
                    (ring[a][1], ring[a][0])
                        .partial_cmp(&(ring[b][1], ring[b][0]))
                        .unwrap()
                })
                .unwrap();
            ring.rotate_left(start);
            excess = excess.max(self.push_out(&mut ring, &mut work, cancel)?);
            points += ring.len();
            loops.push(ring);
        }
        loops.sort_by(|a, b| (a[0][1], a[0][0]).partial_cmp(&(b[0][1], b[0][0])).unwrap());
        Ok((
            Ok(Solved {
                loops,
                excess,
                points,
            }),
            work,
        ))
    }

    /// One cell (its corner and size), in quarters where it cannot be proven
    /// whole; `None` when they cannot be proven either, or when an edge the
    /// contour crosses twice has to be halved first: the edges `asked` for.
    /// A hard spot (a sharp inside corner of the contour) is small, and
    /// halving every cell of the level for it, again and again, made one level
    /// take a hundred times as long as its neighbours.
    #[allow(clippy::too_many_arguments)]
    fn cell(
        &self,
        [x, y, s]: [u32; 3],
        corners: &HashMap<[u32; 2], f64>,
        crossings: &HashMap<EdgeKey, Point>,
        halved: &HashSet<EdgeKey>,
        asked: &mut Vec<EdgeKey>,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<Option<CellPieces>, String> {
        let own = [
            (true, y, x, s),
            (true, y + s, x, s),
            (false, x, y, s),
            (false, x + s, y, s),
        ];
        if !own.iter().any(|key| halved.contains(key)) {
            let whole = self.whole_cell(x, y, s, corners, crossings, work, cancel)?;
            if whole.is_some() {
                return Ok(whole);
            }
        }
        if s < 2 {
            return Ok(None);
        }
        let h = s / 2;
        let mut near: HashMap<[u32; 2], f64> = HashMap::with_capacity(9);
        for (i, j) in (0..3).flat_map(|i| (0..3).map(move |j| (i, j))) {
            let k = [x + i * h, y + j * h];
            let d = if i != 1 && j != 1 {
                corners[&k]
            } else {
                self.distance(self.at(k), work, cancel)?.0
            };
            near.insert(k, d);
        }
        let mut cut: HashMap<EdgeKey, Point> = HashMap::with_capacity(8);
        // The halves of the cell's own edges that stay whole, by those edges.
        let mut whole_edge: HashMap<EdgeKey, EdgeKey> = HashMap::with_capacity(8);
        let mut open = vec![
            (true, y + h, x, h),
            (true, y + h, x + h, h),
            (false, x + h, y, h),
            (false, x + h, y + h, h),
        ];
        let before = asked.len();
        for key in own {
            let (horizontal, fixed, from, _) = key;
            let halves = [
                (horizontal, fixed, from, h),
                (horizontal, fixed, from + h, h),
            ];
            if halved.contains(&key) {
                open.extend(halves);
                continue;
            }
            let changes = halves.map(|half| {
                let (a, b) = ends(half);
                self.inside(near[&a]) != self.inside(near[&b])
            });
            whole_edge.extend(halves.map(|half| (half, key)));
            let expected = crossings.get(&key).map_or([false; 2], |p| {
                let along = usize::from(!horizontal);
                let first = p[along] <= self.at(ends(halves[0]).1)[along];
                cut.insert(halves[usize::from(!first)], *p);
                [first, !first]
            });
            if changes != expected {
                asked.push(key);
            }
        }
        if asked.len() > before {
            return Ok(None);
        }
        for key in open {
            let (a, b) = ends(key);
            let (a, b) = match (self.inside(near[&a]), self.inside(near[&b])) {
                (true, false) => (a, b),
                (false, true) => (b, a),
                _ => continue,
            };
            cut.insert(key, self.crossing(self.at(a), self.at(b), work, cancel)?);
        }
        let outer = |k: EdgeKey| whole_edge.get(&k).copied().unwrap_or(k);
        let (mut pieces, mut excess) = (vec![], 0f64);
        for (qx, qy) in [(x, y), (x + h, y), (x, y + h), (x + h, y + h)] {
            let quarter = self.cell([qx, qy, h], &near, &cut, halved, asked, work, cancel)?;
            let Some((quarter, e)) = quarter else {
                for key in &mut asked[before..] {
                    *key = outer(*key);
                }
                return Ok(None);
            };
            excess = excess.max(e);
            pieces.extend(
                quarter
                    .into_iter()
                    .map(|(a, b, line)| (outer(a), outer(b), line)),
            );
        }
        Ok(Some((pieces, excess)))
    }

    /// One cell: `None` when it cannot be proven at this size. Each piece is
    /// (start edge, end edge, points from the start crossing to the end one),
    /// the inside on its left.
    #[allow(clippy::too_many_arguments)]
    fn whole_cell(
        &self,
        x: u32,
        y: u32,
        s: u32,
        corners: &HashMap<[u32; 2], f64>,
        crossings: &HashMap<EdgeKey, Point>,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<Option<CellPieces>, String> {
        // Counter-clockwise: corners c0..c3 and the edge after each.
        let c = [[x, y], [x + s, y], [x + s, y + s], [x, y + s]];
        let edges: [EdgeKey; 4] = [
            (true, y, x, s),
            (false, x + s, y, s),
            (true, y + s, x, s),
            (false, x, y, s),
        ];
        let inside: [bool; 4] = std::array::from_fn(|i| self.inside(corners[&c[i]]));
        // Boundary walk: (point, Some(crossing index)) or corner.
        let mut walk: Vec<(Point, Option<usize>)> = vec![];
        let mut cross: Vec<(usize, bool)> = vec![]; // (edge, enters inside)
        for i in 0..4 {
            walk.push((self.at(c[i]), None));
            if inside[i] != inside[(i + 1) % 4] {
                let p = crossings[&edges[i]];
                walk.push((p, Some(cross.len())));
                cross.push((i, !inside[i]));
            }
        }
        // Pair each exit (inside to outside, going round) with an entry.
        let n = cross.len();
        let mut chords: Vec<(usize, usize)> = vec![]; // (exit, entry) crossing indices
        if n == 2 || n == 4 {
            if n == 4 && s < 2 {
                return Ok(None); // no grid point in its middle
            }
            let center_inside = if n == 4 {
                let m = self.at([x + s / 2, y + s / 2]);
                let mid = [m[0], m[1]];
                self.inside(self.distance(mid, work, cancel)?.0)
            } else {
                false
            };
            for k in 0..n {
                if cross[k].1 {
                    continue; // an entry
                }
                let partner = if n == 2 || center_inside {
                    (k + 1) % n
                } else {
                    (k + n - 1) % n
                };
                if !cross[partner].1 {
                    return Ok(None);
                }
                chords.push((k, partner));
            }
        } else if n != 0 {
            return Ok(None);
        }
        let point_of = |k: usize| -> Point {
            walk.iter()
                .find(|(_, idx)| *idx == Some(k))
                .map(|(p, _)| *p)
                .unwrap()
        };
        let lo = self.at([x, y]);
        let hi = self.at([x + s, y + s]);
        let mut polylines: Vec<Vec<Point>> = vec![];
        let mut excess = 0f64;
        for &(exit, entry) in &chords {
            let mut line = vec![point_of(exit), point_of(entry)];
            let Some(e) = self.refine_chord(&mut line, lo, hi, work, cancel)? else {
                return Ok(None);
            };
            excess = excess.max(e);
            polylines.push(line);
        }
        // Faces of the cell cut by the polylines, each proven.
        let crossing_line: Vec<(usize, bool)> = (0..n)
            .map(|k| {
                chords
                    .iter()
                    .enumerate()
                    .find_map(|(j, &(a, b))| {
                        if a == k {
                            Some((j, true))
                        } else if b == k {
                            Some((j, false))
                        } else {
                            None
                        }
                    })
                    .unwrap()
            })
            .collect();
        // The outside of each chord is proven clear at the inflated radius
        // beyond a copy of the chord moved outward by the contour error: a
        // piece of the part's offset is then never left out unless it lies
        // within the contour error of a chord. (The chord itself is clear at
        // the protected radius: `refine_chord`.)
        let w = self.error;
        let mut shifted: Vec<Vec<Point>> = vec![];
        for (j, line) in polylines.iter().enumerate() {
            let m = line.len();
            let mut out = Vec::with_capacity(m);
            for i in 0..m {
                if i == 0 || i == m - 1 {
                    // Along the cell edge, towards its outside corner.
                    let k = if i == 0 { chords[j].0 } else { chords[j].1 };
                    let (edge, enters) = cross[k];
                    let corner = if enters { c[edge] } else { c[(edge + 1) % 4] };
                    let q = self.at(corner);
                    let p = line[i];
                    let left = metallic::hypot(q[0] - p[0], q[1] - p[1]);
                    // Near the corner, half way to it; at the corner, the
                    // corner itself: what is left out lies within a few
                    // tolerances of the chord's end, far within the error.
                    let step = w.min(left / 2.);
                    if step <= 4. * self.tolerance {
                        out.push(q);
                        continue;
                    }
                    out.push([
                        p[0] + (q[0] - p[0]) * step / left,
                        p[1] + (q[1] - p[1]) * step / left,
                    ]);
                    continue;
                }
                let right = |a: Point, b: Point| {
                    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
                    let l = metallic::hypot(dx, dy).max(1e-300);
                    [dy / l, -dx / l]
                };
                let (u, v) = (right(line[i - 1], line[i]), right(line[i], line[i + 1]));
                let (nx, ny) = (u[0] + v[0], u[1] + v[1]);
                let l = metallic::hypot(nx, ny);
                if l < 0.5 {
                    return Ok(None);
                }
                let p = [line[i][0] + w * nx / l, line[i][1] + w * ny / l];
                if p[0] < lo[0] || p[1] < lo[1] || p[0] > hi[0] || p[1] > hi[1] {
                    return Ok(None);
                }
                out.push(p);
            }
            shifted.push(out);
        }
        // (polygon, proof): 0 inside, 1 clear at the inflated radius.
        let mut faces: Vec<(Vec<Point>, u8)> = vec![];
        if n == 0 {
            faces.push((
                walk.iter().map(|w| w.0).collect(),
                if inside[0] { 0 } else { 1 },
            ));
        } else {
            let pos: Vec<usize> = (0..n)
                .map(|k| walk.iter().position(|w| w.1 == Some(k)).unwrap())
                .collect();
            // The moved copy of crossing k (a chord's first or last point).
            let shifted_end = |k: usize| -> Point {
                let (line, first) = crossing_line[k];
                if first {
                    shifted[line][0]
                } else {
                    *shifted[line].last().unwrap()
                }
            };
            let mut started = vec![false; n];
            for k0 in 0..n {
                if started[k0] {
                    continue;
                }
                let mut face: Vec<Point> = vec![];
                let mut outer: Vec<Point> = vec![];
                let mut sign = None;
                let mut k = k0;
                let mut guard = 0;
                loop {
                    guard += 1;
                    if guard > 8 {
                        return Ok(None);
                    }
                    started[k] = true;
                    // Along the cell boundary from crossing k to the next one.
                    let mut j = pos[k];
                    face.push(walk[j].0);
                    outer.push(shifted_end(k));
                    loop {
                        j = (j + 1) % walk.len();
                        if let Some(next) = walk[j].1 {
                            k = next;
                            break;
                        }
                        let ci = c.iter().position(|q| self.at(*q) == walk[j].0).unwrap();
                        sign.get_or_insert(inside[ci]);
                        face.push(walk[j].0);
                        outer.push(walk[j].0);
                    }
                    // Then along the polyline from crossing k.
                    let (line, forward) = crossing_line[k];
                    let pts = &polylines[line];
                    let moved = &shifted[line];
                    if forward {
                        face.extend_from_slice(&pts[..pts.len() - 1]);
                        outer.extend_from_slice(&moved[..moved.len() - 1]);
                        k = chords[line].1;
                    } else {
                        face.extend(pts.iter().rev().take(pts.len() - 1));
                        outer.extend(moved.iter().rev().take(moved.len() - 1));
                        k = chords[line].0;
                    }
                    if k == k0 {
                        break;
                    }
                }
                let Some(sign) = sign else { return Ok(None) };
                faces.push(if sign { (face, 0) } else { (outer, 1) });
            }
        }
        for (face, proof) in faces {
            let mut face = face;
            face.dedup();
            if face.len() > 1 && face.first() == face.last() {
                face.pop();
            }
            let Some(triangles) = ear_clip(&face) else {
                return Ok(None);
            };
            for t in triangles {
                let ok = if proof == 0 {
                    match self.inside_proof(t, work, cancel, 0)? {
                        Some(e) => {
                            excess = excess.max(e);
                            true
                        }
                        None => false,
                    }
                } else {
                    self.surface.triangle_clear(
                        [self.p3(t[0]), self.p3(t[1]), self.p3(t[2])],
                        self.radius,
                        work,
                        cancel,
                    )?
                };
                if !ok {
                    return Ok(None);
                }
            }
        }
        let pieces = chords
            .iter()
            .zip(polylines)
            .map(|(&(a, b), line)| (edges[cross[a].0], edges[cross[b].0], line))
            .collect();
        Ok(Some((pieces, excess)))
    }

    /// Move each convex corner of a loop outward, onto the level set at
    /// most of the contour error out, where both its chords stay proven
    /// (within the error of the part, clear of it at the protected radius):
    /// the chords then use the whole band the contour error allows, as the
    /// quad tree's cell corners do, and simplification keeps fewer points.
    fn push_out(
        &self,
        ring: &mut [Point],
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<f64, String> {
        let n = ring.len();
        let target = self.radius + PUSH_OUT * self.error;
        let mut excess = 0f64;
        for i in 0..n {
            cancelled(cancel)?;
            let (a, v, b) = (ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]);
            if cross2(a, v, b) <= 0. {
                continue; // straight or concave
            }
            let right = |p: Point, q: Point| {
                let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
                let l = metallic::hypot(dx, dy).max(1e-300);
                [dy / l, -dx / l]
            };
            let (u, w) = (right(a, v), right(v, b));
            let (nx, ny) = (u[0] + w[0], u[1] + w[1]);
            let l = metallic::hypot(nx, ny);
            if l < 1e-9 {
                continue;
            }
            let reach = 2. * self.error;
            let far = [v[0] + reach * nx / l, v[1] + reach * ny / l];
            // The level set at the target between v and far.
            let (dv, _) = self.distance(v, work, cancel)?;
            let (df, _) = self.distance(far, work, cancel)?;
            if !(dv < target && df >= target) {
                continue;
            }
            let (mut lo, mut hi) = (v, far);
            for _ in 0..40 {
                let m = [(lo[0] + hi[0]) / 2., (lo[1] + hi[1]) / 2.];
                if self.distance(m, work, cancel)?.0 < target {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let q = lo;
            // The chord's bound when it is proven, else None.
            let ok = |p: Point, work: &mut SurfaceWork| -> Result<Option<f64>, String> {
                let Some(upper) = chord_bound(
                    self.surface,
                    self.p3(p),
                    self.p3(q),
                    self.radius,
                    self.bound(),
                    work,
                    cancel,
                )?
                else {
                    return Ok(None);
                };
                Ok(self
                    .surface
                    .segment_clear(self.p3(p), self.p3(q), self.protected, work, cancel)?
                    .then_some(upper))
            };
            let Some(ua) = ok(a, work)? else { continue };
            let Some(ub) = ok(b, work)? else { continue };
            ring[i] = q;
            // The moved corner's chords are part of the returned path.
            excess = excess.max(ua - self.radius).max(ub - self.radius);
        }
        Ok(excess)
    }

    /// Whether a hole of the contour, no wider than a cell of `size`, lies
    /// wholly within the contour error of the part. A slot that near the
    /// ball's own width is proven inside cell by cell, but for scraps where a
    /// grid line happens to run along its middle: too short to ramp into, one
    /// had the whole operation refused.
    fn scrap(
        &self,
        ring: &[Point],
        size: u32,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<bool, String> {
        let most = size as f64 * self.cell;
        let wide = |k: usize| {
            let (lo, hi) = ring
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    (lo.min(p[k]), hi.max(p[k]))
                });
            hi - lo > most
        };
        let area: f64 = (0..ring.len())
            .map(|i| cross2(ring[0], ring[i], ring[(i + 1) % ring.len()]))
            .sum();
        // The inside is on a chord's left, so a hole runs clockwise.
        if area >= 0. || wide(0) || wide(1) {
            return Ok(false);
        }
        let hole: Vec<Point> = ring.iter().rev().copied().collect();
        let Some(triangles) = ear_clip(&hole) else {
            return Ok(false);
        };
        for t in triangles {
            if self.inside_proof(t, work, cancel, 0)?.is_none() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Every point of the filled triangle is within the bound of the part:
    /// one prism's distance (convex) at its corners, else the distance at
    /// its centroid plus its reach, else its four halves.
    fn inside_proof(
        &self,
        t: [Point; 3],
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
        depth: u32,
    ) -> Result<Option<f64>, String> {
        let g = [
            (t[0][0] + t[1][0] + t[2][0]) / 3.,
            (t[0][1] + t[1][1] + t[2][1]) / 3.,
        ];
        let (d, witness) = self.distance(g, work, cancel)?;
        if let Some(w) = witness {
            let upper = t
                .iter()
                .map(|p| self.surface.witness_distance(self.p3(*p), w.0, work))
                .fold(0f64, f64::max);
            if upper <= self.bound() {
                return Ok(Some((upper - self.radius).max(0.)));
            }
        }
        let reach = t
            .iter()
            .map(|p| metallic::hypot(p[0] - g[0], p[1] - g[1]))
            .fold(0f64, f64::max);
        if d + reach <= self.bound() {
            return Ok(Some((d + reach - self.radius).max(0.)));
        }
        if depth >= MAX_PROOF_DEPTH {
            return Ok(None);
        }
        let m = |a: Point, b: Point| [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2.];
        let (m01, m12, m20) = (m(t[0], t[1]), m(t[1], t[2]), m(t[2], t[0]));
        let mut worst = 0f64;
        for child in [
            [t[0], m01, m20],
            [m01, t[1], m12],
            [m20, m12, t[2]],
            [m01, m12, m20],
        ] {
            match self.inside_proof(child, work, cancel, depth + 1)? {
                Some(e) => worst = worst.max(e),
                None => return Ok(None),
            }
        }
        Ok(Some(worst))
    }

    /// Add exact contour points to a chord until each of its segments is
    /// within the contour error of the part (a witness bound, as the
    /// simplification uses) and clear of it at the protected radius.
    /// `None` when a segment cannot be proven inside the cell.
    fn refine_chord(
        &self,
        line: &mut Vec<Point>,
        lo: Point,
        hi: Point,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<Option<f64>, String> {
        let mut excess = 0f64;
        let mut i = 0;
        let mut depth = vec![0u32; line.len() - 1];
        while i + 1 < line.len() {
            cancelled(cancel)?;
            let (a, b) = (line[i], line[i + 1]);
            let mid = [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2.];
            let near = chord_bound(
                self.surface,
                self.p3(a),
                self.p3(b),
                self.radius,
                self.bound(),
                work,
                cancel,
            )?;
            let clear =
                self.surface
                    .segment_clear(self.p3(a), self.p3(b), self.protected, work, cancel)?;
            if clear && near.is_some_and(|u| u <= self.bound()) {
                excess = excess.max((near.unwrap() - self.radius).max(0.));
                i += 1;
                continue;
            }
            if depth[i] >= MAX_SEGMENT_DEPTH {
                return Ok(None);
            }
            // The contour point on the chord's perpendicular through its
            // midpoint, within the cell.
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let len = metallic::hypot(dx, dy);
            if len <= 4. * self.tolerance {
                return Ok(None);
            }
            let normal = [-dy / len, dx / len]; // towards the inside
            let (dm, _) = self.distance(mid, work, cancel)?;
            let sign = if self.inside(dm) { -1. } else { 1. };
            let mut reach = f64::INFINITY;
            for k in 0..2 {
                let dir = sign * normal[k];
                if dir > 1e-12 {
                    reach = reach.min((hi[k] - mid[k]) / dir);
                } else if dir < -1e-12 {
                    reach = reach.min((lo[k] - mid[k]) / dir);
                }
            }
            if !reach.is_finite() || reach <= 0. {
                return Ok(None);
            }
            let far = [
                mid[0] + sign * normal[0] * reach,
                mid[1] + sign * normal[1] * reach,
            ];
            let (df, _) = self.distance(far, work, cancel)?;
            if self.inside(df) == self.inside(dm) {
                return Ok(None);
            }
            let p = if self.inside(dm) {
                self.crossing(mid, far, work, cancel)?
            } else {
                self.crossing(far, mid, work, cancel)?
            };
            line.insert(i + 1, p);
            let d = depth[i] + 1;
            depth[i] = d;
            depth.insert(i + 1, d);
        }
        Ok(Some(excess))
    }
}

#[derive(Clone, Copy)]
struct DistanceWitnessRef(crate::surface::DistanceWitness);

fn ends(key: EdgeKey) -> ([u32; 2], [u32; 2]) {
    let (horizontal, fixed, a, s) = key;
    if horizontal {
        ([a, fixed], [a + s, fixed])
    } else {
        ([fixed, a], [fixed, a + s])
    }
}

/// The cells of size `s` an edge lies on or in: two where it is on their
/// common side.
fn beside(key: EdgeKey, s: u32) -> [Option<(u32, u32)>; 2] {
    let (horizontal, fixed, from, _) = key;
    let along = from - from % s;
    let across = fixed - fixed % s;
    let cell = |across| {
        if horizontal {
            (along, across)
        } else {
            (across, along)
        }
    };
    let other = (fixed == across).then(|| across.checked_sub(s)).flatten();
    [Some(cell(across)), other.map(cell)]
}

fn cross2(o: Point, a: Point, b: Point) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Ear clipping of a simple counter-clockwise polygon; `None` if it is not.
fn ear_clip(poly: &[Point]) -> Option<Vec<[Point; 3]>> {
    let mut idx: Vec<usize> = (0..poly.len()).collect();
    let mut out = vec![];
    if poly.len() < 3 {
        return Some(out);
    }
    // Sum signed triangle areas about a polygon vertex. Products of world
    // coordinates lose the area of small cells far from the origin.
    let area: f64 = poly[1..]
        .windows(2)
        .map(|edge| cross2(poly[0], edge[0], edge[1]))
        .sum();
    if area <= 0. {
        return None;
    }
    let mut guard = 0;
    while idx.len() > 3 {
        guard += 1;
        if guard > 4 * poly.len() * poly.len() + 16 {
            return None;
        }
        let n = idx.len();
        let mut clipped = false;
        for i in 0..n {
            let (pa, pb, pc) = (
                poly[idx[(i + n - 1) % n]],
                poly[idx[i]],
                poly[idx[(i + 1) % n]],
            );
            if cross2(pa, pb, pc) < 0. {
                continue; // reflex
            }
            let blocked = idx.iter().any(|&j| {
                let q = poly[j];
                if q == pa || q == pb || q == pc {
                    return false;
                }
                cross2(pa, pb, q) >= 0. && cross2(pb, pc, q) >= 0. && cross2(pc, pa, q) >= 0.
            });
            if blocked {
                continue;
            }
            out.push([pa, pb, pc]);
            idx.remove(i);
            clipped = true;
            break;
        }
        if !clipped {
            return None;
        }
    }
    out.push([poly[idx[0]], poly[idx[1]], poly[idx[2]]]);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;
    #[test]
    fn an_unproven_attempt_returns_its_work() {
        // Two pins inside one cell whose corners are all outside: no
        // crossings, and the cell is not clear, so the level must be tried
        // on smaller cells. The corner queries and the failed proof are
        // work done, and are returned with the refusal (#46).
        let cancel = AtomicBool::new(false);
        let pin = |x: f64, y: f64| [[x, y, 8.], [x + 0.001, y, 8.], [x, y + 0.001, 8.]];
        let mesh = SurfaceMesh {
            version: 1,
            units: "mm".into(),
            surface_error_mm: 0.,
            source: serde_json::Value::Null,
            triangles: vec![pin(12.05, 8.2), pin(12.40, 8.2)].into(),
        };
        let surface = mesh.prepare(0., 1e-5, &cancel).unwrap();
        let fiber = Fiber {
            surface: &surface,
            origin: [9.7, 5.9],
            cell: 0.01,
            z: 10.004,
            radius: 2.005,
            protected: 2.00016,
            error: 0.01,
            tolerance: 1e-5,
        };
        // One 0.64 mm cell from (11.98, 7.9) holds both pins, clear of its
        // corners by more than the level.
        let (result, work) = fiber.solve(&[(228, 200)], 64, 1, &cancel).unwrap();
        assert!(matches!(result, Err(Refine::Cell)));
        assert!(work.distance_tests >= 4, "{work:?}");
    }
}
