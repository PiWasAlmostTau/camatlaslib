//! The drive surface cut to where the machining limits let the ball go, so
//! that the passes of a boundary seed are offsets of what is to be cut.
//!
//! The faces are often the whole part's, the containment round one pocket or
//! slope of it. Offsets of the whole part's edge, divided by the containment
//! afterwards, are arcs that end at it: a way out and a new ramp for each.
//! Offsets of the contained area itself are rings one inside the other, which
//! are joined on the surface.
//!
//! The limits hold in the ball's centre (or the cutter, or the contact), and
//! the margin there is known at any point. It is taken at the vertices, for
//! the ball resting on the faces round each, and the faces are cut where it
//! passes zero. Edges longer than `size` near that line are halved first; an
//! edge is halved, or crossed, by what is known at its own two ends, so the
//! faces beside it agree and the surface stays closed there. Where faces meet
//! at an angle the largest margin of them counts: the cut leaves too much
//! rather than too little, and the passes are held inside the limits
//! afterwards as before.
use super::*;

/// The limits' margin where the ball's centre is at the first point, its
/// contact at the second.
pub(crate) type Margin<'a> = dyn Fn(Vec3, Vec3) -> Result<f64, String> + 'a;

/// A margin this small a share of `size` is on the line: no slivers.
const ON_LINE: f64 = 0.02;
/// Halvings of one edge at most: 2^24 times `size` is no part.
const ROUNDS: usize = 24;
/// A slope this near a limit (radians, 0.2 degrees) is on it.
const SLOPE_ON_LINE: f64 = 0.2 * std::f64::consts::PI / 180.;
/// A face this near a limit (radians, 0.01 degrees) is drawn at it.
const SLOPE_AT_LIMIT: f64 = 0.01 * std::f64::consts::PI / 180.;
/// Faces that meet at more than this (radians, 30 degrees) are not facets of
/// one smooth surface.
const CREASE: f64 = std::f64::consts::PI / 6.;
const MOST_FACES: usize = 4_000_000;

struct Cut<'a> {
    v: Vec<Vec3>,
    /// The margin at each vertex.
    m: Vec<f64>,
    r: f64,
    size: f64,
    margin: &'a Margin<'a>,
}
impl Cut<'_> {
    fn add(&mut self, p: Vec3, normals: &[Vec3]) -> Result<u32, String> {
        let mut most = f64::NEG_INFINITY;
        for &n in normals {
            most = most.max((self.margin)(axpy(p, self.r, n), p)?);
        }
        self.v.push(p);
        self.m.push(if most.abs() < ON_LINE * self.size {
            0.
        } else {
            most
        });
        Ok(self.v.len() as u32 - 1)
    }
    /// Whether the edge is longer than `size` and the line may be nearer to
    /// it than its length. No point of a face is farther from the ends of its
    /// longest edge than that, so no line within a face is missed.
    fn halved(&self, a: u32, b: u32) -> bool {
        let (ma, mb) = (self.m[a as usize], self.m[b as usize]);
        let length = norm(sub(self.v[a as usize], self.v[b as usize]));
        length > self.size && (ma * mb < 0. || ma.abs().min(mb.abs()) < length)
    }
}
fn ordered(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// What the passes of a boundary seed are offsets of: where the limits leave
/// the ball half a stepover of room, whose edge is then the first pass and
/// cuts to the limits; and where they leave less (a window or a leg of one
/// narrower than a stepover) all of it, beyond three quarters of a stepover of
/// the former: nearer than that are the slivers in corners and along a wavy
/// edge, which the first pass cuts almost as well as its own ridges.
/// `least` is the margin at which a pass is still kept.
pub(super) fn allowed(
    triangles: &[[Vec3; 3]],
    weld: f64,
    r: f64,
    stepover: f64,
    margin: &Margin,
    least: f64,
    cancel: &impl CancelSignal,
) -> Result<Vec<[Vec3; 3]>, String> {
    let half = stepover / 2.;
    let roomy = |centre: Vec3, contact: Vec3| Ok(margin(centre, contact)? - half);
    let core = within(triangles, weld, r, stepover, &roomy, cancel)?;
    // The points of its faces by cells, to say how far one is from it.
    let cell = |p: Vec3| p.map(|x| (x / half).floor() as i64);
    let mut near: HashMap<[i64; 3], Vec<Vec3>> = HashMap::new();
    for t in core
        .iter()
        .filter(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))[2] > 0.)
    {
        for &p in t {
            let points = near.entry(cell(p)).or_default();
            if !points.contains(&p) {
                points.push(p);
            }
        }
    }
    let from_core = |p: Vec3| {
        let c = cell(p);
        let mut closest = 2. * half;
        for dx in -2..=2 {
            for dy in -2..=2 {
                for dz in -2..=2 {
                    for &q in near
                        .get(&[c[0] + dx, c[1] + dy, c[2] + dz])
                        .into_iter()
                        .flatten()
                    {
                        closest = closest.min(norm(sub(p, q)));
                    }
                }
            }
        }
        closest
    };
    let narrow = |centre: Vec3, contact: Vec3| {
        let m = margin(centre, contact)?;
        Ok((m - least)
            .min(half - m)
            .min(from_core(contact) - 1.5 * half))
    };
    let rest = within(triangles, weld, r, stepover / 4., &narrow, cancel)?;
    // One face of no width would have the drive surface refused.
    let mut core = mended(&core, weld);
    let rest = mended(&rest, weld);
    // Long narrow faces halved this often leave tips of no width: left out,
    // which parts these small areas at most, not the one above.
    core.extend(rest.into_iter().filter(|t| {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let longest = (0..3).map(|i| norm(sub(t[(i + 1) % 3], t[i])));
        n[2] > 0. && norm(n) > weld * longest.fold(0., f64::max)
    }));
    Ok(core)
}

/// The upward-facing triangles without the ones of no width (`weld` or less,
/// as `Drive::build` counts them) that cutting leaves where a line passes
/// just beside a vertex, or cuts a face that was already narrow. The ends of
/// a short edge become one point; a point on the side opposite it is given to
/// the face beyond, which is parted there. So the surface stays closed. What
/// is still too thin after a few rounds stays, for the caller to meet.
fn mended(triangles: &[[Vec3; 3]], weld: f64) -> Vec<[Vec3; 3]> {
    let up = |t: &[Vec3; 3]| cross(sub(t[1], t[0]), sub(t[2], t[0]))[2] > 0.;
    let mut out: Vec<[Vec3; 3]> = triangles.iter().filter(|t| !up(t)).copied().collect();
    let mut welder = Welder::new(weld);
    let mut faces: Vec<[u32; 3]> = triangles
        .iter()
        .filter(|t| up(t))
        .map(|t| t.map(|p| welder.id(p)))
        .collect();
    let v = welder.points;
    let side = |a: u32, b: u32| norm(sub(v[a as usize], v[b as usize]));
    for _ in 0..8 {
        faces.retain(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]);
        // The point a vertex is taken to, and the point on a face's side
        // (named the way that face runs along it).
        let mut taken: HashMap<u32, u32> = HashMap::new();
        let mut on_side: HashMap<(u32, u32), u32> = HashMap::new();
        let mut touched = std::collections::HashSet::new();
        let mut kept = Vec::with_capacity(faces.len());
        for &t in &faces {
            let [a, b, c] = t.map(|i| v[i as usize]);
            let sides = [0, 1, 2].map(|k| side(t[k], t[(k + 1) % 3]));
            let by = |i: &usize, j: &usize| sides[*i].total_cmp(&sides[*j]);
            let (short, long) = (
                (0..3).min_by(by).unwrap_or(0),
                (0..3).max_by(by).unwrap_or(0),
            );
            let thin = norm(cross(sub(b, a), sub(c, a))) <= weld * sides[long];
            // One change at a point in a round: the next sees what it did.
            if !thin || t.iter().any(|i| touched.contains(i)) {
                kept.push(t);
                continue;
            }
            touched.extend(t);
            if sides[short] <= 8. * weld {
                let (i, j) = ordered(t[short], t[(short + 1) % 3]);
                taken.insert(j, i);
                kept.push(t);
            } else {
                on_side.insert((t[(long + 1) % 3], t[long]), t[(long + 2) % 3]);
            }
        }
        if touched.is_empty() {
            break;
        }
        faces.clear();
        while let Some(t) = kept.pop() {
            let parted = (0..3).find_map(|k| {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                on_side.get(&(a, b)).map(|&p| (a, b, t[(k + 2) % 3], p))
            });
            match parted {
                // Each part may have another such side.
                Some((a, b, c, p)) => kept.extend([[a, p, c], [p, b, c]]),
                None => faces.push(t.map(|i| *taken.get(&i).unwrap_or(&i))),
            }
        }
        // As the faces came, last first.
        faces.reverse();
    }
    out.extend(faces.iter().map(|t| t.map(|i| v[i as usize])));
    out
}

/// The upward-facing triangles of `triangles` where `margin` of the ball's
/// centre is not negative; the others as they are.
pub(super) fn within(
    triangles: &[[Vec3; 3]],
    weld: f64,
    r: f64,
    size: f64,
    margin: &Margin,
    cancel: &impl CancelSignal,
) -> Result<Vec<[Vec3; 3]>, String> {
    let mut out = vec![];
    let mut welder = Welder::new(weld);
    let mut faces: Vec<([u32; 3], Vec3)> = vec![];
    for t in triangles {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let l = norm(n);
        let ids = t.map(|p| welder.id(p));
        let apart = ids[0] != ids[1] && ids[1] != ids[2] && ids[0] != ids[2];
        if apart && l > 0. && n[2] > 0. {
            faces.push((ids, scale(n, 1. / l)));
        } else {
            out.push(*t);
        }
    }
    let mut round: Vec<Vec<Vec3>> = vec![vec![]; welder.points.len()];
    for (t, n) in &faces {
        for &i in t {
            round[i as usize].push(*n);
        }
    }
    let mut cut = Cut {
        v: vec![],
        m: vec![],
        r,
        size,
        margin,
    };
    for (i, (p, normals)) in welder.points.iter().zip(&round).enumerate() {
        if i % 4096 == 0 && cancel.is_cancelled() {
            return Err("geodesic planning cancelled".into());
        }
        cut.add(*p, normals)?;
    }
    for _ in 0..ROUNDS {
        // The edges to halve, in the order they are met, and the normals of
        // the faces beside them.
        let mut found: HashMap<(u32, u32), usize> = HashMap::new();
        let mut edges: Vec<((u32, u32), Vec<Vec3>)> = vec![];
        for (t, n) in &faces {
            for e in 0..3 {
                let (a, b) = ordered(t[e], t[(e + 1) % 3]);
                if cut.halved(a, b) {
                    let k = *found.entry((a, b)).or_insert_with(|| {
                        edges.push(((a, b), vec![]));
                        edges.len() - 1
                    });
                    edges[k].1.push(*n);
                }
            }
        }
        if edges.is_empty() {
            break;
        }
        if cancel.is_cancelled() {
            return Err("geodesic planning cancelled".into());
        }
        let mut middle = Vec::with_capacity(edges.len());
        for ((a, b), normals) in &edges {
            let p = lerp(cut.v[*a as usize], cut.v[*b as usize], 0.5);
            middle.push(cut.add(p, normals)?);
        }
        let mut next = Vec::with_capacity(faces.len() + 2 * edges.len());
        for (t, n) in faces {
            let m = [0, 1, 2].map(|e| {
                found
                    .get(&ordered(t[e], t[(e + 1) % 3]))
                    .map(|&k| middle[k])
            });
            let mut push = |a, b, c| next.push(([a, b, c], n));
            match m.iter().flatten().count() {
                0 => push(t[0], t[1], t[2]),
                3 => {
                    let [a, b, c] = m.map(Option::unwrap);
                    push(t[0], a, c);
                    push(a, t[1], b);
                    push(c, b, t[2]);
                    push(a, b, c);
                }
                1 => {
                    let e = (0..3).find(|&e| m[e].is_some()).unwrap();
                    let (p, a, b, c) = (m[e].unwrap(), t[e], t[(e + 1) % 3], t[(e + 2) % 3]);
                    push(a, p, c);
                    push(p, b, c);
                }
                _ => {
                    // The corner between the two halved edges, then the rest
                    // along its shorter diagonal.
                    let e = (0..3).find(|&e| m[e].is_none()).unwrap();
                    let (a, b, c) = (t[e], t[(e + 1) % 3], t[(e + 2) % 3]);
                    let (p, q) = (m[(e + 1) % 3].unwrap(), m[(e + 2) % 3].unwrap());
                    push(q, p, c);
                    let across = |i: u32, j: u32| norm(sub(cut.v[i as usize], cut.v[j as usize]));
                    if across(a, p) <= across(b, q) {
                        push(a, b, p);
                        push(a, p, q);
                    } else {
                        push(a, b, q);
                        push(b, p, q);
                    }
                }
            }
        }
        faces = next;
        if faces.len() > MOST_FACES {
            return Err("geodesic finishing: too many faces along the machining limits".into());
        }
    }
    // Where the line crosses an edge, worked out once from its first end.
    let mut crossings: HashMap<(u32, u32), Vec3> = HashMap::new();
    for (t, _) in &faces {
        let m = t.map(|i| cut.m[i as usize]);
        if m.iter().all(|&m| m >= 0.) {
            out.push(t.map(|i| cut.v[i as usize]));
            continue;
        }
        if m.iter().all(|&m| m <= 0.) {
            continue;
        }
        let mut kept: Vec<Vec3> = Vec::with_capacity(4);
        for e in 0..3 {
            let (i, j) = (t[e], t[(e + 1) % 3]);
            if m[e] >= 0. {
                kept.push(cut.v[i as usize]);
            }
            if m[e] * m[(e + 1) % 3] < 0. {
                kept.push(*crossings.entry(ordered(i, j)).or_insert_with(|| {
                    let (a, b) = ordered(i, j);
                    // An avoid area's margin is endless above its top.
                    let near = |i: u32| cut.m[i as usize].clamp(-4. * size, 4. * size);
                    let (ma, mb) = (near(a), near(b));
                    lerp(cut.v[a as usize], cut.v[b as usize], ma / (ma - mb))
                }));
            }
        }
        for k in 1..kept.len() - 1 {
            out.push([kept[0], kept[k], kept[k + 1]]);
        }
    }
    Ok(out)
}

/// The slope (radians from the horizontal) of the smooth surface the faces
/// stand for, at each face's corners: from the faces round the vertex that
/// are reached without crossing a crease, so the same for two faces beside a
/// smooth edge. The larger faces have far the most say (by area squared): a
/// plane keeps its own slope where narrow facets of a fillet begin.
///
/// Also the least and the greatest slope of those faces themselves.
fn corner_slopes(drive: &Drive) -> Vec<[(f64, f64, f64); 3]> {
    let topo = &drive.topo;
    let slope = |n: Vec3| metallic::acos(n[2].clamp(-1., 1.));
    let crease: Vec<bool> = topo
        .faces
        .iter()
        .map(|&[f, g]| {
            g == NONE || dot(drive.n[f as usize], drive.n[g as usize]) < metallic::cos(CREASE)
        })
        .collect();
    (0..drive.t.len() as u32)
        .map(|f| {
            drive.t[f as usize].map(|v| {
                let mut seen = vec![f];
                let mut next = 0;
                while next < seen.len() {
                    for &e in &topo.tri_edges[seen[next] as usize] {
                        if crease[e as usize] || !topo.edges[e as usize].contains(&v) {
                            continue;
                        }
                        let g = topo.other(e, seen[next]);
                        if !seen.contains(&g) {
                            seen.push(g);
                        }
                    }
                    next += 1;
                }
                // In one order for every face that sees them.
                seen.sort_unstable();
                let (mut sum, mut least, mut most) = ([0.; 3], f64::INFINITY, 0f64);
                for &g in &seen {
                    let [a, b, c] = drive.t[g as usize].map(|k| drive.v[k as usize]);
                    let area = norm(cross(sub(b, a), sub(c, a)));
                    let n = drive.n[g as usize];
                    sum = axpy(sum, area * area, n);
                    least = least.min(slope(n));
                    most = most.max(slope(n));
                }
                (slope(scale(sum, 1. / norm(sum).max(1e-300))), least, most)
            })
        })
        .collect()
}

/// A corner of a face being cut.
#[derive(Clone, Copy)]
struct Corner {
    at: Vec3,
    /// How far within the upper and the lower limit the slope there is.
    room: [f64; 2],
    place: Place,
}
/// Where on the surface a corner of a cut face is.
#[derive(Clone, Copy)]
enum Place {
    Vertex(u32),
    /// On an edge, this share of its length from its first vertex.
    Edge((u32, u32), f64),
    Inside,
}
impl Place {
    /// The edge both are on, with where: neighbours round a cut face.
    fn shared(self, other: Place) -> Option<((u32, u32), f64, f64)> {
        let end = |v: u32, e: (u32, u32)| if v == e.0 { 0. } else { 1. };
        match (self, other) {
            (Place::Vertex(a), Place::Vertex(b)) => {
                let e = ordered(a, b);
                Some((e, end(a, e), end(b, e)))
            }
            (Place::Vertex(a), Place::Edge(e, t)) if a == e.0 || a == e.1 => {
                Some((e, end(a, e), t))
            }
            (Place::Edge(e, t), Place::Vertex(b)) if b == e.0 || b == e.1 => {
                Some((e, t, end(b, e)))
            }
            (Place::Edge(e, t), Place::Edge(f, u)) if e == f => Some((e, t, u)),
            _ => None,
        }
    }
}

/// The surface's faces cut to where its slope (radians from the horizontal) is
/// within `lo..hi`, along the line where the smooth surface they stand for has
/// that slope.
///
/// Whole faces, taken by their own slopes, end in teeth as long as the faces
/// are, and every ring inward repeats them. The slope is even between a face's
/// corners (`corner_slopes`). It is put on the limit at a corner where it is
/// nearly that, or where one of the faces there is: no slivers, and a plane at
/// the limit is within it.
///
/// Faces beside a smooth edge are cut at one point of it, and so are those
/// beside a crease that end the same way along it, at the farther of their
/// two points: the edge of the area does not run along the crease. Where one
/// face goes on past where the other is cut it gets that point too, and the
/// surface stays closed as far as both go.
pub(super) fn sloped(drive: &Drive, lo: f64, hi: f64) -> Vec<[Vec3; 3]> {
    let rooms: Vec<[[f64; 2]; 3]> = corner_slopes(drive)
        .iter()
        .map(|corners| {
            corners.map(|(slope, least, most)| {
                let on = |limit: f64, room: f64| {
                    let at = |s: f64, near: f64| (s - limit).abs() < near;
                    if at(slope, SLOPE_ON_LINE)
                        || room < 0. && (at(least, SLOPE_AT_LIMIT) || at(most, SLOPE_AT_LIMIT))
                    {
                        0.
                    } else {
                        room
                    }
                };
                [on(hi, hi - slope), on(lo, slope - lo)]
            })
        })
        .collect();
    // Where a limit cuts an edge from one vertex to the other, as shares from
    // its first: the first end kept, or the second.
    let mut ends: HashMap<((u32, u32), usize, bool), f64> = HashMap::new();
    for (face, room) in drive.t.iter().zip(&rooms) {
        for k in 0..3 {
            let (a, b) = (k, (k + 1) % 3);
            let (a, b) = if face[a] < face[b] { (a, b) } else { (b, a) };
            for limit in 0..2 {
                let (ra, rb) = (room[a][limit], room[b][limit]);
                if ra * rb < 0. {
                    let x = ra / (ra - rb);
                    let first = ra > 0.;
                    ends.entry(((face[a], face[b]), limit, first))
                        .and_modify(|y| *y = if first { y.max(x) } else { y.min(x) })
                        .or_insert(x);
                }
            }
        }
    }
    // Where each edge is cut.
    let mut cuts: HashMap<(u32, u32), Vec<f64>> = HashMap::new();
    let mut areas: Vec<Vec<Corner>> = vec![];
    let along = |e: (u32, u32), t: f64| lerp(drive.v[e.0 as usize], drive.v[e.1 as usize], t);
    for (face, room) in drive.t.iter().zip(&rooms) {
        let mut kept: Vec<Corner> = (0..3)
            .map(|k| Corner {
                at: drive.v[face[k] as usize],
                room: room[k],
                place: Place::Vertex(face[k]),
            })
            .collect();
        for limit in 0..2 {
            let mut next = Vec::with_capacity(kept.len() + 1);
            for (i, &a) in kept.iter().enumerate() {
                let b = kept[(i + 1) % kept.len()];
                let (ra, rb) = (a.room[limit], b.room[limit]);
                if ra >= 0. {
                    next.push(a);
                }
                if ra * rb < 0. {
                    let mut t = ra / (ra - rb);
                    let place = match a.place.shared(b.place) {
                        Some((e, u, v)) => {
                            let whole = (u - v).abs() == 1.;
                            let mut x = ends
                                .get(&(e, limit, (ra > 0.) == (u < v)))
                                .copied()
                                .filter(|_| whole)
                                .unwrap_or(u + t * (v - u));
                            // One point with another that is almost there.
                            let found = cuts.entry(e).or_default();
                            match found.iter().find(|&&y| (x - y).abs() < ON_LINE) {
                                Some(&y) => x = y,
                                None => found.push(x),
                            }
                            t = ((x - u) / (v - u)).clamp(0., 1.);
                            Place::Edge(e, x)
                        }
                        None => Place::Inside,
                    };
                    let mut room = std::array::from_fn(|k| a.room[k] + t * (b.room[k] - a.room[k]));
                    room[limit] = 0.;
                    let at = match place {
                        Place::Edge(e, x) => along(e, x),
                        _ => lerp(a.at, b.at, t),
                    };
                    next.push(Corner { at, room, place });
                }
            }
            kept = next;
        }
        if kept.len() >= 3 {
            areas.push(kept);
        }
    }
    let mut out = vec![];
    for area in areas {
        let mut round: Vec<Vec3> = vec![];
        for (i, a) in area.iter().enumerate() {
            round.push(a.at);
            let b = &area[(i + 1) % area.len()];
            if let Some((e, u, v)) = a.place.shared(b.place) {
                let mut between: Vec<f64> = cuts
                    .get(&e)
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&x| x > u.min(v) && x < u.max(v))
                    .collect();
                between.sort_by(|x, y| {
                    if u < v {
                        x.total_cmp(y)
                    } else {
                        y.total_cmp(x)
                    }
                });
                round.extend(between.into_iter().map(|x| along(e, x)));
            }
        }
        round.dedup();
        if round.len() > 1 && round[0] == round[round.len() - 1] {
            round.pop();
        }
        let mut push = |t: [Vec3; 3]| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let longest = (0..3)
                .map(|i| norm(sub(t[(i + 1) % 3], t[i])))
                .fold(0., f64::max);
            // As `Drive` takes them.
            if n[2] > 0. && norm(n) > drive.weld * longest {
                out.push(t);
            }
        };
        if round.len() == area.len() {
            for k in 1..round.len().saturating_sub(1) {
                push([round[0], round[k], round[k + 1]]);
            }
        } else if round.len() >= 3 {
            // Some corners are on straight sides: about the middle.
            let mut middle = [0.; 3];
            for &p in &round {
                middle = axpy(middle, 1. / round.len() as f64, p);
            }
            for k in 0..round.len() {
                push([middle, round[k], round[(k + 1) % round.len()]]);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sheet of two faces with a crease between, cut by a circle that
    /// crosses the crease: the piece left is the area inside it, closed but
    /// for its own edge, and no face of it is thinner than the weld.
    #[test]
    fn a_folded_sheet_is_cut_to_a_circle_without_cracks() {
        let at = |x: f64, y: f64| [x, y, x.max(0.)];
        let mut sheet = vec![];
        for (a, b) in [(-40., 0.), (0., 40.)] {
            let q = [at(a, -30.), at(b, -30.), at(b, 30.), at(a, 30.)];
            sheet.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        }
        let circle = |c: Vec3, _: Vec3| -> Result<f64, String> { Ok(10. - c[0].hypot(c[1])) };
        let cut = within(&sheet, 1e-7, 0., 1., &circle, &|| false).unwrap();
        let mut edges: HashMap<(u32, u32), i32> = HashMap::new();
        let mut welder = Welder::new(1e-7);
        let (mut plan, mut longest_edge) = (0., 0f64);
        for t in &cut {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            assert!(n[2] > 0. && norm(n) > 1e-4, "{t:?}");
            plan += 0.5 * n[2];
            let ids = t.map(|p| welder.id(p));
            for e in 0..3 {
                *edges.entry(ordered(ids[e], ids[(e + 1) % 3])).or_default() += 1;
            }
        }
        for (&(a, b), &faces) in &edges {
            let (p, q) = (welder.points[a as usize], welder.points[b as usize]);
            if faces == 1 {
                for p in [p, q] {
                    assert!((p[0].hypot(p[1]) - 10.).abs() < 0.15, "{p:?}");
                }
                longest_edge = longest_edge.max(norm(sub(p, q)));
            } else {
                assert_eq!(faces, 2);
            }
        }
        assert!((plan - 100. * std::f64::consts::PI).abs() < 6., "{plan}");
        assert!(longest_edge < 1.6, "{longest_edge}");
    }

    /// A 4 x 2 sheet, a little domed, of 1 mm squares: `extra` parts the
    /// faces beside one side by hand.
    fn sheet(extra: &[[Vec3; 3]], without: &[usize]) -> Vec<[Vec3; 3]> {
        let p = |i: i32, j: i32| {
            let (x, y) = (f64::from(i), f64::from(j));
            [x, y, 0.1 * (x * (4. - x) + y * (2. - y))]
        };
        let mut out = vec![];
        for i in 0..4 {
            for j in 0..2 {
                out.push([p(i, j), p(i + 1, j), p(i + 1, j + 1)]);
                out.push([p(i, j), p(i + 1, j + 1), p(i, j + 1)]);
            }
        }
        let mut k = 0;
        out.retain(|_| {
            k += 1;
            !without.contains(&(k - 1))
        });
        out.extend(extra);
        out
    }
    fn built(triangles: Vec<[Vec3; 3]>) -> Result<Drive, String> {
        let mesh = SurfaceMesh {
            version: 1,
            units: "mm".into(),
            surface_error_mm: 0.02,
            source: serde_json::Value::Null,
            triangles: triangles.into(),
        };
        Drive::build(&mesh, &crate::stock::NEVER)
    }
    /// Sides with a face on one side only: 12 round the sheet.
    fn open_sides(drive: &Drive) -> usize {
        drive.topo.faces.iter().filter(|f| f[1] == NONE).count()
    }

    /// Two faces of no width among thousands had the whole surface refused,
    /// and the passes fell back to ones that end at the limits, each with a
    /// way out and a new way in.
    #[test]
    fn faces_of_no_width_are_mended_and_the_surface_stays_closed() {
        let weld = 2e-5;
        assert_eq!(open_sides(&built(sheet(&[], &[])).unwrap()), 12);
        // Face 6 is (1,1)-(2,1)-(2,2), face 5 (1,0)-(2,1)-(1,1).
        let whole = sheet(&[], &[]);
        let ([a, b, c], [d, ..]) = (whole[6], whole[5]);
        assert_eq!((whole[5][1], whole[5][2]), (b, a));
        // A point just inside face 6 beside its side a-b: between them a face
        // of no width.
        let near = |t: f64, off: f64| axpy(lerp(a, b, t), off, sub(c, lerp(a, b, t)));
        let q = near(0.4, 1e-5);
        let flat = sheet(&[[a, b, q], [b, c, q], [c, a, q]], &[6]);
        // The same point near an end of the side: a needle.
        let n = near(3e-5, 1e-5);
        let needle = sheet(&[[a, b, n], [b, c, n], [c, a, n]], &[6]);
        // Both faces beside the side parted so.
        let u = axpy(lerp(a, b, 0.7), 1e-5, sub(d, lerp(a, b, 0.7)));
        let both = sheet(
            &[
                [a, b, q],
                [b, c, q],
                [c, a, q],
                [b, a, u],
                [a, d, u],
                [d, b, u],
            ],
            &[5, 6],
        );
        for (name, cut) in [("flat", flat), ("needle", needle), ("both", both)] {
            assert!(built(cut.clone()).is_err(), "{name}: nothing to mend");
            let drive = built(mended(&cut, weld)).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(open_sides(&drive), 12, "{name}");
        }
    }
}
