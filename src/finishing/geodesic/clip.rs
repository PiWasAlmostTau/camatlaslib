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
/// A slope this near the limit (radians) is on it.
const SLOPE_GUARD: f64 = 1e-9;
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
    let mut core = within(triangles, weld, r, stepover, &roomy, cancel)?;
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
    // Long narrow faces halved this often leave tips of no width: left out,
    // which parts these small areas at most, not the one above.
    core.extend(rest.into_iter().filter(|t| {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let longest = (0..3).map(|i| norm(sub(t[(i + 1) % 3], t[i])));
        n[2] > 0. && norm(n) > weld * longest.fold(0., f64::max)
    }));
    Ok(core)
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

/// The surface's faces cut to where its slope (radians from the horizontal) is
/// within `lo..hi`, along the line where the smooth surface they stand for has
/// that slope.
///
/// Whole faces, taken by their own slopes, end in teeth as long as the faces
/// are, and every ring inward repeats them. The slope at a face's corners is
/// that of `Drive::corner_normals`, the same for the faces that meet there
/// without a crease, and even between them.
pub(super) fn sloped(drive: &Drive, lo: f64, hi: f64) -> Vec<[Vec3; 3]> {
    let mut out = vec![];
    for (face, normals) in drive.t.iter().zip(&drive.corner_normals) {
        let slopes = normals.map(|n| metallic::acos(n[2].clamp(-1., 1.)));
        let mut kept: Vec<(u32, Vec3, f64)> = (0..3)
            .map(|k| (face[k], drive.v[face[k] as usize], slopes[k]))
            .collect();
        for (limit, side) in [(hi, 1.), (lo, -1.)] {
            // How far within the limit a corner is.
            let room = |slope: f64| side * (limit - slope) + SLOPE_GUARD;
            let mut next = Vec::with_capacity(kept.len() + 1);
            for (i, &a) in kept.iter().enumerate() {
                let b = kept[(i + 1) % kept.len()];
                if room(a.2) >= 0. {
                    next.push(a);
                }
                if room(a.2) * room(b.2) < 0. {
                    // Worked out from the same end for both faces beside the
                    // edge, and at that end when it is almost there.
                    let (p, q) = if a.0 <= b.0 { (a, b) } else { (b, a) };
                    let t = room(p.2) / (room(p.2) - room(q.2));
                    let end = if t < ON_LINE {
                        Some(p)
                    } else if t > 1. - ON_LINE {
                        Some(q)
                    } else {
                        None
                    };
                    match end {
                        Some(end) if room(end.2) >= 0. => {}
                        Some(end) => next.push((end.0, end.1, limit)),
                        None => next.push((NONE, lerp(p.1, q.1, t), limit)),
                    }
                }
            }
            kept = next;
            if kept.len() < 3 {
                break;
            }
        }
        for k in 1..kept.len().saturating_sub(1) {
            let t = [kept[0].1, kept[k].1, kept[k + 1].1];
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let longest = (0..3)
                .map(|i| norm(sub(t[(i + 1) % 3], t[i])))
                .fold(0., f64::max);
            if n[2] > 0. && norm(n) > 2. * drive.weld * longest {
                out.push(t);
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
}
