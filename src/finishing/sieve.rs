//! What a pass keeps under rest, slope and machining limits, sample by sample
//! (#39). Every sample is judged on its own, so the samples are shared out
//! among the cores and the passes are then divided by what was found, in order
//! (`filter_runs_by`).
use super::ahead::spread;
use super::cutting::{FlatContact, LIFT_RUN, Scratch};
use super::*;

/// Why a sample is left out (`skipped`): the stock there is within the rest
/// threshold, the contact is outside the slope limits, or the cutter is outside
/// the machining limits.
pub(super) const REST: usize = 0;
pub(super) const SLOPE: usize = 1;
pub(super) const LIMITS: usize = 2;

/// Samples judged by one worker at a time. A multiple of `LIFT_RUN`, after
/// which the facet to look near is forgotten.
const PART: usize = 8 * LIFT_RUN;
/// Samples taken up at once: past this many a batch is judged before the next
/// passes are sampled, so that only the reasons (a byte each) are kept for all.
/// Not a number that depends on the cores: what is looked at does not either.
const BATCH: usize = 256 * PART;

/// The limits of a pattern's passes. Shared between threads.
pub(super) struct Sieve<'a> {
    pub(super) surface: &'a PreparedSurface,
    pub(super) flat: Option<&'a FlatContact>,
    /// The rest map and its threshold.
    pub(super) rest: Option<(&'a RestMap, f64)>,
    /// Contact angles kept, radians.
    pub(super) slopes: Option<(f64, f64)>,
    pub(super) limits: Option<&'a crate::limits::PreparedLimits>,
    pub(super) contain_by: ContainBy,
    pub(super) radius: f64,
    /// The cutter's corner radius (a ball's radius).
    pub(super) corner: f64,
    pub(super) inflated: f64,
    pub(super) spacing: f64,
}
/// A point of a pass, and how far to either side of it is its own to judge.
type Sample = ([f64; 2], [[f64; 2]; 2]);
/// The samples of `pass` added to `samples`. (Every vertex is one: the way to
/// the next is straight.)
fn sample_ways(pass: &[[f64; 2]], spacing: f64, samples: &mut Vec<Sample>) -> Result<(), String> {
    let first = samples.len();
    each_sample(pass, spacing, |p, _| {
        let mut way = p;
        if let Some(before) = samples[first..].last_mut() {
            let half = [(before.0[0] + p[0]) / 2., (before.0[1] + p[1]) / 2.];
            (before.1[1], way) = (half, half);
        }
        samples.push((p, [way, p]));
        Ok(())
    })
}
/// Reasons found for the samples of some passes, in order, and the refusal the
/// sample after the last of them met.
struct Judged {
    reasons: Vec<Option<u8>>,
    refusal: Option<String>,
}
/// The limits' margin at a sample: avoid areas for the whole cutter; the
/// containment for the cutter, the tool centre or the contact point
/// (`contain_by`).
pub(super) fn margin(
    l: &crate::limits::PreparedLimits,
    by: ContainBy,
    p: [f64; 2],
    contact: [f64; 2],
    tip: f64,
) -> Result<f64, String> {
    match by {
        ContainBy::Cutter => l.margin(p, tip, true),
        ContainBy::Center => Ok(l.avoid_margin(p, tip)?.min(l.contain_point_margin(p)?)),
        ContainBy::Contact => Ok(l
            .avoid_margin(p, tip)?
            .min(l.contain_point_margin(contact)?)),
    }
}
impl Sieve<'_> {
    /// Why the sample at `p` is left out, or None. `slope`: false for the
    /// passes along the slope limit itself. `near`: the facet the ball last
    /// rested on (`PreparedSurface::contact_near`).
    ///
    /// `ways`: the pass goes straight from `p` to each of these, no farther
    /// than half a spacing. Where the limits are nearer than that, the way
    /// itself decides; without them the sample is left out.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn reason(
        &self,
        p: [f64; 2],
        ways: &[[f64; 2]],
        slope: bool,
        near: &mut Option<usize>,
        scratch: &Scratch,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<Option<usize>, String> {
        let engaged = |tip: f64| {
            self.rest.is_none_or(|(map, threshold)| {
                map.engaged(p, tip, self.radius, self.corner, threshold)
            })
        };
        if let Some(f) = self.flat {
            let tip = f.tip(p, scratch);
            if !engaged(tip) {
                return Ok(Some(REST));
            }
            let outside = self.outside_at(p, p, tip, &[], *near, work, cancel)?;
            return Ok(outside.then_some(LIMITS));
        }
        let here = self
            .surface
            .contact_near(p, self.inflated, *near, work, cancel)?;
        *near = here.facet().or(*near);
        if !engaged(here.center_z - self.radius) {
            return Ok(Some(REST));
        }
        if let (Some((lo, hi)), true) = (self.slopes, slope) {
            let guard_angle = 1e-9;
            let angle = here.contact_angle(self.inflated);
            if angle < lo - guard_angle || angle > hi + guard_angle {
                return Ok(Some(SLOPE));
            }
        }
        let (touch, tip) = (here.contact_xy(p), here.center_z - self.radius);
        let outside = self.outside_at(p, touch, tip, ways, *near, work, cancel)?;
        Ok(outside.then_some(LIMITS))
    }
    /// Whether the limits leave out the sample at `p`, whatever else does: for
    /// a link, which may cross what needs no cut but not the limits.
    pub(super) fn outside(
        &self,
        p: [f64; 2],
        ways: &[[f64; 2]],
        near: Option<usize>,
        scratch: &Scratch,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<bool, String> {
        if self.limits.is_none() {
            return Ok(false);
        }
        if let Some(f) = self.flat {
            return self.outside_at(p, p, f.tip(p, scratch), &[], near, work, cancel);
        }
        let here = self
            .surface
            .contact_near(p, self.inflated, near, work, cancel)?;
        let (touch, tip) = (here.contact_xy(p), here.center_z - self.radius);
        self.outside_at(p, touch, tip, ways, near, work, cancel)
    }
    /// `outside`, for a tool that touches at `touch` with its tip at `tip`.
    ///
    /// The cutter disk here, and to the next sample (half a spacing either
    /// way), is inside the limits; its tip may dip up to a spacing lower
    /// between samples.
    #[allow(clippy::too_many_arguments)]
    fn outside_at(
        &self,
        p: [f64; 2],
        touch: [f64; 2],
        tip: f64,
        ways: &[[f64; 2]],
        near: Option<usize>,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<bool, String> {
        let Some(l) = self.limits else {
            return Ok(false);
        };
        let room = margin(l, self.contain_by, p, touch, tip - self.spacing)?;
        if room >= self.spacing / 2. {
            return Ok(false);
        }
        // (The contact point does not move with the cutter.)
        if ways.is_empty() || room <= 0. || self.contain_by == ContainBy::Contact {
            return Ok(true);
        }
        for &q in ways {
            if !self.way_inside(l, (p, tip), q, near, work, cancel)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
    /// Whether the cutter stays inside the limits all the way from `a` to
    /// `b`: a point with room for half a piece's length holds the piece, and
    /// a piece without it is halved, down to a 64th of a spacing.
    ///
    /// A ring that follows the edge of the allowed area at less than half a
    /// spacing came apart into pieces that way inside it, each entered on its
    /// own.
    fn way_inside(
        &self,
        l: &crate::limits::PreparedLimits,
        a: ([f64; 2], f64),
        b: [f64; 2],
        near: Option<usize>,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<bool, String> {
        // Each place with its tip: a piece is as low as the lowest of three.
        let mut tip = |p| -> Result<f64, String> {
            let here = self
                .surface
                .contact_near(p, self.inflated, near, work, cancel)?;
            Ok(here.center_z - self.radius)
        };
        let mut pieces = vec![(a, (b, tip(b)?))];
        while let Some((a, b)) = pieces.pop() {
            let half = (b.0[0] - a.0[0]).hypot(b.0[1] - a.0[1]) / 2.;
            let mid = [(a.0[0] + b.0[0]) / 2., (a.0[1] + b.0[1]) / 2.];
            let mid = (mid, tip(mid)?);
            let low = a.1.min(b.1).min(mid.1) - self.spacing;
            let room = margin(l, self.contain_by, mid.0, mid.0, low)?;
            if room >= half {
                continue;
            }
            if room <= 0. || half < self.spacing / 128. {
                return Ok(false);
            }
            pieces.extend([(a, mid), (mid, b)]);
        }
        Ok(true)
    }
    /// The runs of `passes` within the limits, and what was left out for each
    /// reason.
    pub(super) fn sift(
        &self,
        passes: Vec<Pass>,
        slope: bool,
        workers: usize,
        work: &mut SurfaceWork,
        cancel: &impl CancelSignal,
    ) -> Result<FilteredRuns<3>, String> {
        #[cfg(feature = "profile-planning")]
        let _profile = crate::planning_profile::span("finishing.sift");
        sampling_memory(&passes, self.spacing)?;
        let mut judged = Judged {
            reasons: vec![],
            refusal: None,
        };
        let mut samples: Vec<Sample> = vec![];
        for (i, pass) in passes.iter().enumerate() {
            sample_ways(pass, self.spacing, &mut samples)?;
            if samples.len() < BATCH && i + 1 < passes.len() {
                continue;
            }
            let parts = spread(samples.len().div_ceil(PART), workers, cancel, |k, stop| {
                let end = ((k + 1) * PART).min(samples.len());
                self.judge(&samples[k * PART..end], slope, stop)
            })?;
            samples.clear();
            for (part, more) in parts {
                *work += more;
                judged.reasons.extend(part.reasons);
                if part.refusal.is_some() {
                    judged.refusal = part.refusal;
                    break;
                }
            }
            if judged.refusal.is_some() {
                break;
            }
        }
        // The samples come in the same order here, so the refusal comes at the
        // sample that met it.
        let mut reasons = judged.reasons.into_iter();
        filter_runs_by::<3>(passes, self.spacing, |_| match reasons.next() {
            Some(reason) => Ok(reason.map(usize::from)),
            None => Err(judged
                .refusal
                .take()
                .unwrap_or_else(|| "a pass has more samples than were judged".into())),
        })
    }
    fn judge(
        &self,
        samples: &[Sample],
        slope: bool,
        stop: &dyn CancelSignal,
    ) -> Result<(Judged, SurfaceWork), String> {
        let stop = || stop.is_cancelled();
        let scratch = self.flat.map_or_else(Scratch::default, |f| f.scratch());
        let mut work = SurfaceWork::default();
        let mut judged = Judged {
            reasons: Vec::with_capacity(samples.len()),
            refusal: None,
        };
        for run in samples.chunks(LIFT_RUN) {
            let mut near = None;
            for (p, ways) in run {
                match self.reason(*p, ways, slope, &mut near, &scratch, &mut work, &stop) {
                    Ok(reason) => judged.reasons.push(reason.map(|why| why as u8)),
                    Err(e) if stop() => return Err(e),
                    Err(e) => {
                        judged.refusal = Some(e);
                        return Ok((judged, work));
                    }
                }
            }
        }
        Ok((judged, work))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        limits::{AvoidArea, Limits, PreparedLimits},
        planar::{Boundary, Component, PlanarRegion},
    };

    fn square(low: f64, high: f64) -> PlanarRegion {
        let vertices = vec![
            [low, low, 0.],
            [high, low, 0.],
            [high, high, 0.],
            [low, high, 0.],
        ];
        PlanarRegion {
            version: 1,
            units: "mm".into(),
            name: "square".into(),
            boundary_error_mm: 0.,
            source: serde_json::Value::Null,
            components: vec![Component {
                outer: Boundary { vertices },
                holes: vec![],
            }],
        }
    }

    /// The runs and what is left out, against the rule put sample by sample
    /// with every contact looked for from nothing: a sample is kept where the
    /// contact angle is within 5 to 40 degrees, and the contact (or the centre,
    /// or the cutter) is inside a 30 mm square, and the cutter outside a 6 mm
    /// one standing to Z12, by half a spacing, or (but for the contact) for
    /// half a spacing either way along the row.
    #[test]
    fn shared_out_samples_are_left_out_for_the_reasons_the_rule_gives() {
        let never = || false;
        let height = |x: f64, y: f64| {
            let (sx, _) = metallic::sincos(x / 5.);
            let (_, cy) = metallic::sincos(y / 7.);
            6. + 3. * sx * cy
        };
        let mut triangles = vec![];
        for j in 0..40 {
            for i in 0..40 {
                let [a, b, c, d] = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                    .map(|(i, j)| [i as f64, j as f64, height(i as f64, j as f64)]);
                triangles.extend([[a, b, c], [a, c, d]]);
            }
        }
        let surface = SurfaceMesh {
            version: 1,
            units: "mm".into(),
            triangles: triangles.into(),
            surface_error_mm: 0.,
            source: serde_json::Value::Null,
        }
        .prepare(0., 1e-5, &never)
        .unwrap();
        let limits = Limits {
            contain: Some(square(5., 35.)),
            avoid: vec![AvoidArea {
                region: square(17., 23.),
                top_z_mm: 12.,
            }],
        };
        let (radius, inflated, spacing) = (3., 3.005, 0.4);
        let limits = PreparedLimits::new(&limits, radius, 1e-5).unwrap();
        let slopes = (5f64.to_radians(), 40f64.to_radians());
        // 25 rows of 40 mm: 2,525 samples, ten parts.
        let passes: Vec<Pass> = (0..25)
            .map(|j| {
                let y = 1. + 1.55 * j as f64;
                vec![[0., y], [40., y]]
            })
            .collect();
        for contain_by in [ContainBy::Cutter, ContainBy::Center, ContainBy::Contact] {
            for slope in [true, false] {
                let sieve = Sieve {
                    surface: &surface,
                    flat: None,
                    rest: None,
                    slopes: Some(slopes),
                    limits: Some(&limits),
                    contain_by,
                    radius,
                    corner: radius,
                    inflated,
                    spacing,
                };
                let (runs, left) = filter_runs_by::<3>(passes.clone(), spacing, |p| {
                    let here = surface.contact(p, inflated, &mut SurfaceWork::default(), &never)?;
                    let angle = here.contact_angle(inflated);
                    if slope && !(slopes.0 - 1e-9..=slopes.1 + 1e-9).contains(&angle) {
                        return Ok(Some(SLOPE));
                    }
                    let room = |x: f64| -> Result<f64, String> {
                        let p = [x, p[1]];
                        let here =
                            surface.contact(p, inflated, &mut SurfaceWork::default(), &never)?;
                        let tip = here.center_z - radius - spacing;
                        let inside = match contain_by {
                            ContainBy::Cutter => limits.margin(p, tip, true)?,
                            ContainBy::Center => limits.contain_point_margin(p)?,
                            ContainBy::Contact => {
                                limits.contain_point_margin(here.contact_xy(p))?
                            }
                        };
                        Ok(limits.avoid_margin(p, tip)?.min(inside))
                    };
                    if room(p[0])? >= spacing / 2. {
                        return Ok(None);
                    }
                    if contain_by == ContainBy::Contact {
                        return Ok(Some(LIMITS));
                    }
                    for k in -32..=32 {
                        let x = p[0] + k as f64 / 64. * spacing;
                        if room(x.clamp(0., 40.))? <= 0. {
                            return Ok(Some(LIMITS));
                        }
                    }
                    Ok(None)
                })
                .unwrap();
                assert!(runs.len() > 10 && left[LIMITS].stretches > 10, "{left:?}");
                assert_eq!(left[SLOPE].stretches > 10, slope, "{left:?}");
                let mut works = vec![];
                for workers in [1, 2, 5] {
                    let mut work = SurfaceWork::default();
                    let found = sieve
                        .sift(passes.clone(), slope, workers, &mut work, &never)
                        .unwrap();
                    assert_eq!(found, (runs.clone(), left), "{contain_by:?} on {workers}");
                    works.push(serde_json::to_string(&work).unwrap());
                }
                assert_eq!(works[0], works[1]);
                assert_eq!(works[0], works[2]);
                let error = sieve
                    .sift(
                        passes.clone(),
                        slope,
                        3,
                        &mut SurfaceWork::default(),
                        &|| true,
                    )
                    .unwrap_err();
                assert!(error.contains("parallel planning cancelled"), "{error}");
            }
        }
    }

    /// A pass 0.05 mm inside the edge of the allowed area is inside it all the
    /// way, and stays in one piece at samples 0.4 mm apart; 0.05 mm outside
    /// nothing of it is kept, and one that crosses the edge ends there.
    #[test]
    fn a_pass_along_the_edge_of_the_limits_stays_whole() {
        let never = || false;
        let plane = SurfaceMesh {
            version: 1,
            units: "mm".into(),
            triangles: vec![
                [[0., 0., 0.], [40., 0., 0.], [40., 40., 0.]],
                [[0., 0., 0.], [40., 40., 0.], [0., 40., 0.]],
            ]
            .into(),
            surface_error_mm: 0.,
            source: serde_json::Value::Null,
        }
        .prepare(0., 1e-5, &never)
        .unwrap();
        let limits = Limits {
            contain: Some(square(5., 35.)),
            avoid: vec![],
        };
        let limits = PreparedLimits::new(&limits, 3., 1e-5).unwrap();
        let sieve = Sieve {
            surface: &plane,
            flat: None,
            rest: None,
            slopes: None,
            limits: Some(&limits),
            contain_by: ContainBy::Center,
            radius: 3.,
            corner: 3.,
            inflated: 3.005,
            spacing: 0.4,
        };
        let sift = |pass: Pass| {
            let mut work = SurfaceWork::default();
            sieve.sift(vec![pass], true, 1, &mut work, &never).unwrap()
        };
        let ring = |low: f64, high: f64| {
            vec![
                [low, low],
                [high, low],
                [high, high],
                [low, high],
                [low, low],
            ]
        };
        let (runs, left) = sift(ring(5.05, 34.95));
        assert_eq!((runs.len(), left[LIMITS].stretches), (1, 0));
        assert_eq!(runs[0].first(), runs[0].last());
        assert!(sift(ring(4.95, 35.05)).0.is_empty());
        let (runs, _) = sift(vec![[20., 20.], [40., 20.]]);
        let end = runs[0].last().unwrap()[0];
        // (Not at 34.8: half the way to the next sample ends on the edge.)
        assert!(runs.len() == 1 && (end - 34.4).abs() < 1e-9, "{end}");
    }
}
