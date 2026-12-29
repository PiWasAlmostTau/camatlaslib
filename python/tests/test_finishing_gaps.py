"""Finishing passes that left gaps, or refused a whole operation, where only one of them was at fault.

Every shape is made up here, of a few plane faces. What is checked is the path itself: where it runs against where the
shape says it must.
"""

import math
import unittest
import warnings

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from camlib.simulation import CamWarning, Simulation, SimulationError, Update


def faces(*quads):
    """A surface of plane four-sided faces."""
    return camlib.SurfaceMesh(
        tuple(
            tuple(tuple(map(float, p)) for p in t)
            for a, b, c, d in quads
            for t in ((a, b, c), (a, c, d))
            if len(set(t)) == 3
        ),
        0.0,
    )


def window(*boxes):
    """A containment of one or more boxes (x0, y0, x1, y1)."""
    corners = [((x0, y0), (x1, y0), (x1, y1), (x0, y1)) for x0, y0, x1, y1 in boxes]
    return camlib.Limits(contain=PlanarRegion("window", tuple(Component(Boundary.polygon(c)) for c in corners), 1e-4))


def ball(radius):
    cutter = camlib.BallEndMill("b", diameter=2 * radius, flute_length=30, overall_length=80, flutes=2)
    return camlib.ToolAssembly("b", cutter, 40, 60, (camlib.HolderSection(40, 60, 8, 8),))


COMMON = dict(
    feed_mm_min=1000,
    plunge_mm_min=300,
    spindle_rpm=8000,
    tool_number=1,
    length_register=1,
    coolant="flood",
    retract_z_mm=20,
    feed_z_mm=12,
)


def run(operation, low, high, within=None):
    """The moves, the operation's report and the warnings of one operation in a block of stock."""
    moves, report = [], None
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        with Simulation(
            stock=camlib.DexelStockSpec(low, high, 0.5),
            tools=(operation.tool,),
            operations=(dict(operation.to_dict(), limits=within.to_dict()) if within else operation,),
            revision="1",
            initial_position_mm=(0, 0, 40),
        ) as sim:
            for update in sim.run_operations():
                if isinstance(update, Update):
                    moves.append(update.motion)
                elif getattr(update, "stage", None) == "end":
                    report = update.report
    return moves, report, [str(w.message) for w in told if issubclass(w.category, CamWarning)]


def cutting(moves):
    return [(m["curve"]["start"], m["curve"]["end"]) for m in moves if m["kind"] == "cut"]


def length(cuts):
    return sum(math.dist(a, b) for a, b in cuts)


class SlopeAwareRowsTest(unittest.TestCase):
    def rows(self, wall_deg, slope_to_deg):
        """A level floor 40 to 50 mm long and 30 wide, its skewed right end closed by a wall."""
        w = 3 / math.tan(math.radians(wall_deg))
        tray = faces(
            ((0, 0, 0), (40, 0, 0), (50, 30, 0), (0, 30, 0)),
            ((40, 0, 0), (40 + w, 0, 3), (50 + w, 30, 3), (50, 30, 0)),
        )
        rows = camlib.Parallel(
            "rows",
            ball(4),
            tray,
            -1,
            0.56,
            40,
            slope_to_deg=slope_to_deg,
            slope_aware_stepover=True,
            entry=camlib.RampEntry(3),
            **COMMON,
        )
        return length(cutting(run(rows, (0, 0, -5), (56, 30, 3))[0]))

    def test_a_wall_outside_the_slope_limits_does_not_draw_the_rows_together(self):
        # The rows stop at 45 degrees, so how steep the wall beside them is changes nothing: it made them nine times
        # as long beside 88 degrees as beside 60.
        gentle, steep = self.rows(60, 45), self.rows(88, 45)
        self.assertAlmostEqual(steep / gentle, 1, delta=0.05)

    def test_a_wall_inside_the_slope_limits_still_does(self):
        self.assertGreater(self.rows(80, 85), 1.5 * self.rows(60, 45))


class WaterlineInANarrowSlotTest(unittest.TestCase):
    def test_a_slot_the_ball_nearly_fills_is_cut_in_whole_loops(self):
        # A slot 18 mm wide and 58 long for a 16 mm ball: the centre has 2 mm of room across. The containment (of
        # the centre) runs 0.8 mm outside the loop, less than half of the quarter radius the loop was sampled at:
        # every level came out as bits a few millimetres long, with the walls between them left.
        x, y = 9, 29
        slot = faces(
            ((-x, -y, -12), (x, -y, -12), (x, y, -12), (-x, y, -12)),
            ((-x, -y, -12), (-x, y, -12), (-x, y, 0), (-x, -y, 0)),
            ((x, -y, -12), (x, y, -12), (x, y, 0), (x, -y, 0)),
            ((-x, -y, -12), (x, -y, -12), (x, -y, 0), (-x, -y, 0)),
            ((-x, y, -12), (x, y, -12), (x, y, 0), (-x, y, 0)),
            ((-30, -40, 0), (-x, -40, 0), (-x, 40, 0), (-30, 40, 0)),
            ((x, -40, 0), (30, -40, 0), (30, 40, 0), (x, 40, 0)),
            ((-x, -40, 0), (x, -40, 0), (x, -y, 0), (-x, -y, 0)),
            ((-x, y, 0), (x, y, 0), (x, 40, 0), (-x, 40, 0)),
        )
        levels = camlib.Waterline(
            "levels",
            ball(8),
            surface=slot,
            floor_z_mm=-12,
            top_z_mm=-6,
            bottom_z_mm=-10,
            stepdown_mm=1,
            clearance_z_mm=30,
            contain_by="center",
            **COMMON,
        )
        cuts = cutting(run(levels, (-30, -40, -14), (30, 40, 0), window((-1.8, -21.8, 1.8, 21.8)))[0])
        # Round the slot: 2 mm by 42 mm, less the ball's margins.
        depths = sorted({round(a[2], 3) for a, b in cuts if a[2] == b[2]})
        self.assertEqual(len(depths), 5)
        for z in depths:
            round_it = [(a, b) for a, b in cuts if a[2] == b[2] and round(a[2], 3) == z]
            self.assertGreater(length(round_it), 87, z)
            self.assertEqual(round_it[0][0], round_it[-1][1], z)

    def test_a_contour_that_grazes_the_containments_edge_does_not_refuse_the_rest(self):
        # Two round posts in solid stock, the second's contour just inside the window's edge: the sliver of it is too
        # short to ramp onto, and a ramp along the rest of it would leave the window.
        def post(x):
            n = 48
            ring = [(x + 8 * math.cos(math.tau * k / n), 8 * math.sin(math.tau * k / n)) for k in range(n)]
            sides = []
            for (ax, ay), (bx, by) in zip(ring, ring[1:] + ring[:1]):
                sides.append(((ax, ay, -10), (bx, by, -10), (bx, by, 0), (ax, ay, 0)))
                sides.append(((x, 0, 0), (ax, ay, 0), (bx, by, 0), (x, 0, 0)))
            return sides

        posts = faces(((-20, -20, -10), (60, -20, -10), (60, 20, -10), (-20, 20, -10)), *post(0), *post(40))
        levels = camlib.Waterline(
            "levels",
            ball(4),
            surface=posts,
            floor_z_mm=-10,
            top_z_mm=-1,
            bottom_z_mm=-5,
            stepdown_mm=1,
            clearance_z_mm=30,
            contain_by="center",
            entry=camlib.RampEntry(3, min_length_mm=2),
            **COMMON,
        )
        for more in (0.06, 0.6):
            moves, report, _ = run(levels, (-20, -20, -12), (60, 20, 0), window((-16, -16, 28 + more, 16)))
            self.assertGreater(length(cutting(moves)), 5 * 70)
            self.assertGreater(report["short_runs"]["stretches"], 0)


class PencilToTheEdgeTest(unittest.TestCase):
    def test_a_pencil_pass_runs_to_the_containments_edge(self):
        # The corner of a floor and a wall, cut between y = 10 and 40: the pass stopped 0.6 mm short of both ends.
        corner = faces(
            ((0, 0, 0), (30, 0, 0), (30, 50, 0), (0, 50, 0)),
            ((0, 0, 0), (0, 50, 0), (-3, 50, 9), (-3, 0, 9)),
        )
        pencil = camlib.Pencil(
            "corner",
            ball(5),
            corner,
            -1,
            40,
            contain_by="center",
            entry=camlib.RampEntry(5, min_length_mm=2),
            **COMMON,
        )
        cuts = cutting(run(pencil, (-3, 0, -2), (30, 50, 9), window((-2, 10, 28, 40)))[0])
        along = [p[1] for cut in cuts for p in cut]
        self.assertLess(min(along), 10.15)
        self.assertGreater(max(along), 39.85)


class PencilInAChannelTest(unittest.TestCase):
    def test_two_creases_closer_than_the_samples_are_both_cut(self):
        # A channel at 45 degrees in plan between two walls of 45 degrees, its floor just wide enough for the ball to
        # move 0.8 mm across it: samples 1.25 mm apart meet points there with a crease on either side.
        r, s = 5, math.sqrt(0.5)
        toe = r * math.tan(math.radians(22.5))
        section = [(-toe - 6, 6), (-toe, 0), (0.8 + toe, 0), (6.8 + toe, 6)]

        def at(across, along, z):
            return (s * (across - along), s * (across + along), z)

        channel = faces(
            *((at(a, 0, y), at(b, 0, z), at(b, 30, z), at(a, 30, y)) for (a, y), (b, z) in zip(section, section[1:]))
        )
        pencil = camlib.Pencil(
            "creases",
            ball(r),
            channel,
            -1,
            40,
            sample_mm=1.25,
            path_error_mm=0.005,
            entry=camlib.RampEntry(10),
            **COMMON,
        )
        cuts = cutting(run(pencil, (-28, -7, -2), (8, 29, 7))[0])
        for side in (0, 0.8):
            along = [s * (p[1] - p[0]) for cut in cuts for p in cut if abs(s * (p[0] + p[1]) - side) < 0.05]
            self.assertLess(min(along, default=99), 3)
            self.assertGreater(max(along, default=-99), 27)


class PassesNoEntryReachesTest(unittest.TestCase):
    PLATE = faces(((0, 0, 0), (50, 0, 0), (50, 30, 0), (0, 30, 0)))

    def rows(self, *boxes, **more):
        """Rows on a plate 4 mm under the stock's top, in windows; no ramp turns back on less than 2 mm."""
        rows = camlib.Parallel(
            "rows",
            ball(3),
            self.PLATE,
            -1,
            1,
            40,
            contain_by="center",
            entry=camlib.RampEntry(5, min_length_mm=2),
            link_within_mm=0,
            **COMMON,
            **more,
        )
        return run(rows, (0, 0, -3), (50, 30, 4), window(*boxes))

    WIDE, SPOT = (5, 5, 30, 12), (40, 20, 41.5, 22.5)

    def test_a_spot_too_small_to_ramp_into_is_left_out_and_named(self):
        with self.assertRaisesRegex(SimulationError, "has live stock"):
            self.rows(self.WIDE, self.SPOT)
        moves, report, told = self.rows(self.WIDE, self.SPOT, leave_unentered=True)
        alone, _, quiet = self.rows(self.WIDE)
        self.assertEqual(
            [m["curve"] for m in moves if m["kind"] == "cut"], [m["curve"] for m in alone if m["kind"] == "cut"]
        )
        left = report["unentered_passes"]
        self.assertGreaterEqual(len(left), 2)
        for one in left:
            self.assertTrue(40 <= one["from_mm"][0] <= 41.5 and 20 <= one["from_mm"][1] <= 22.5, one)
            self.assertAlmostEqual(one["length_mm"], math.dist(one["from_mm"], one["to_mm"]), delta=1e-6)
        self.assertEqual(report["rows_completed"] + len(left), report["rows"])
        self.assertEqual(quiet, [])
        self.assertEqual(len(told), 1)
        self.assertIn(f"left out {len(left)} pass(es)", told[0])
        # Up and away at the end, as without them.
        self.assertEqual(moves[-1]["curve"]["end"][2], 40)

    def test_an_operation_with_nothing_left_to_cut_is_refused(self):
        with self.assertRaisesRegex(SimulationError, "no other pass of the operation can be entered either"):
            self.rows(self.SPOT, leave_unentered=True)

    def test_a_row_that_climbs_a_step_is_cut_from_its_other_end(self):
        # Rows over a step 4 mm high, the stock level with its top. With no entry declared, every second row, cut to
        # and fro, starts in the stock at the bottom, and was refused. A ramp needs no other end: it begins over the
        # stock and follows the row up the step and back.
        step = faces(
            ((0, 0, 0), (20, 0, 0), (20, 20, 0), (0, 20, 0)),
            ((20, 0, 0), (20, 0, 4), (20, 20, 4), (20, 20, 0)),
            ((20, 0, 4), (40, 0, 4), (40, 20, 4), (20, 20, 4)),
        )
        for entry, retaken in ((None, True), (camlib.RampEntry(5, min_length_mm=2), False)):
            with self.subTest(entry=entry):
                rows = camlib.Parallel(
                    "rows", ball(3), step, -1, 1, 40, contain_by="center", entry=entry, link_within_mm=0, **COMMON
                )
                moves, report, _ = run(rows, (0, 0, -2), (40, 20, 4), window((14, 5, 22, 15)))
                self.assertEqual(report.get("retaken_passes", 0) > 0, retaken)
                for move in moves:
                    a, b = move["curve"]["start"], move["curve"]["end"]
                    for k in range(41):
                        x, _, z = (p + k / 40 * (q - p) for p, q in zip(a, b))
                        # The ball's centre keeps its radius from the step's edge and wall, and from the floor.
                        away = math.hypot(max(20 - x, 0), max(z + 3 - 4, 0))
                        self.assertGreater(min(away, z + 3) if x < 20 else z - 1, 3 - 2e-3, (move["kind"], x, z))


class RampOntoABentPassTest(unittest.TestCase):
    def test_the_way_to_the_ramp_follows_the_pass_round_a_clamp(self):
        # A pass round three sides of a clamp. The ramp down it is 23 mm long and comes back towards the entry, so it
        # starts on the far side: the tool went straight there, through the clamp, at the stock's top.
        plate = faces(((-30, -30, 0), (30, -30, 0), (30, 30, 0), (-30, 30, 0)))
        bend = camlib.TracePath((-9, 6), tuple(camlib.TraceLine(p) for p in ((-9, -9), (9, -9), (9, 20))))
        clamp = PlanarRegion("clamp", (Component(Boundary.polygon(((-4, -4), (4, -4), (4, 12), (-4, 12)))),), 1e-4)
        groove = camlib.Project("bend", ball(3), plate, -2, 30, paths=(bend,), entry=camlib.RampEntry(5), **COMMON)
        moves = run(groove, (-30, -30, -2), (30, 30, 2), camlib.Limits(avoid=(camlib.AvoidArea(clamp, 10),)))[0]
        self.assertTrue(cutting(moves))
        for move in moves:
            a, b = move["curve"]["start"], move["curve"]["end"]
            for k in range(41):
                x, y, z = (p + k / 40 * (q - p) for p, q in zip(a, b))
                if z < 10 - 1e-6:
                    away = math.hypot(max(-4 - x, x - 4, 0), max(-4 - y, y - 12, 0))
                    self.assertGreater(away, 3 - 1e-3, (move["kind"], x, y, z))


class WaterlineRoundABossTest(unittest.TestCase):
    def test_a_level_is_entered_from_what_the_level_above_has_cut(self):
        # Round a boss in a solid block every level was entered on its own, down from the block's top.
        def ring(x, y, z):
            return ((-x, -y, z), (x, -y, z), (x, y, z), (-x, y, z))

        top, foot, rim = ring(6, 5, -5), ring(6, 5, -13), ring(14, 13, -13)
        boss = faces(
            *((foot[k - 1], foot[k], top[k], top[k - 1]) for k in range(4)),
            *((rim[k - 1], rim[k], foot[k], foot[k - 1]) for k in range(4)),
            top,
        )
        levels = camlib.Waterline(
            "levels",
            ball(2),
            boss,
            floor_z_mm=-13,
            top_z_mm=-6,
            bottom_z_mm=-10,
            stepdown_mm=1,
            clearance_z_mm=30,
            entry=camlib.RampEntry(3),
            **COMMON,
        )
        moves, report, _ = run(levels, (-14, -13, -15), (14, 13, 0))
        # Its straight walls have one contour at every level: one stack, entered once and linked from then on.
        self.assertEqual(sum(m["kind"] == "retract" for m in moves), 1)
        self.assertEqual(report["ramp_links"], 4)
        ways = [(m["curve"]["start"], m["curve"]["end"]) for m in moves if m["kind"] == "plunge"]
        ways = [(a, b) for a, b in ways if a[:2] != b[:2]]
        # From the block's top once, 6 mm at 3 degrees, and then about a level's step each time.
        self.assertGreater(length(ways), 110)
        self.assertLess(length(ways), 400)


class WaterlineInARoundedSlotTest(unittest.TestCase):
    def test_a_contact_that_jumps_past_steep_surface_does_not_end_the_levels(self):
        # A slot whose foot is rounded at little more than the ball's radius. Level by level the contact goes from the wall right
        # over to the floor's side of the rounding, under the slope limit: with the levels ended there, what lies
        # between the two contacts was never met.
        reach, radius, half, long, depth = 3, 3.6, 5, 20, 12
        arc = [math.radians(5 * k) for k in range(19)]
        across = [(half, 0)] + [
            (half - radius + radius * math.cos(a), -depth + radius - radius * math.sin(a)) for a in arc
        ]
        side = [
            ((x0, -long, z0), (x0, long, z0), (x1, long, z1), (x1, -long, z1))
            for (x0, z0), (x1, z1) in zip(across, across[1:])
        ]
        flat = half - radius
        slot = faces(
            *side,
            *(tuple((-x, y, z) for x, y, z in reversed(f)) for f in side),
            ((-flat, -long, -depth), (flat, -long, -depth), (flat, long, -depth), (-flat, long, -depth)),
        )
        levels = camlib.Waterline(
            "levels",
            ball(reach),
            slot,
            floor_z_mm=-depth,
            top_z_mm=-depth + 4.94,
            bottom_z_mm=-depth + 0.14,
            stepdown_mm=0.6,
            slope_from_deg=45,
            clearance_z_mm=30,
            contain_by="center",
            **COMMON,
        )
        cuts = cutting(run(levels, (-10, -long, -14), (10, long, 0), window((-4, -15, 4, 15)))[0])
        # The most left standing on the rounding between 45 and 85 degrees, halfway along the slot.
        centers = {(round(a[0], 4), round(a[2] + reach, 4)) for a, b in cuts if min(a[1], b[1]) < 0 < max(a[1], b[1])}
        left = 0
        for deg in range(46, 86):
            x, z = (
                half - radius + radius * math.sin(math.radians(deg)),
                -depth + radius - radius * math.cos(math.radians(deg)),
            )
            left = max(left, min(math.hypot(x - a, z - c) for a, c in centers) - reach)
        self.assertLess(left, 0.15)


if __name__ == "__main__":
    unittest.main()
