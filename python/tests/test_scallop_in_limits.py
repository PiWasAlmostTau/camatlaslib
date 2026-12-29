"""Scallop rings inside a containment, and as the shallow part of steep and shallow. Made-up shapes only."""

import math
import unittest

import numpy as np

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from test_finishing_gaps import COMMON, ball, cutting, faces, run, window

RAMPED = dict(COMMON, entry=camlib.RampEntry(5, min_length_mm=2))


def height_field(low, high, step, z):
    """A surface over the square low..high in x and y, sampled `step` apart."""
    at = [low + step * k for k in range(round((high - low) / step) + 1)]

    def point(x, y):
        return (x, y, z(x, y))

    return faces(
        *((point(x, y), point(u, y), point(u, v), point(x, v)) for x, u in zip(at, at[1:]) for y, v in zip(at, at[1:]))
    )


def left_over(cuts, radius, points):
    """How far the ball stays from each point (its tip's path given), a point and its normal in each row."""
    a, b = (np.array(p) + [0, 0, radius] for p in zip(*cuts))
    d = b - a
    long = np.maximum((d * d).sum(1), 1e-18)
    out = []
    for p in points:
        t = np.clip(((p - a) * d).sum(1) / long, 0, 1)
        out.append(np.linalg.norm(p - a - t[:, None] * d, axis=1).min() - radius)
    return np.array(out)


def lifts(moves):
    kinds = [m["kind"] for m in moves]
    return sum(b == "rapid" != a for a, b in zip(kinds, kinds[1:]))


class ScallopInLimitsTest(unittest.TestCase):
    def test_rings_follow_the_containment_and_are_joined(self):
        # A window in the middle of a wavy sheet. Offsets of the sheet's edge cross it as arcs, each lifted and
        # entered on its own (22 lifts); offsets of the window are rings.
        def wave(x, y):
            return 1.5 * math.sin(x / 9) * math.cos(y / 11)

        sheet = height_field(-40, 40, 2, wave)
        rings = camlib.Scallop("rings", ball(4), sheet, -4, 1, 30, contain_by="center", **RAMPED)
        moves, report, _ = run(rings, (-40, -40, -4), (40, 40, 2), window((-24, -6, 20, 9)))
        cuts = cutting(moves)
        self.assertLessEqual(lifts(moves), 2)
        for a, b in cuts:
            for x, y, _ in (a, b):
                self.assertTrue(-24 <= x <= 20 and -6 <= y <= 9, (x, y))
        # Everywhere the ball's centre may go is cut, to the edge of the window: the ridge of a 1 mm stepover is
        # 0.03 mm, with the planning margins.
        points = [(x, y, wave(x, y)) for x in np.arange(-22.5, 19, 0.7) for y in np.arange(-4.5, 8, 0.7)]
        self.assertLess(left_over(cuts, 4, np.array(points)).max(), 0.06)

    def test_scallop_holds_its_cutting_sense_in_a_window(self):
        # Rings inward from the window's edge, the surface still to cut inside them: climb runs clockwise.
        sheet = height_field(-20, 20, 2, lambda x, y: 0)
        turning = []
        for sense in ("climb", "conventional"):
            rings = camlib.Scallop(
                "rings", ball(3), sheet, -2, 1, 30, contain_by="center", cutting_sense=sense, **RAMPED
            )
            cuts = cutting(run(rings, (-20, -20, -2), (20, 20, 1), window((-9, -7, 9, 7)))[0])
            turning.append(sum(a[0] * b[1] - b[0] * a[1] for a, b in cuts))
        self.assertLess(turning[0], -300)
        self.assertGreater(turning[1], 300)

    def test_a_window_narrower_than_a_stepover_beside_a_wide_one_is_cut(self):
        # The ball's centre may move 1.2 mm across the second window: less than the 1.5 mm stepover, and no ring half
        # a stepover inside it fits.
        sheet = height_field(-30, 30, 5, lambda x, y: 0)
        rings = camlib.Scallop("rings", ball(3), sheet, -2, 1.5, 30, contain_by="center", **RAMPED)
        cuts = cutting(run(rings, (-30, -30, -2), (30, 30, 1), window((-25, -10, -5, 10), (0, 10, 25, 11.2)))[0])
        points = [(x, 10.6, 0) for x in np.arange(1.5, 24, 0.5)]
        self.assertLess(left_over(cuts, 3, np.array(points)).max(), 0.11)

    def test_an_octagon_about_the_origin_is_planned(self):
        # Smoothing its rings halved a coordinate on the axis until no query took it.
        sheet = height_field(-20, 20, 5, lambda x, y: 0)
        turns = [(8 * math.cos(math.tau * k / 8), 8 * math.sin(math.tau * k / 8)) for k in range(8)]
        octagon = PlanarRegion("octagon", (Component(Boundary.polygon(turns)),), 1e-4)
        rings = camlib.Scallop("rings", ball(3), sheet, -2, 1.5, 30, contain_by="center", **RAMPED)
        moves = run(rings, (-20, -20, -2), (20, 20, 1), camlib.Limits(contain=octagon))[0]
        self.assertGreater(len(cutting(moves)), 20)


class ScallopClimbsOnSlopesTest(unittest.TestCase):
    """A ball bites uphill of its axis on a slope and beside it on a wall, whichever way the rings go on from there."""

    def turning(self, moves, low, high):
        """Twice the area the cuts between two heights sweep about the origin, counter-clockwise."""
        return sum(a[0] * b[1] - b[0] * a[1] for a, b in cutting(moves) if low <= a[2] <= high and low <= b[2] <= high)

    def dish(self, up):
        # A square frustum: a floor 16 wide, slopes of 30 degrees 8 wide round it, up to a pocket's edge or down from a
        # flat top.
        height = up * 8 * math.tan(math.radians(30))
        square = ((-1, -1), (1, -1), (1, 1), (-1, 1))
        inner, outer = ([(r * x, r * y, z) for x, y in square] for r, z in ((8, 0), (16, height)))
        return faces(inner, *((outer[k], outer[(k + 1) % 4], inner[(k + 1) % 4], inner[k]) for k in range(4)))

    def test_rings_down_a_pockets_walls_turn_the_other_way_than_on_its_floor(self):
        for sense, sign in (("climb", 1), ("conventional", -1)):
            rings = camlib.Scallop("rings", ball(3), self.dish(1), -2, 1, 30, cutting_sense=sense, **RAMPED)
            moves = run(rings, (-16, -16, -2), (16, 16, 6))[0]
            # The wall is on the right of a climb cut, so counter-clockwise; on the floor what is left to cut is, inside.
            self.assertGreater(sign * self.turning(moves, 0.6, 4), 1000)
            self.assertLess(sign * self.turning(moves, -0.1, 0.01), -300)
            self.assertLessEqual(lifts(moves), 3)

    def test_the_outermost_ring_holds_the_sense_too(self):
        # Beyond the part's edge there is nothing to read; what is left to cut is inside.
        for sense, sign in (("climb", -1), ("conventional", 1)):
            sheet = height_field(-8, 8, 4, lambda x, y: 0)
            rings = camlib.Scallop("rings", ball(3), sheet, -2, 2, 30, cutting_sense=sense, **RAMPED)
            cuts = cutting(run(rings, (-8, -8, -2), (8, 8, 1))[0])
            edge = [(a, b) for a, b in cuts if min(max(abs(p[0]), abs(p[1])) for p in (a, b)) > 7.9]
            self.assertGreater(sign * sum(a[0] * b[1] - b[0] * a[1] for a, b in edge), 200)

    def test_rings_up_a_hill_all_turn_one_way(self):
        rings = camlib.Scallop("rings", ball(3), self.dish(-1), -7, 1, 30, **RAMPED)
        moves = run(rings, (-16, -16, -7), (16, 16, 1))[0]
        self.assertLess(self.turning(moves, -4, -0.6), -1000)
        self.assertLess(self.turning(moves, -0.1, 0.01), -300)


class ScallopAtASlopeLimitTest(unittest.TestCase):
    def test_rings_inside_a_slope_limit_are_as_smooth_as_the_surface(self):
        # A round bowl on a square mesh, cut to 25 degrees. By whole triangles the edge of that is a staircase, which
        # every ring repeated, with a hook at each corner. Where the slope itself is 25 degrees it is a circle.
        bowl = height_field(-18, 18, 1.5, lambda x, y: (x * x + y * y) / 40)
        high = dict(RAMPED, feed_z_mm=22, retract_z_mm=26)
        rings = camlib.Scallop(
            "rings", ball(4), camlib.SurfaceMesh(bowl.triangles, 0.05), -1, 0.8, 30, slope_to_deg=25, **high
        )
        cuts = cutting(run(rings, (-18, -18, -1), (18, 18, 17))[0])
        round_it = across = 0
        for a, b in cuts:
            middle = math.hypot(a[0] + b[0], a[1] + b[1])
            if middle > 3:
                along = (a[0] * b[1] - b[0] * a[1]) * 2 / middle
                round_it += abs(along)
                across += math.sqrt(max(math.dist(a[:2], b[:2]) ** 2 - along**2, 0))
        self.assertGreater(round_it, 230)
        self.assertLess(across, 0.15 * round_it)
        points = [
            (r * math.cos(t), r * math.sin(t), r * r / 40)
            for r in np.arange(0.5, 9.2, 0.6)
            for t in np.arange(0, 6.2, 0.4)
        ]
        self.assertLess(left_over(cuts, 4, np.array(points)).max(), 0.1)

    def test_a_coarse_mesh_with_sharp_bends_is_planned(self):
        # Facets that meet at more than 30 degrees are cut each at a point of its own: the surface came apart there,
        # and the rings were refused as a defect.
        wave = height_field(-16, 16, 2, lambda x, y: 2.5 * math.cos(x / 3) * math.cos(y / 3.3))
        part = camlib.SurfaceMesh(wave.triangles, 0.05)
        for limit in (22, 26):
            rings = camlib.Scallop("rings", ball(2), part, -4, 0.6, 30, slope_to_deg=limit, **RAMPED)
            self.assertGreater(len(cutting(run(rings, (-16, -16, -4), (16, 16, 4))[0])), 100)

    def test_a_plane_that_slopes_as_much_as_the_limit_is_cut(self):
        # A floor, a plane of 45 degrees, and a wall of 70 on a short fillet, whose facets tip the plane's upper edge
        # past the limit.
        profile = [(-10, 0), (0, 0), (7, 7)]
        for k in range(1, 6):
            a = math.radians(45 + 5 * k)
            profile.append((profile[-1][0] + 0.4 * math.cos(a), profile[-1][1] + 0.4 * math.sin(a)))
        profile.append((profile[-1][0] + 1, profile[-1][1] + math.tan(math.radians(70))))
        part = faces(*(((x, 0, z), (u, 0, w), (u, 20, w), (x, 20, z)) for (x, z), (u, w) in zip(profile, profile[1:])))
        high = dict(RAMPED, feed_z_mm=18, retract_z_mm=22)
        rings = camlib.Scallop(
            "rings", ball(2), camlib.SurfaceMesh(part.triangles, 0.02), -1, 0.8, 30, slope_to_deg=45, **high
        )
        cuts = cutting(run(rings, (-10, 0, -1), (profile[-1][0], 20, 12.9))[0])
        points = [(x, y, x) for x in (2, 3.5, 5, 6.5) for y in range(2, 19, 4)]
        self.assertLess(left_over(cuts, 2, np.array(points)).max(), 0.07)


class ScallopUpASteepWallTest(unittest.TestCase):
    def left_in_a_trough(self, facet_deg, stepover, error):
        """The most a ball of radius 5.5 leaves in a trough of radius 7 between upright walls, meshed in facets."""
        turns = [math.radians(facet_deg * k) for k in range(round(90 / facet_deg) + 1)]
        half = [(7 * math.sin(t), 7 - 7 * math.cos(t)) for t in turns] + [(7, 10), (14, 10)]
        profile = [(-x, z) for x, z in half[:0:-1]] + half
        trough = faces(
            *(((x, 0, z), (u, 0, w), (u, 30, w), (x, 30, z)) for (x, z), (u, w) in zip(profile, profile[1:]))
        )
        part = camlib.SurfaceMesh(trough.triangles, error)
        rings = camlib.Scallop("rings", ball(5.5), part, -1, stepover, 30, contain_by="center", **RAMPED)
        moves = run(rings, (-14, 0, -1), (14, 30, 11), window((-3, 4, 3, 26)))[0]
        slopes = np.radians(range(-80, 81, 4))
        points = [(7 * math.sin(a), y, 7 - 7 * math.cos(a)) for a in slopes for y in range(6, 25, 3)]
        return left_over(cutting(moves), 5.5, np.array(points)).max()

    def test_a_ball_on_the_ends_of_facets_reaches_the_pass_between_them(self):
        # Facets of 5 degrees stand 0.007 mm in front of the round they are for. Near the walls that lifts the ball by
        # more than the mesh's 0.01 mm: rings there were dropped as out of reach, and 0.38 mm was left.
        self.assertLess(self.left_in_a_trough(5, 0.6, 0.01), 0.07)

    def test_a_ball_a_hair_inside_the_wall_does_not_lose_the_pass(self):
        # On a facet's slope the ball stands 0.03 mm inside the wall above it, and rests on the wall's top. Rings that
        # began or ended there were cut off at one side: 0.2 mm was left.
        self.assertLess(self.left_in_a_trough(7.5, 1, 0.019), 0.08)


class SteepAndShallowScallopTest(unittest.TestCase):
    def test_a_dome_is_cut_all_over_with_few_lifts(self):
        # A dome of radius 15 on a round floor: contours from 40 degrees down, rings to 50 and on the floor.
        foot = math.acos(4 / 15)
        profile = [(15 * math.sin(foot * k / 30), 15 * math.cos(foot * k / 30) - 4) for k in range(31)] + [(24, 0)]
        turns = [(math.cos(math.tau * k / 72), math.sin(math.tau * k / 72)) for k in range(73)]

        def at(k, turn):
            return (profile[k][0] * turn[0], profile[k][0] * turn[1], profile[k][1])

        top = (0, 0, profile[0][1])
        triangles = [(top, at(1, a), at(1, b)) for a, b in zip(turns, turns[1:])]
        for k in range(1, len(profile) - 1):
            for a, b in zip(turns, turns[1:]):
                triangles += [(at(k, a), at(k + 1, a), at(k + 1, b)), (at(k, a), at(k + 1, b), at(k, b))]
        part = camlib.SurfaceMesh(tuple(tuple(tuple(map(float, p)) for p in t) for t in triangles), 0.02)
        common = dict(COMMON, retract_z_mm=25, feed_z_mm=18, entry=camlib.RampEntry(25))
        steep, shallow = camlib.steep_and_shallow(
            "finish",
            ball(3),
            part,
            -2,
            32,
            top_z_mm=11,
            bottom_z_mm=0.01,
            stepdown_mm=0.5,
            stepover_mm=0.5,
            overlap_deg=5,
            shallow="scallop",
            **common,
        )
        self.assertIsInstance(shallow, camlib.Scallop)
        self.assertEqual(shallow.slope_to_deg, 50)
        moves = [run(op, (-24, -24, -2), (24, 24, 11))[0] for op in (steep, shallow)]
        points = []
        for slope in range(2, 66, 3):
            a = math.radians(slope)
            for turn in range(0, 360, 23):
                t = math.radians(turn)
                points.append((15 * math.sin(a) * math.cos(t), 15 * math.sin(a) * math.sin(t), 15 * math.cos(a) - 4))
        both = left_over(cutting(moves[0]) + cutting(moves[1]), 3, np.array(points))
        self.assertLess(both.max(), 0.09)
        self.assertLessEqual(lifts(moves[1]), 4)

    def test_rows_and_levels_leave_no_strip_in_a_fillet_of_the_balls_radius(self):
        # A channel with walls leaning out 10 degrees on fillets the ball just fits: one place for the ball, where its
        # contact goes from floor to wall. The rows end up to a stepover beside it and the levels up to a stepdown
        # above (the channel falls 1 in 10, so no level is its floor); the pass along the boundary was left out there and
        # 0.3 mm stayed.
        turns = [math.radians(5 * k) for k in range(17)]
        half = [(10 + 5 * math.sin(t), 5 - 5 * math.cos(t)) for t in turns]
        half.append((half[-1][0] + 8 * math.tan(math.radians(10)), half[-1][1] + 8))
        profile = [(-x, z) for x, z in half[::-1]] + half
        channel = faces(
            *(((x, 0, z), (u, 0, w), (u, 30, w + 3), (x, 30, z + 3)) for (x, z), (u, w) in zip(profile, profile[1:]))
        )
        end = half[-1][0]
        steep, shallow = camlib.steep_and_shallow(
            "finish",
            ball(5),
            camlib.SurfaceMesh(channel.triangles, 0.01),
            -1,
            30,
            top_z_mm=15,
            bottom_z_mm=0.01,
            stepdown_mm=0.9,
            stepover_mm=0.9,
            **dict(RAMPED, feed_z_mm=19),
        )
        cuts = []
        for op in (steep, shallow):
            cuts += cutting(run(op, (-end, 0, -1), (end, 30, 16))[0])
        points = [
            (side * (10 + 5 * math.sin(a)), y, 5 - 5 * math.cos(a) + y / 10)
            for a in np.radians(range(0, 81, 4))
            for y in range(4, 28, 4)
            for side in (-1, 1)
        ]
        self.assertLess(left_over(cuts, 5, np.array(points)).max(), 0.05)

    def test_the_choices_are_named(self):
        with self.assertRaisesRegex(ValueError, "'parallel', 'scallop' or 'spiral'"):
            camlib.steep_and_shallow(
                "f", ball(3), "s", 0, 30, top_z_mm=5, bottom_z_mm=1, stepdown_mm=1, stepover_mm=1, shallow="x", **COMMON
            )


if __name__ == "__main__":
    unittest.main()
