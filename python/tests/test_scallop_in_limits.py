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

    def test_the_choices_are_named(self):
        with self.assertRaisesRegex(ValueError, "'parallel', 'scallop' or 'spiral'"):
            camlib.steep_and_shallow(
                "f", ball(3), "s", 0, 30, top_z_mm=5, bottom_z_mm=1, stepdown_mm=1, stepover_mm=1, shallow="x", **COMMON
            )


if __name__ == "__main__":
    unittest.main()
