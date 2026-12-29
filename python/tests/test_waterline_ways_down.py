"""Waterline goes down each wall once, from top to bottom, and cuts on past a short stretch it need not cut.

A made-up tray with sloped, uneven walls and an island in it. The wall and the island were one stack of contours, cut
in turns, so every level was entered again for each from the top of the stock. And along the foot of a wall, where the ball's
contact jumps to the floor, one more level is cut where it jumps far: in scraps of a few millimetres, each entered
from the top down a ramp many times its length.
"""

import math
import unittest

import camlib
from test_finishing_gaps import COMMON, ball, faces, run

DEEP = 8.0
SIDES = 72


def ring(radius, wave, grow, z, uneven=0.0):
    """Points round the origin at height `z`; `grow` is how far out a wall there has gone."""
    points = []
    for k in range(SIDES):
        a = math.tau * k / SIDES
        r = radius + wave * math.cos(5 * a) + grow * (1 + uneven * math.cos(9 * a))
        points.append((r * math.cos(a), r * math.sin(a), z))
    return points


def band(low, high):
    """The faces between two rings, seen from within the lower one."""
    n = len(low)
    return [(low[k], low[(k + 1) % n], high[(k + 1) % n], high[k]) for k in range(n)]


def tray(island):
    out = DEEP / math.tan(math.radians(62))
    foot = ring(30, 1.5, 0, -DEEP)
    sides = band(foot, ring(30, 1.5, out, 0, 0.12))
    if not island:
        return faces(*sides, *((a, b, (0, 0, -DEEP), a) for a, b in zip(foot, foot[1:] + foot[:1])))
    inner = ring(12, 0.5, 0, -DEEP)
    top = ring(12, 0.5, -out, 0, 0.12)
    sides += [(b, a, d, c) for a, b, c, d in band(inner, top)]
    sides += band(inner, foot)
    sides += [(a, b, (0, 0, 0), a) for a, b in zip(top, top[1:] + top[:1])]
    return faces(*sides)


def levels(surface, bottom, slope):
    pass_ = camlib.Waterline(
        "levels",
        ball(4),
        surface=surface,
        floor_z_mm=-DEEP - 1,
        top_z_mm=-1,
        bottom_z_mm=bottom,
        stepdown_mm=0.5,
        slope_from_deg=slope,
        clearance_z_mm=30,
        entry=camlib.RampEntry(3),
        **COMMON,
    )
    return run(pass_, (-40, -40, -DEEP - 2), (40, 40, 0))


def ways(moves):
    """How often the pass comes in from above, the way down in all, and the length cut."""
    long = {"plunge": 0.0, "cut": 0.0}
    entries, before = 0, None
    for m in moves:
        kind, a, b = m["kind"], m["curve"]["start"], m["curve"]["end"]
        if kind in long:
            long[kind] += math.dist(a, b)
        entries += kind == "plunge" and before == "rapid"
        before = kind
    return entries, long["plunge"], long["cut"]


class WaysDownTest(unittest.TestCase):
    def test_a_wall_the_island_in_it_and_the_outline_are_each_gone_down_once(self):
        moves, report, _ = levels(tray(True), -6, 0)
        entries, down, _ = ways(moves)
        self.assertGreaterEqual(report["levels_completed"], 10)
        # The wall, the island and the tray's own outline.
        self.assertEqual(entries, 3)
        # A step down is 0.5 mm at 3 degrees, 9.6 mm long; the way in, from the feed height, as much and 13 mm more.
        self.assertLess(down, 3 * (report["levels_completed"] * 9.7 + 30))

    def test_scraps_at_the_foot_of_a_wall_are_cut_on_from_one_to_the_next(self):
        moves, _, _ = levels(tray(False), -DEEP, 40)
        entries, down, cut = ways(moves)
        self.assertLessEqual(entries, 3)
        self.assertLess(down, 0.1 * cut)


if __name__ == "__main__":
    unittest.main()
