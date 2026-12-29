"""Finishing passes that run along the edge of the allowed area, closer than half a sample. Made-up shapes only."""

import math
import unittest

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from test_finishing_gaps import ball, cutting, run
from test_scallop_in_limits import RAMPED, height_field, lifts


def allowed(points):
    return camlib.Limits(contain=PlanarRegion("allowed", (Component(Boundary.polygon(points)),), 1e-4))


class PassesAtTheLimitsEdgeTest(unittest.TestCase):
    def test_a_ring_along_a_wavy_edge_stays_in_one_piece(self):
        # Eleven shallow waves round the edge: the outer ring runs hundredths inside it. Cut into scraps, one of
        # them 0.7 mm long, the operation was refused for want of room to ramp.
        def edge(t):
            r = 14 + 0.4 * math.sin(11 * t)
            return r * math.cos(t), r * math.sin(t)

        sheet = height_field(-30, 30, 2, lambda x, y: 1.5 * math.sin(x / 9) * math.cos(y / 11))
        rings = camlib.Scallop("rings", ball(4), sheet, -4, 1, 30, contain_by="center", **RAMPED)
        limits = allowed([edge(math.tau * k / 240) for k in range(240)])
        moves = run(rings, (-30, -30, -4), (30, 30, 2), limits)[0]
        self.assertEqual(lifts(moves), 1)
        for a, b in cutting(moves):
            for x, y, _ in (a, b):
                self.assertLessEqual(math.hypot(x, y), 14 + 0.4 * math.sin(11 * math.atan2(y, x)) + 0.002)

    def test_a_link_between_rows_goes_round_a_notch_in_the_edge(self):
        # The rows end at X7, a hair inside the allowed area; between them notches 0.2 mm wide reach in to X6.5.
        notches = [p for y in range(-4, 4) for p in ((8, y), (6.5, y + 0.01), (6.5, y + 0.2), (8, y + 0.22))]
        sheet = height_field(-20, 20, 5, lambda x, y: 0)
        rows = camlib.Parallel("rows", ball(3), sheet, -2, 1, 30, contain_by="center", **RAMPED)
        limits = allowed([(-8, -6), (8, -6), *notches, (8, 6), (-8, 6)])
        cuts = cutting(run(rows, (-20, -20, -2), (20, 20, 1), limits)[0])
        self.assertGreater(len(cuts), 10)
        for a, b in cuts:
            for y in range(-4, 4):
                # Where the move crosses the middle of a notch, 1.4 mm deep there.
                low, high = sorted((a[1], b[1]))
                if low < y + 0.1 < high:
                    x = a[0] + (y + 0.1 - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
                    self.assertLess(x, 6.51)


if __name__ == "__main__":
    unittest.main()
