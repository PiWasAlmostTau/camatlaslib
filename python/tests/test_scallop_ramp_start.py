"""How a Scallop comes down onto stock an earlier pass has left: ramps by the ball's shape.

A made-up tray with a gently waved floor and steep sides, first cut to 0.4 mm over its size.
"""

import dataclasses
import math
import unittest

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from camlib.simulation import OperationUpdate, Simulation, Update
from test_finishing_gaps import COMMON, ball
from test_scallop_in_limits import height_field

RADIUS = 4.0
SIDE = 2.4  # How far the sides reach in from the top's edge at 22 mm.


def tray(x, y):
    inside = min(22 - abs(x), 22 - abs(y))
    if inside < SIDE:
        return -2.5 * max(0.0, inside)
    return -6 + 0.8 * math.sin(x / 5) * math.cos(y / 6) * min(1.0, (inside - SIDE) / 4)


def finished(limits):
    """The moves and report of the finishing Scallop."""
    entry = camlib.RampEntry(5, min_length_mm=2)
    mesh = height_field(-26, 26, 1, tray)
    rough = camlib.Scallop("rough", ball(RADIUS), mesh, -9, 1.5, 30, stock_to_leave_mm=0.4, entry=entry, **COMMON)
    fine = dataclasses.replace(rough, id="fine", stepover_mm=1.0, stock_to_leave_mm=0.0, contain_by="center")
    moves, report = [], None
    with Simulation(
        stock=camlib.DexelStockSpec((-26, -26, -9), (26, 26, 0), 0.5),
        tools=(rough.tool,),
        operations=(rough, dict(fine.to_dict(), limits=limits.to_dict())),
        revision="made-up",
        initial_position_mm=(0, 0, 40),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, Update) and update.motion["operation"] == "fine":
                moves.append(update.motion)
            elif isinstance(update, OperationUpdate) and update.stage == "end":
                report = update.report
    return moves, report


def ends(moves, kind):
    return [(m["curve"]["start"], m["curve"]["end"]) for m in moves if m["kind"] == kind]


class ScallopRampStartTest(unittest.TestCase):
    def test_a_ramp_starts_where_the_ball_clears_the_stock(self):
        # Rings that end near the sides: a flat disc of the ball's radius stands on their skin 4 mm further up.
        points = [math.tau * k / 80 for k in range(80)]
        radii = [17 + 0.6 * math.sin(7 * a) for a in points]
        edge = Boundary.polygon([(r * math.cos(a), r * math.sin(a)) for r, a in zip(radii, points)])
        moves, report = finished(camlib.Limits(contain=PlanarRegion("wavy", (Component(edge),), 1e-4)))
        ramped = sum(math.dist(a[:2], b[:2]) for a, b in ends(moves, "plunge"))
        self.assertGreater(report["ramped_entries"], 0)
        # 0.4 mm of skin is 4.6 mm of ramp at 5 degrees; on the floor's slopes and curves a few times that
        # (81 mm each before).
        self.assertLess(ramped / report["ramped_entries"], 40)


if __name__ == "__main__":
    unittest.main()
