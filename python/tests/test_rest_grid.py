"""Adaptive rest roughing of a few places on a large part: the steering grid covers what still stands (#193)."""

import json
import math
import os
import unittest
from unittest import mock

import camlib
from camlib.simulation import OperationUpdate, Simulation, Update

PLATE = (400.0, 300.0)
TOP, FLOOR = 8.0, 4.0
# Two blocks 10 mm apart: a 25 mm cutter clears the plate round them and leaves the gap between them.
BLOCKS = ((20.0, 20.0, 35.0, 35.0), (20.0, 45.0, 35.0, 60.0))
ALLOWANCE = 0.2
CELL = 0.8


def box(x0, y0, x1, y1, z0, z1):
    v = [(x, y, z) for z in (z0, z1) for y in (y0, y1) for x in (x0, x1)]
    quads = ((0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5))
    return [t for a, b, c, d in quads for t in ((v[a], v[b], v[c]), (v[a], v[c], v[d]))]


def rough(name, number, diameter, load):
    cutter = camlib.EndMill(name, diameter=diameter, flute_length=12, overall_length=60)
    radius = max(10, diameter / 2)
    tool = camlib.ToolAssembly(name, cutter, 20, 60, (camlib.HolderSection(20, 60, radius, radius),))
    triangles = box(0, 0, *PLATE, 0, FLOOR) + [t for b in BLOCKS for t in box(*b, 0, TOP)]
    return camlib.Roughing(
        name,
        tool,
        camlib.SurfaceMesh(triangles, 1e-6),
        TOP,
        FLOOR,
        4,
        20,
        clearing=camlib.AdaptiveClearing(load),
        radial_allowance_mm=ALLOWANCE,
        feed_mm_min=1000,
        plunge_mm_min=300,
        spindle_rpm=9000,
        tool_number=number,
        length_register=number,
        coolant="flood",
    )


class RestGridTest(unittest.TestCase):
    def test_a_small_cutter_clears_one_gap_of_a_large_plate_in_little_memory(self):
        """A grid over the whole plate, at the 0.02 mm this load asks for, needs 29 GiB by the engine's own
        estimate, and was refused; the gap needs a small part of one."""
        operations = (rough("large", 1, 25, 6), rough("small", 2, 1, 0.1))
        stock = camlib.StockSpec((-5, -5, 0), (PLATE[0] + 5, PLATE[1] + 5, TOP), CELL)
        cuts, reports = [], []
        with (
            mock.patch.dict(os.environ, CAMLIB_MEMORY_BUDGET_BYTES=str(3 << 30)),
            Simulation(
                stock=stock,
                tools=tuple(o.tool for o in operations),
                operations=operations,
                revision="rest-grid",
                initial_position_mm=(-30, -30, 60),
            ) as sim,
        ):
            for update in sim.run_operations():
                if isinstance(update, OperationUpdate):
                    if update.stage == "end":
                        reports.append(update.report)
                elif isinstance(update, Update) and len(reports) == 1 and update.motion["kind"] == "cut":
                    cuts.append(update.motion["curve"])
            heights = list(sim.state.heights)
        self.assertTrue(cuts)
        self.assertIn("bounded to the standing stock", json.dumps(reports[1]))
        # The middle of the gap is down on the floor, but for a cell here and there: the cutter is hardly wider than
        # a cell, and one that no sweep surely covers keeps its upper bound (heights are pairs of bounds, by rows).
        nx, ny = (math.ceil((side + 10) / CELL) for side in PLATE)
        self.assertEqual(len(heights), 2 * nx * ny)
        gap = [
            heights[2 * (row * nx + column) + 1]
            for row in range(int(43 / CELL), int(47 / CELL))
            for column in range(int(26 / CELL), int(39 / CELL))
        ]
        self.assertLess(sum(top > FLOOR + 0.01 for top in gap), 0.1 * len(gap))
        # And no cut comes nearer to a block than the cutter and its allowance.
        for curve in cuts:
            for x, y, _ in (curve["start"], curve["end"]):
                for x0, y0, x1, y1 in BLOCKS:
                    off = math.hypot(max(x0 - x, 0, x - x1), max(y0 - y, 0, y - y1))
                    self.assertGreaterEqual(off, 0.5 + ALLOWANCE - 1e-6)


if __name__ == "__main__":
    unittest.main()
