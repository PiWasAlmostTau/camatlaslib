"""Adaptive rest roughing of a few places on a large part: a steering grid for each, over what still stands (#193)."""

import hashlib
import json
import math
import os
import unittest
from unittest import mock

import camlib
from camlib.motion import WorkFrame
from camlib.simulation import InitialStock, OperationUpdate, Simulation, Update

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


def rough(name, number, diameter, load, blocks=BLOCKS, plate=PLATE, **options):
    cutter = camlib.EndMill(name, diameter=diameter, flute_length=12, overall_length=60)
    radius = max(10, diameter / 2)
    tool = camlib.ToolAssembly(name, cutter, 20, 60, (camlib.HolderSection(20, 60, radius, radius),))
    triangles = box(0, 0, *plate, 0, FLOOR) + [t for b in blocks for t in box(*b, 0, TOP)]
    options = {"feed_mm_min": 1000, "plunge_mm_min": 300, **options}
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
        spindle_rpm=9000,
        tool_number=number,
        length_register=number,
        coolant="flood",
        **options,
    )


def simulate(operations, budget=3 << 30):
    """The cuts of the second operation, both reports, and the heights left."""
    stock = camlib.StockSpec((-5, -5, 0), (PLATE[0] + 5, PLATE[1] + 5, TOP), CELL)
    cuts, reports = [], []
    with (
        mock.patch.dict(os.environ, CAMLIB_MEMORY_BUDGET_BYTES=str(budget)),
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
        return cuts, reports, list(sim.state.heights)


def share_standing(heights, x0, y0, x1, y1):
    """How much of a rectangle has cells that may stand over the floor (heights are pairs of bounds, by rows)."""
    nx, ny = (math.ceil((side + 10) / CELL) for side in PLATE)
    assert len(heights) == 2 * nx * ny
    cells = [
        heights[2 * (row * nx + column) + 1]
        for row in range(int((y0 + 5) / CELL) + 1, int((y1 + 5) / CELL))
        for column in range(int((x0 + 5) / CELL) + 1, int((x1 + 5) / CELL))
    ]
    return sum(top > FLOOR + 0.01 for top in cells) / len(cells)


class RestGridTest(unittest.TestCase):
    def test_a_small_cutter_clears_one_gap_of_a_large_plate_in_little_memory(self):
        """A grid over the whole plate, at the 0.02 mm this load asks for, needs 29 GiB by the engine's own
        estimate, and was refused; the gap needs a small part of one."""
        cuts, reports, heights = simulate((rough("large", 1, 25, 6), rough("small", 2, 1, 0.1)))
        self.assertTrue(cuts)
        self.assertIn("bounded to the standing stock", json.dumps(reports[1]))
        # The middle of the gap is down on the floor, but for a cell here and there: the cutter is hardly wider than
        # a cell, and one that no sweep surely covers keeps its upper bound.
        self.assertLess(share_standing(heights, 21, 38, 34, 42), 0.1)
        # And no cut comes nearer to a block than the cutter and its allowance.
        for curve in cuts:
            for x, y, _ in (curve["start"], curve["end"]):
                for x0, y0, x1, y1 in BLOCKS:
                    off = math.hypot(max(x0 - x, 0, x - x1), max(y0 - y, 0, y - y1))
                    self.assertGreaterEqual(off, 0.5 + ALLOWANCE - 1e-6)

    def test_gaps_far_apart_on_a_large_plate_are_cleared_one_after_the_other(self):
        """One box round both gaps is most of the plate again, whose grid was refused."""
        far = tuple((x0 + 320, y0 + 200, x1 + 320, y1 + 200) for x0, y0, x1, y1 in BLOCKS)
        blocks = BLOCKS + far
        cuts, reports, heights = simulate(
            (rough("large", 1, 25, 6, blocks), rough("small", 2, 1, 0.1, blocks)), budget=1 << 30
        )
        self.assertTrue(cuts)
        for dx, dy in ((0, 0), (320, 200)):
            self.assertLess(share_standing(heights, 21 + dx, 38 + dy, 34 + dx, 42 + dy), 0.1)
        self.assertEqual(reports[1]["layers"][0]["clearing"]["residual_reachable_area_mm2"], 0)

    def test_a_wall_run_stops_before_a_corner_that_is_cleared_later(self):
        """The large cutter leaves the corners of a pocket. At these feeds a run along its walls may go on through
        110 mm of air, farther than from one corner to the next, but the next still has all its stock."""
        a, b = 60.0, 140.0
        walls = ((0, 0, PLATE[0], a), (0, b, *PLATE), (0, a, a, b), (b, a, PLATE[0], b))
        feeds = {"feed_mm_min": 2000, "plunge_mm_min": 60}
        cuts, reports, _ = simulate(
            (rough("large", 1, 25, 4, walls, **feeds), rough("small", 2, 2, 0.2, walls, **feeds))
        )
        self.assertTrue(cuts)
        clearing = reports[1]["layers"][0]["clearing"]
        # Only a bit of each corner confines the cutter; running through three whole ones was 56 mm.
        self.assertLess(clearing.get("confined_stroke_mm", 0), 5)
        self.assertEqual(clearing["residual_reachable_area_mm2"], 0)

    def test_the_outer_walls_get_their_pass_where_the_stock_is_little_wider_than_the_part(self):
        """The cutter's centre runs outside the stock there, where no window reached: the pass along the walls was
        dropped without a word, and cusps of 0.8 mm stood."""
        x1, y1 = 440.0, 350.0
        operation = rough("large", 1, 10, 1, ((0, 0, x1, y1),), (x1, y1))
        near = 0.0
        with Simulation(
            stock=camlib.StockSpec((-2, -2, 0), (x1 + 2, y1 + 2, TOP), 1),
            tools=(operation.tool,),
            operations=(operation,),
            revision="little-stock",
            initial_position_mm=(-30, -30, 60),
        ) as sim:
            for update in sim.run_operations():
                if isinstance(update, OperationUpdate) and update.stage == "end":
                    clearing = update.report["layers"][0]["clearing"]
                elif isinstance(update, Update) and update.motion["kind"] == "cut":
                    a, b = update.motion["curve"]["start"], update.motion["curve"]["end"]
                    # Along the lower wall, as close as the allowance lets it.
                    if max(a[1], b[1]) < -5 and max(a[1], b[1]) > -5.25:
                        near += abs(b[0] - a[0])
        self.assertEqual(clearing["wall_passes"], 1)
        self.assertGreater(near, x1 - 10)
        self.assertLess(clearing["residual_unresolved_area_mm2"], 1)

    def test_a_part_cut_round_from_the_other_side_is_not_gone_round_again(self):
        """The stock round the block went from below: its cells are low and no cut along this axis went there. One lump
        stands beside the block. The pass along the walls counted the whole outline, and the grid was refused."""
        stock = camlib.StockSpec((-4, -4, 0), (204, 156, TOP), CELL)
        block, lump = (40.0, 40.0, 160.0, 120.0), (160.0, 72.0, 168.0, 80.0)
        nx, ny = round(208 / CELL), round(160 / CELL)

        def standing(x, y):
            return any(x0 < x < x1 and y0 < y < y1 for x0, y0, x1, y1 in (block, lump))

        bounds = tuple(
            (TOP, TOP) if standing((i + 0.5) * CELL - 4, (j + 0.5) * CELL - 4) else (FLOOR, FLOOR)
            for j in range(ny)
            for i in range(nx)
        )
        blank = InitialStock("turned-over", "1", hashlib.sha256(b"made up").hexdigest(), bounds, WorkFrame(), 0)
        operation = rough("small", 1, 1, 0.1, (block,), (200.0, 152.0))
        cuts = []
        with (
            mock.patch.dict(os.environ, CAMLIB_MEMORY_BUDGET_BYTES=str(1 << 30)),
            Simulation(
                stock=stock,
                tools=(operation.tool,),
                operations=(operation,),
                initial_stock=blank,
                revision="turned-over",
                initial_position_mm=(-30, -30, 60),
            ) as sim,
        ):
            for update in sim.run_operations():
                if isinstance(update, OperationUpdate) and update.stage == "end":
                    clearing = update.report["layers"][0]["clearing"]
                elif isinstance(update, Update) and update.motion["kind"] == "cut":
                    cuts.append(update.motion["curve"])
        self.assertEqual(clearing["residual_reachable_area_mm2"], 0)
        self.assertTrue(cuts)
        for curve in cuts:
            for x, y, _ in (curve["start"], curve["end"]):
                self.assertLess(math.hypot(x - 164, y - 76), 12)


if __name__ == "__main__":
    unittest.main()
