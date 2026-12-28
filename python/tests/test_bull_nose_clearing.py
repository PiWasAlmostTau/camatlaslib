"""Bull-nose end mills in Facing, Contour and Pocket: the floor, the walls and the round at their foot, measured from
the moves themselves with the cutter's own profile."""

import math
import unittest

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from camlib.simulation import OperationUpdate, Simulation, SimulationError, Update

RADIUS, CORNER = 5.0, 1.5
TOP, FLOOR = 10.0, 4.0
ARGS = {
    "clearance_z_mm": 20,
    "feed_mm_min": 1000,
    "plunge_mm_min": 300,
    "spindle_rpm": 9000,
    "tool_number": 1,
    "length_register": 1,
    "coolant": "flood",
}


def tool(corner=CORNER, flute=12):
    dims = {"diameter": 2 * RADIUS, "flute_length": flute, "overall_length": 60}
    cutter = camlib.BullEndMill("bull", corner_radius=corner, **dims) if corner else camlib.EndMill("flat", **dims)
    return camlib.ToolAssembly("t", cutter, 30, 60, (camlib.HolderSection(30, 60, 15, 15),))


def region(outer, *holes):
    return PlanarRegion(
        "made-up", (Component(Boundary.polygon(outer), tuple(Boundary.polygon(h) for h in holes)),), 1e-4
    )


def square(x0, y0, x1, y1):
    return ((x0, y0), (x1, y0), (x1, y1), (x0, y1))


def cut(operation, low=(0, 0, 0), high=(60, 50, TOP)):
    """The feed moves of the operation as straight pieces, and its report."""
    pieces = []
    with Simulation(
        stock=camlib.StockSpec(low, high, 1),
        tools=(operation.tool,),
        operations=(operation,),
        revision="bull",
        initial_position_mm=(0, 0, 60),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, OperationUpdate) and update.stage == "end":
                report = update.report
            elif isinstance(update, Update) and update.motion["kind"] != "rapid":
                points = along(update.motion["curve"])
                pieces += zip(points, points[1:])
    return pieces, report


def along(curve):
    a, b = curve["start"], curve["end"]
    if "center" not in curve:
        return [a, b]
    c, sweep = curve["center"], curve["sweep_rad"]
    n = max(2, math.ceil(abs(sweep) * 60))
    r, at = math.hypot(a[0] - c[0], a[1] - c[1]), math.atan2(a[1] - c[1], a[0] - c[0])
    return [
        (c[0] + r * math.cos(at + sweep * i / n), c[1] + r * math.sin(at + sweep * i / n), a[2] + (b[2] - a[2]) * i / n)
        for i in range(n + 1)
    ]


def height(pieces, x, y, corner=CORNER):
    """What stands at a place after the moves: the lowest the cutter's profile came there."""
    lowest = TOP
    for a, b in pieces:
        d = (b[0] - a[0], b[1] - a[1])
        length = d[0] * d[0] + d[1] * d[1]
        t = min(1, max(0, ((x - a[0]) * d[0] + (y - a[1]) * d[1]) / length)) if length else 1
        off = math.hypot(x - a[0] - t * d[0], y - a[1] - t * d[1])
        if off <= RADIUS:
            over = max(0, off - (RADIUS - corner))
            # (On a slope the nearest place is not the lowest one: too high, never too low.)
            lowest = min(lowest, a[2] + t * (b[2] - a[2]) + corner - math.sqrt(corner * corner - over * over))
    return lowest


def foot(off, corner=CORNER):
    """The round a corner leaves over the floor, that far from the wall."""
    return FLOOR + (corner - math.sqrt(corner**2 - (corner - off) ** 2) if off < corner else 0)


class BullNoseClearingTest(unittest.TestCase):
    def test_a_pocket_has_a_flat_floor_and_the_corner_at_the_foot_of_its_walls(self):
        """The rows are up to the flat bottom's width apart, round an island too."""
        shape = region(square(5, 5, 55, 45), square(25, 20, 35, 30))
        for load, corner in ((5, 1.5), (3.9, 3.0)):
            operation = camlib.Pocket(
                "p", tool(corner), shape, TOP, FLOOR, 3, load, entry=camlib.HelicalEntry(), **ARGS
            )
            pieces, report = cut(operation)
            self.assertEqual(report["geometric_residual_status"], "unknown")
            for i in range(101):
                for j in range(81):
                    x, y = 5 + i / 2, 5 + j / 2
                    wall = min(x - 5, 55 - x, y - 5, 45 - y)
                    island = math.hypot(max(25 - x, 0, x - 35), max(20 - y, 0, y - 30))
                    if island == 0 or wall == 0:
                        self.assertGreaterEqual(height(pieces, x, y, corner), TOP - 1e-6)
                        continue
                    # A cutter leaves its radius in the four inside corners.
                    if max(min(x - 5, 55 - x), min(y - 5, 45 - y)) < RADIUS:
                        continue
                    stands = height(pieces, x, y, corner)
                    self.assertLessEqual(stands, foot(min(wall, island), corner) + 0.02, (load, x, y))
                    self.assertGreaterEqual(stands, FLOOR - 1e-6)

    def test_rows_wider_than_the_flat_bottom_are_refused(self):
        shape = region(square(5, 5, 55, 45))
        with self.assertRaisesRegex(SimulationError, "flat bottom 4"):
            cut(camlib.Pocket("p", tool(3), shape, TOP, FLOOR, 3, 4.1, entry=camlib.HelicalEntry(), **ARGS))
        with self.assertRaisesRegex(SimulationError, "floor-cutting diameter 4"):
            cut(camlib.Facing("f", tool(3), FLOOR, 3, 4.1, edge_overlap_mm=1, **ARGS))
        passes = camlib.WallPasses(2, 2.1)
        with self.assertRaisesRegex(SimulationError, "radius of the bull nose's flat bottom 2"):
            cut(camlib.Contour("c", tool(3), shape, FLOOR, 3, wall_passes=passes, **ARGS))
        with self.assertRaisesRegex(SimulationError, "radius of the bull nose's flat bottom 2"):
            cut(camlib.Pocket("p", tool(3), shape, TOP, FLOOR, 3, 3, wall_passes=passes, **ARGS))

    def test_facing_leaves_no_ridge_and_no_rim(self):
        for corner in (1.5, 4.0):
            floor = 2 * (RADIUS - corner)
            pieces, _ = cut(camlib.Facing("f", tool(corner), FLOOR, 3, floor - 0.01, edge_overlap_mm=0.2, **ARGS))
            for i in range(121):
                for j in range(101):
                    self.assertAlmostEqual(height(pieces, i / 2, j / 2, corner), FLOOR, 6)

    def test_a_contour_s_wall_is_whole_down_to_the_corner(self):
        part = square(20, 15, 40, 35)
        pieces, report = cut(
            camlib.Contour("c", tool(), region(part), FLOOR, 3, wall_passes=camlib.WallPasses(2, 3.5), **ARGS)
        )
        self.assertIn("bull nose", " ".join(report["diagnostics"]))
        for j in range(41):
            y = 15 + j / 2
            for off in (0.05, 0.3, 0.8, 1.4, 1.5, 4, 8, 11):
                stands = height(pieces, 40 + off, y)
                self.assertLessEqual(stands, foot(off - 0.02) + 1e-3 if off < 11 else FLOOR, (off, y))
                self.assertGreaterEqual(stands, foot(off) - 1e-6)
            self.assertEqual(height(pieces, 40, y), TOP)

    def test_several_wall_passes_leave_nothing_standing_in_a_corner(self):
        """In a corner two loops lie further apart than along a wall: a step as wide as the rows' leaves a post there."""
        sharp = ((5, 5), (55, 5), (5, 30))
        around = region(square(-20, -20, 80, 50), sharp)
        passes = camlib.WallPasses(2, RADIUS - CORNER)
        for name, operation in (
            ("pocket", camlib.Pocket("p", tool(), region(sharp), TOP, FLOOR, 3, 4, wall_passes=passes, **ARGS)),
            (
                "contour",
                camlib.Contour("c", tool(), around, FLOOR, 3, boundaries="holes", wall_passes=passes, **ARGS),
            ),
        ):
            pieces, _ = cut(operation)
            # The loop along the walls, for the places it goes round.
            for i in range(20, 200):
                for j in range(20, 120):
                    x, y = i / 4, j / 4
                    slant = ((55 - x) * 25 - (y - 5) * 50) / math.hypot(25, 50)
                    wall = min(x - 5, y - 5, slant)
                    if wall < RADIUS or name == "contour" and wall > RADIUS + passes.stepover_mm:
                        continue
                    self.assertAlmostEqual(height(pieces, x, y), FLOOR, 6, (name, x, y))

    def test_facing_s_own_choices_suit_the_flat_bottom(self):
        pieces, _ = cut(camlib.Facing("f", tool(4.5), FLOOR, 3, 0.7, **ARGS))
        for i in range(61):
            self.assertAlmostEqual(height(pieces, i, 25, 4.5), FLOOR, 6)
        with self.assertRaisesRegex(SimulationError, "engagement_band is unavailable with a bull nose"):
            cut(camlib.Facing("f", tool(), FLOOR, 3, 5, engagement_band=(0.1, 0.9), **ARGS))

    def test_a_wrapped_pocket_s_walls_are_held_to_their_tolerance(self):
        cutter = camlib.BullEndMill("em6", diameter=6, corner_radius=1, flute_length=16, overall_length=70)
        mill = camlib.ToolAssembly("em6", cutter, 45, 80, (camlib.HolderSection(45, 80, 10, 10),))
        work = camlib.Pocket(
            "slot",
            mill,
            region(square(4, -6, 14, 6)),
            0,
            -3,
            1.5,
            2,
            entry=camlib.HelicalEntry(1),
            **dict(ARGS, clearance_z_mm=5),
        )
        axis = camlib.RotaryAxis((0, 0, 0), (1, 0, 0), (0, 0, 1))
        operation = camlib.Wrap(work, axis, 20, walls=camlib.ParallelWalls(tolerance_mm=0.05))
        with self.assertRaisesRegex(SimulationError, "radial"):
            cut(operation, (0, -20, -20), (18, 20, 20))

    def test_roughing_and_adaptive_pockets_still_ask_for_a_flat_one(self):
        shape = region(square(5, 5, 55, 45))
        with self.assertRaisesRegex(SimulationError, "adaptive clearing needs a flat end mill"):
            cut(
                camlib.AdaptivePocket(
                    "a", tool(), shape, TOP, FLOOR, 3, 1, 20, **{k: v for k, v in ARGS.items() if k != "clearance_z_mm"}
                )
            )


if __name__ == "__main__":
    unittest.main()
