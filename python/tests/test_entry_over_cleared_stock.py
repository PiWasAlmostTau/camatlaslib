"""Where a pocket's ramp or helix starts once an earlier operation has cleared the pocket but for a skin on its floor
and walls: just over what stands, not at the pocket's top."""

import math
import unittest

import camlib
from camlib.planar import Boundary, Component, PlanarRegion
from camlib.simulation import OperationUpdate, Simulation, Update

TOP, FLOOR, LEFT = 20.0, 5.0, 0.5
ARGS = {
    "clearance_z_mm": 30,
    "feed_mm_min": 1000,
    "plunge_mm_min": 300,
    "spindle_rpm": 9000,
    "coolant": "flood",
}


def tool(id, cutter):
    return camlib.ToolAssembly(id, cutter, 45, 80, (camlib.HolderSection(45, 80, 15, 15),))


SIZE = {"flute_length": 30, "overall_length": 80}
WIDE = tool("wide", camlib.EndMill("wide", diameter=12, **SIZE))
ROUND = tool("round", camlib.BullEndMill("round", diameter=12, corner_radius=1, **SIZE))
SMALL = tool("small", camlib.EndMill("small", diameter=8, **SIZE))


def pocket(id, mill, box, floor, stepdown=4, **more):
    (x0, y0, x1, y1), number = box, 2 if mill is SMALL else 1
    region = PlanarRegion("made-up", (Component(Boundary.polygon(((x0, y0), (x1, y0), (x1, y1), (x0, y1)))),))
    more = dict(ARGS, tool_number=number, length_register=number, **more)
    return camlib.Pocket(id, mill, region, TOP, floor, stepdown, 4, **more)


def run(*operations, length=80):
    """The pieces of the last operation's moves (kind, start, end, length), its report and what is left."""
    moves = []
    with Simulation(
        stock=camlib.StockSpec((0, 0, 0), (length, 50, TOP), 0.5),
        tools=tuple({o.tool.id: o.tool for o in operations}.values()),
        operations=operations,
        revision="made-up",
        initial_position_mm=(0, 0, 60),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, OperationUpdate) and update.stage == "end":
                report = update.report
            elif isinstance(update, Update) and update.motion["operation"] == operations[-1].id:
                curve = update.motion["curve"]
                a, b = curve["start"], curve["end"]
                flat = math.dist(a[:2], b[:2])
                if "center" in curve:
                    flat = abs(curve["sweep_rad"]) * math.dist(a[:2], curve["center"][:2])
                moves.append((update.motion["kind"], a, b, flat))
        return moves, report, sim.state.volume()


def sloped(moves):
    return [m for m in moves if m[1][2] > m[2][2] + 1e-9 and m[3] > 1e-6]


BOX = (5, 5, 75, 45)


class EntryOverClearedStockTest(unittest.TestCase):
    def test_a_ramp_starts_where_the_least_stands(self):
        """The rows begin at a wall, which has its skin up to the top: the ramp is made further along, and the tool goes
        back at depth."""
        roughed = pocket("rough", WIDE, BOX, FLOOR + LEFT, entry=camlib.HelicalEntry(), radial_allowance_mm=0.3)
        ramp = camlib.RampEntry(3, min_length_mm=10)
        moves, report, left = run(roughed, pocket("finish", SMALL, BOX, FLOOR, entry=ramp))
        # (The pass along the walls cuts their skin all the way, and ramps into it from the level above.)
        rows = [m for m in sloped(moves) if m[1][1] == m[2][1] > 5 + 4 + 1]
        self.assertTrue(rows)
        # Only the last level has anything on it: half a millimetre, at three degrees.
        self.assertLessEqual(max(m[1][2] for m in rows), FLOOR + LEFT + 0.01)
        self.assertAlmostEqual(sum(m[3] for m in rows), LEFT / math.tan(math.radians(3)), delta=0.3)
        self.assertLessEqual(report["max_ramp_angle_deg"], 3 + 1e-6)
        # The pocket comes out as with a straight plunge at the start of each cut.
        _, _, plunged = run(roughed, pocket("finish", SMALL, BOX, FLOOR))
        self.assertEqual(left, plunged)

    def test_a_ramp_into_whole_stock_starts_at_the_top(self):
        moves, _, _ = run(pocket("only", SMALL, BOX, FLOOR, entry=camlib.RampEntry(3, min_length_mm=10)))
        self.assertAlmostEqual(max(m[1][2] for m in sloped(moves)), TOP)
        # Each level's ramps from the level above.
        drops = [m[1][2] - m[2][2] for m in sloped(moves)]
        self.assertGreaterEqual(sum(drops), TOP - FLOOR)

    def test_a_dip_too_short_to_help_does_not_draw_the_ramp_in(self):
        """A slot two millimetres deep across the rows: a ramp in it would turn round again and again."""
        box = (5, 5, 295, 45)
        slot = pocket("slot", WIDE, (140, -10, 162, 60), TOP - 2)
        finish = pocket("finish", SMALL, box, TOP - 8, 8, entry=camlib.RampEntry(3, min_length_mm=5))
        ramps = [run(*operations, length=300)[1]["ramp_entries"] for operations in ((finish,), (slot, finish))]
        self.assertEqual(ramps[0], ramps[1])
        moves, _, _ = run(slot, finish, length=300)
        self.assertGreater(min(m[3] for m in sloped(moves)), 100)

    def test_a_helix_starts_over_what_a_bull_nose_left(self):
        """What a bull nose cut is known from the stock's cells alone."""
        low = TOP - 6
        faced = camlib.Facing("face", ROUND, low, 3, 8, tool_number=1, length_register=1, **ARGS)
        moves, _, _ = run(faced, pocket("finish", SMALL, BOX, FLOOR, 20, entry=camlib.HelicalEntry()))
        self.assertTrue(sloped(moves))
        self.assertLessEqual(max(m[1][2] for m in sloped(moves)), low + 0.01)


if __name__ == "__main__":
    unittest.main()
