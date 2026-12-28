"""Rapid descents: with `Setup(rapid_descent_clearance_mm=...)` a straight
plunge is a rapid down to that far over the stock that still stands under the
tool, and feeds from there, instead of feeding down from a height over the
whole block. The path is the same, the stock-contact check reads every rapid
clear, and the feed left over stock is no longer than the clearance."""

import math
from dataclasses import replace
import unittest

import camlib
from camlib.simulation import OperationUpdate, Simulation, SimulationError, Update, VerificationUpdate
from support.swarf import twisted_setup
from test_limits import limited, square, tool
from test_surface_patterns import patterns, roof, roughed_roof_stock
from test_vcarve import vbit

CELL = 0.25
TOP = 10  # of the block
LOW = 5  # of all of it but a strip along its back, once `cleared`
HIGH = 40  # clearance height, and with no others given the feed height too
FED = dict(
    feed_mm_min=600,
    plunge_mm_min=150,
    spindle_rpm=12000,
    tool_number=1,
    length_register=1,
    coolant="flood",
)
BEVEL = camlib.ToolAssembly(
    "c90",
    camlib.ChamferMill(
        "c90", angle=90, tip_diameter=0.2, diameter=6, flute_length=4, overall_length=60, center_cutting=True
    ),
    35,
    60,
    (camlib.HolderSection(35, 60, 8, 8),),
)
STOCK = camlib.StockSpec((0, 0, 0), (60, 60, TOP), CELL)


def cleared():
    """The block down to LOW but for a strip along its back."""
    return camlib.Pocket("clear", tool(), square(-8, -8, 68, 50), TOP, LOW, 2.5, 3, HIGH, **FED)


def nearest(state, tool, tip):
    """How near a stock cell's whole-cell bound comes to the assembly with its
    tip at `tip`, each part of it as a cylinder up from its lower end."""
    x, y, z = tip
    cutter = tool.cutter
    parts = [(cutter.diameter_mm / 2, 0), (cutter.shank_diameter_mm / 2, cutter.cutting_length_mm)]
    parts += [(max(h.radius_min_mm, h.radius_max_mm), h.z_min_mm) for h in tool.holders]
    reach = max(radius for radius, _ in parts) + 2
    heights = state.heights
    best = math.inf

    def cells(at, low, step, count):
        return range(max(0, int((at - reach - low) / step)), min(count, max(0, int((at + reach - low) / step) + 1)))

    for iy in cells(y, state.min_mm[1], state.dy, state.ny):
        y0 = state.min_mm[1] + iy * state.dy
        dy = max(y0 - y, y - y0 - state.dy, 0.0)
        for ix in cells(x, state.min_mm[0], state.dx, state.nx):
            x0 = state.min_mm[0] + ix * state.dx
            dx = max(x0 - x, x - x0 - state.dx, 0.0)
            top, away = heights[2 * (iy * state.nx + ix) + 1], math.hypot(dx, dy)
            for radius, low in parts:
                best = min(best, math.hypot(max(away - radius, 0), max(z + low - top, 0)))
    return best


def run(over, stock, tools, operations, read=None, **options):
    """`read`: called with the stock and the move after every straight rapid
    descent, which leaves the stock as it was."""
    moves, statuses = [], set()
    with Simulation(
        stock=stock,
        tools=tools,
        operations=operations,
        revision="1",
        initial_position_mm=(0, 0, HIGH),
        verification=camlib.StreamChecks(stock_contact=camlib.StockContactOptions()),
        rapid_descent_clearance_mm=over,
        **options,
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, Update):
                moves.append(update.motion)
                if read is not None and update.motion["kind"] == "rapid" and straight_down(update.motion):
                    read(sim.state, update.motion)
            elif isinstance(update, VerificationUpdate):
                statuses.add(update.status)
        heights = bytes(memoryview(sim.state.heights).cast("B"))
    return moves, statuses, heights


def straight_down(m):
    a, b = m["curve"]["start"], m["curve"]["end"]
    return m["curve"]["kind"] == "line" and a[:2] == b[:2] and b[2] < a[2]


class RapidDescentTest(unittest.TestCase):
    def check(self, stock, tools, operations, over=1.0):
        """Run with and without the option, and give for the last operation
        the length fed straight down in either."""
        slow, _, before = run(None, stock, tools, operations)
        near = []
        by_id = {t.id: t for t in tools}
        fast, statuses, after = run(
            over,
            stock,
            tools,
            operations,
            lambda state, m: near.append(nearest(state, by_id[m["tool"]], m["curve"]["end"])),
        )
        # No nearer than asked for, and not much further either.
        self.assertGreaterEqual(min(near), over - 1e-3)
        self.assertLess(min(near), over + 2)
        self.assertEqual(statuses, {"clear"})
        self.assertEqual(before, after, "the stock left")
        self.assertEqual([m["id"] for m in fast], list(range(1, len(fast) + 1)))
        rest = iter(fast)
        changed = 0
        for m in slow:
            f = next(rest)
            if f["curve"] == m["curve"]:
                if f["kind"] != m["kind"]:
                    self.assertEqual((m["kind"], f["kind"]), ("plunge", "rapid"))
                    self.assertTrue(straight_down(m))
                    changed += 1
                continue
            # A plunge in two on its line: a rapid, and the feed as planned.
            g = next(rest)
            changed += 1
            self.assertEqual((m["kind"], f["kind"], g["kind"]), ("plunge", "rapid", "plunge"))
            self.assertTrue(straight_down(m) and straight_down(f) and straight_down(g))
            self.assertEqual(f["curve"]["start"], m["curve"]["start"])
            self.assertEqual(g["curve"]["start"], f["curve"]["end"])
            self.assertEqual(g["curve"]["end"], m["curve"]["end"])
            self.assertEqual((f["feed_mm_min"], g["feed_mm_min"]), (None, m["feed_mm_min"]))
        self.assertIsNone(next(rest, None))
        self.assertGreater(changed, 0)
        name = operations[-1]["id"] if isinstance(operations[-1], dict) else operations[-1].id

        def fed(moves):
            return [
                m["curve"]["start"][2] - m["curve"]["end"][2]
                for m in moves
                if m["operation"] == name and m["kind"] == "plunge" and straight_down(m)
            ]

        return fed(slow), fed(fast)

    def test_over_a_cleared_floor_the_plunge_starts_at_the_floor(self):
        t = tool()
        part = square(20, 12, 40, 28, name="part")
        path = camlib.TracePath((10, 10), (camlib.TraceLine((50, 10)), camlib.TraceLine((50, 30))))
        cases = {
            "pocket": camlib.Pocket("work", t, part, LOW, 3, 1, 2.5, HIGH, **FED),
            "contour": camlib.Contour("work", t, part, 3, 1, HIGH, **FED),
            "trace": camlib.Trace("work", t, (path,), LOW, 3, 1, HIGH, **FED),
            "v-carve": camlib.VCarve("work", vbit(), square(20, 12, 40, 16), LOW, HIGH, **FED),
        }
        for name, op in cases.items():
            with self.subTest(name):
                slow, fast = self.check(STOCK, (t, op.tool) if op.tool.id != t.id else (t,), (cleared(), op))
                self.assertGreaterEqual(max(slow), HIGH - LOW)
                # From 1 mm over the floor, for the second level too: its own
                # groove's walls stand beside it.
                self.assertLessEqual(max(fast), 1 + 2 + 0.01)

    def test_every_planner_with_a_straight_entry_comes_down_fast(self):
        t = tool()
        config = roof().parallel_job()
        surface = config["operations"][0]
        surface = surface if isinstance(surface, dict) else surface.to_dict()
        ball = config["tools"][0]
        walls = camlib.Waterline("walls", ball, config["operations"][0].surface, 0, 7.5, 4.5, 1, HIGH, **FED)
        facing = camlib.Facing("work", t, 9, 1, 3, HIGH, **FED)
        cases = {
            "facing": (STOCK, (t,), facing),
            "facing round a clamp": (
                STOCK,
                (t,),
                dict(
                    limited(facing, camlib.Limits(avoid=(camlib.AvoidArea(square(25, 25, 35, 35, name="clamp"), 12),))),
                    mode="zigzag",
                ),
            ),
            "adaptive": (
                STOCK,
                (t,),
                camlib.AdaptivePocket("work", t, square(10, 10, 40, 40), TOP, 7, 1.5, 1.5, HIGH, **FED),
            ),
            "chamfer": (
                STOCK,
                (BEVEL,),
                camlib.Chamfer("work", BEVEL, square(20, 12, 40, 28, name="part"), TOP, 0.5, HIGH, **FED),
            ),
            "parallel": (config["stock"], (ball,), dict(surface, clearance_z_mm=HIGH)),
            "waterline": (config["stock"], (ball,), walls),
        }
        for name, op in patterns(ball, config["operations"][0].surface).items():
            cases[name] = (roughed_roof_stock(), (ball,), replace(op, clearance_z_mm=HIGH))
        for name, (stock, tools, op) in cases.items():
            with self.subTest(name):
                slow, fast = self.check(stock, tools, (op,))
                self.assertGreater(max(slow), HIGH - TOP)
                self.assertLess(sum(fast), 0.6 * sum(slow))

    def test_flats_and_edge_breaks_come_down_fast(self):
        import test_deburr
        import test_flat
        from camlib.cadquery import deburr_levels, export_surface_mesh

        surface = export_surface_mesh(test_flat.part(), source=dict(model="stepped", revision="1"))
        mill = camlib.ToolAssembly(
            "mill4",
            camlib.EndMill("em4", diameter=4, flute_length=20, overall_length=50),
            30,
            60,
            (camlib.HolderSection(30, 60, 4, 4),),
        )
        flat = camlib.Flat("work", mill, surface, 0, 1.5, HIGH, **FED)
        solid = test_deburr.part()
        deburr = camlib.Deburr(
            "work",
            test_deburr.C90,
            export_surface_mesh(solid, max_error_mm=0.001),
            deburr_levels(solid, source=dict(model="pocketed", revision="1")),
            0.5,
            HIGH,
            tip_clearance_mm=0.3,
            **FED,
        )
        block = camlib.StockSpec((-4, -4, 0), (44, 34, 10), CELL)
        for name, stock, op in (("flat", test_flat.roughed(), flat), ("deburr", block, deburr)):
            with self.subTest(name):
                slow, fast = self.check(stock, (op.tool,), (op,))
                self.assertLess(sum(fast), 0.6 * sum(slow))

    def test_a_leaning_tool_goes_in_fast_along_its_axis(self):
        config = twisted_setup(approach_mm=15)
        moves = {}
        for over in (None, 1.0):
            moves[over], statuses, _ = run(over, config["stock"], config["tools"], config["operations"])
            self.assertEqual(statuses, {"clear"})
        slow, fast = moves[None], moves[1.0]
        at = next(i for i, m in enumerate(slow) if m["kind"] == "plunge")
        self.assertEqual(slow[:at], fast[:at])
        rapid, fed = fast[at : at + 2]
        self.assertEqual((rapid["kind"], fed["kind"]), ("rapid", "plunge"))
        self.assertEqual(rapid["curve"]["end"], fed["curve"]["start"])
        self.assertEqual(fed["curve"]["end"], slow[at]["curve"]["end"])
        self.assertEqual([m["curve"] for m in fast[at + 2 :]], [m["curve"] for m in slow[at + 1 :]])
        self.assertEqual([m["id"] for m in fast], list(range(1, len(fast) + 1)))
        way = math.dist(rapid["curve"]["start"], rapid["curve"]["end"])
        self.assertGreater(way, 8)
        # Along the tool, and still short of its end by the clearance and a cell.
        axis = rapid["axis"]["start"]
        a, b = rapid["curve"]["start"], rapid["curve"]["end"]
        for k in range(3):
            self.assertAlmostEqual((a[k] - b[k]) / way, axis[k], places=6)
        self.assertGreaterEqual(math.dist(fed["curve"]["start"], fed["curve"]["end"]), 1.25 - 1e-9)

    def test_beside_the_strip_that_stands_the_rapid_stops_over_it(self):
        t = tool()
        # The holder (radius 8) is over the strip (y > 50) and the cutter over
        # the floor. Its end is 35 up the tool: it clears the strip. The
        # cutter 1.5 mm off the strip's face comes down to the floor, one 0.5
        # mm off it, nearer than the clearance, only to the strip's top.
        for y, low in ((45.5, LOW), (46.5, TOP)):
            path = camlib.TracePath((10, y), (camlib.TraceLine((50, y)),))
            op = camlib.Trace("work", t, (path,), LOW, 4, 1, HIGH, **FED)
            moves, statuses, _ = run(1.0, STOCK, (t,), (cleared(), op))
            self.assertEqual(statuses, {"clear"})
            ends = [
                m["curve"]["end"][2]
                for m in moves
                if m["operation"] == "work" and m["kind"] == "rapid" and straight_down(m)
            ]
            self.assertAlmostEqual(min(ends), low + 1, places=2)

    def test_a_job_hands_it_to_its_runs(self):
        t = tool()
        setup = camlib.Setup(
            "top",
            stock=STOCK,
            tools=(t,),
            operations=(camlib.OperationNode(cleared(), sources=()),),
            initial_position_mm=(0, 0, HIGH),
        )

        def config(setup):
            return camlib.Job("descents", "1", (setup,)).compile().setup("top").config

        self.assertNotIn("rapid_descent_clearance_mm", config(setup))
        lowest = {}
        for over in (None, 2):
            with camlib.Job("descents", "1", (replace(setup, rapid_descent_clearance_mm=over),)).regenerate() as made:
                moves = [u.update.motion for u in made if isinstance(u.update, Update)]
            lowest[over] = min(
                (m["curve"]["end"][2] for m in moves if m["kind"] == "rapid" and straight_down(m)), default=HIGH
            )
        self.assertEqual(lowest[None], HIGH)
        self.assertLess(lowest[2], TOP + 2.1)
        self.assertEqual(config(replace(setup, rapid_descent_clearance_mm=2))["rapid_descent_clearance_mm"], 2)

    def test_operations_that_state_how_they_enter_keep_their_feed(self):
        import test_thermal
        import test_thread_milling

        # A torch comes down from its pierce with the beam on.
        job = test_thermal.job()
        made = []
        for over in (None, 1.0):
            setup = replace(job.setups[0], rapid_descent_clearance_mm=over)
            with replace(job, setups=(setup,)).regenerate() as r:
                made.append([u.update.motion for u in r if isinstance(u.update, Update)])
        self.assertTrue(any(m["kind"] == "plunge" for m in made[0]))
        self.assertEqual(*made)
        mill, threader = test_thread_milling.tools()
        bore = camlib.Bore(
            "bore",
            mill,
            ((10, 12),),
            12,
            4,
            2,
            12,
            entry_feed_mm_min=150,
            retract_feed_mm_min=600,
            **{k: v for k, v in FED.items() if k != "plunge_mm_min"},
        )
        thread = test_thread_milling.thread(threader, top_z_mm=9.5, bottom_z_mm=5)
        block = camlib.StockSpec((0, 0, 0), (40, 24, 10), 0.1)
        slow, fast = (run(over, block, (mill, threader), (bore, thread))[0] for over in (None, 1.0))
        self.assertTrue(any(straight_down(m) and m["kind"] == "plunge" for m in slow))
        self.assertEqual(slow, fast)

    def test_a_swivelled_head_that_may_leave_its_line_feeds_down(self):
        # The head leans 45 degrees, so down along the tool moves X and Z. Each
        # at its own rate would take the cutter off its line, beside the walls
        # of the pocket it goes into. Set up by hand to stand upright there,
        # the same cut is entered at rapid.
        import test_five_axis_job as five
        import test_indexed_job as indexed

        s = math.sqrt(0.5)
        t = indexed.MILL
        path = camlib.TracePath((13.4, -3), (camlib.TraceLine((13.4, 3)),))
        work = camlib.Trace("work", t, (path,), 2, 1, 1, HIGH, **FED)
        clear = camlib.Pocket("clear", t, square(9, -8, 19.3, 8), 20 * s, 2, 3, 1.5, HIGH, **FED)
        lowest = {}
        for head in (dict(rotary=five.leaning_head("work", None), index_position_mm=(0, 0, 400)), {}):
            setup = camlib.Setup(
                "lean",
                stock=None,
                tools=(t,),
                operations=tuple(camlib.OperationNode(op, sources=()) for op in (clear, work)),
                initial_position_mm=(0, 13, HIGH),
                frame=camlib.WorkFrame((20, 0, 20), (s, 0, -s), (0, 1, 0), (s, 0, s)),
                verification=indexed.CHECKS,
                rapid_descent_clearance_mm=1.0,
                **head,
            )
            with camlib.Job("bar", "1", (setup,), stock=indexed.BAR).regenerate() as made:
                moves = [u.update.motion for u in made if isinstance(u.update, Update)]
            lowest[bool(head)] = min(
                (m["curve"]["end"][2] for m in moves if m["kind"] == "rapid" and straight_down(m)), default=HIGH
            )
        self.assertEqual(lowest[True], HIGH)
        self.assertAlmostEqual(lowest[False], 3, places=1)

    def test_a_split_entry_is_one_entry_in_the_report(self):
        t = tool()
        op = camlib.Pocket(
            "work", t, square(-8, -8, 68, 50), TOP, 0, 2.5, 3, HIGH, entry=camlib.StockEdgeEntry(), **FED
        )
        reports, counts = [], []
        for over in (None, 1.0):
            count = 0
            with Simulation(
                stock=STOCK,
                tools=(t,),
                operations=(op,),
                revision="1",
                initial_position_mm=(0, 0, HIGH),
                rapid_descent_clearance_mm=over,
            ) as sim:
                for update in sim.run_operations():
                    if isinstance(update, OperationUpdate) and update.report:
                        report = update.report
                    count += isinstance(update, Update)
            counts.append(count)
            reports.append(report["stock_edge_entries"])
        self.assertGreater(counts[1], counts[0])
        self.assertGreater(reports[0], 0)
        self.assertEqual(*reports)

    def test_a_clearance_that_is_none_is_refused(self):
        for over in (0, -1, 2000, math.nan):
            with self.subTest(over), self.assertRaises((SimulationError, ValueError)):
                run(over, STOCK, (tool(),), (cleared(),))
        from camlib.simulation import simulation_manifest

        with self.assertRaisesRegex(ValueError, "not for a lathe"):
            simulation_manifest(
                STOCK, (), revision="1", initial_position_mm=(0, 0, 0), turning={}, rapid_descent_clearance_mm=1
            )


if __name__ == "__main__":
    unittest.main()
