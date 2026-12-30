"""Roughing that stops at each flat floor on its way back up (floors_mm). A made-up stair with one sloped riser."""

import unittest
from dataclasses import replace

import camlib
from camlib.simulation import Simulation, SimulationError, Update, checked_length
from test_finishing_gaps import faces

TOP, UPPER, LOWER = 30.0, 17.0, 6.0


def stair():
    """Top at 30 up to x = 0, down at 45 degrees to a floor at 17, upright to a floor at 6."""
    y0, y1 = -20, 20
    # Upright slabs: from x, to x, their heights there, and a point of the next slab's edge on the last one's.
    slabs = (
        (-20, 0, TOP, TOP, ()),
        (0, 13, TOP, UPPER, ()),
        (13, 30, UPPER, UPPER, (LOWER,)),
        (30, 50, LOWER, LOWER, ()),
    )
    quads = []
    for a, b, h, k, between in slabs:
        quads.append(((a, y0, h), (b, y0, k), (b, y1, k), (a, y1, h)))
        quads.append(((a, y1, 0), (b, y1, 0), (b, y0, 0), (a, y0, 0)))
        for y, turn in ((y0, 1), (y1, -1)):
            edge = [(b, y, z) for z in (0, *between, k)]
            quads.append((edge[0], edge[1], (a, y, h), (a, y, 0))[::turn])
            quads.extend((low, high, (a, y, h), (a, y, h))[::turn] for low, high in zip(edge[1:], edge[2:]))
    quads.append(((-20, y1, 0), (-20, y0, 0), (-20, y0, TOP), (-20, y1, TOP)))
    quads.append(((30, y0, LOWER), (30, y1, LOWER), (30, y1, UPPER), (30, y0, UPPER)))
    quads.append(((50, y0, 0), (50, y1, 0), (50, y1, LOWER), (50, y0, LOWER)))
    return faces(*quads)


def tower():
    """A post on a ledge on a base: boxes, one on the other."""
    quads = []
    for half, low, high in ((25, 0, LOWER), (15, LOWER, UPPER), (6, UPPER, TOP)):
        foot = [(x * half, y * half, low) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        top = [(x, y, high) for x, y, _ in foot]
        quads += [tuple(top), tuple(reversed(foot))]
        quads += [(foot[k], foot[(k + 1) % 4], top[(k + 1) % 4], top[k]) for k in range(4)]
    return faces(*quads)


CUTTER = camlib.EndMill("e10", diameter=10, flute_length=40, overall_length=100, shank_diameter=10)
TOOL = camlib.ToolAssembly("d10", CUTTER, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
ROUGH = camlib.Roughing(
    "rough",
    TOOL,
    stair(),
    top_z_mm=TOP,
    floor_z_mm=LOWER,
    stepdown_mm=24,
    stepup_mm=5,
    clearance_z_mm=50,
    clearing=camlib.AdaptiveClearing(2),
    radial_allowance_mm=0.3,
    bottom_allowance_mm=0.2,
    entry=camlib.StockEdgeEntry(),
    feed_mm_min=1000,
    plunge_mm_min=300,
    spindle_rpm=4000,
    tool_number=1,
    length_register=1,
    coolant="flood",
)


def run(*operations, tool=TOOL):
    """The heights cut (mm of path each), and how high stock stands over the upper floor."""
    cut = {}
    with Simulation(
        stock=camlib.DexelStockSpec((-30, -30, 0), (60, 30, TOP), 1),
        tools=(tool,),
        operations=operations,
        revision="made-up",
        initial_position_mm=(0, 0, 80),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, Update) and update.motion["kind"] == "cut":
                z = round(update.motion["curve"]["end"][2], 2)
                cut[z] = cut.get(z, 0) + checked_length(update.motion["curve"])
        stock = sim.state.volume()["remaining_upper_mm3"]
    return cut, stock


class RoughingFloorTests(unittest.TestCase):
    def test_one_run_stops_at_every_floor(self):
        upper = replace(ROUGH, id="upper", floor_z_mm=UPPER, stepdown_mm=13)
        each, left = run(upper, ROUGH)
        once, left_once = run(replace(ROUGH, floors_mm=(UPPER,)))
        without, left_without = run(ROUGH)
        self.assertIn(17.2, once)
        self.assertNotIn(17.2, without)
        # As much is cut as by a run for each floor, but for a step or two more
        # that those make on the slope, in much less path.
        self.assertLess(left_once - left, 300)
        self.assertGreater(left_without - left_once, 2000)
        self.assertLess(sum(once.values()), 0.6 * sum(each.values()))

    def test_floors_without_step_ups_and_by_offset(self):
        for clearing in (camlib.AdaptiveClearing(2), camlib.OffsetClearing(4)):
            cut, _ = run(replace(ROUGH, stepup_mm=None, clearing=clearing, floors_mm=[UPPER, TOP, LOWER]))
            self.assertEqual(sorted(z for z, length in cut.items() if length > 50), [6.2, 17.2])

    def test_a_shank_as_wide_as_the_cutter_reaches_a_floor(self):
        # The post is higher than the flutes are long: its walls are followed
        # on the paths of the layers above, or the shank is not shown clear.
        cutter = camlib.EndMill("short", diameter=10, flute_length=12, overall_length=100, shank_diameter=10)
        tool = camlib.ToolAssembly("d10", cutter, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
        for clearing in (camlib.AdaptiveClearing(2), camlib.OffsetClearing(4), camlib.RasterClearing(4)):
            common = replace(ROUGH, tool=tool, target=tower(), stepdown_mm=12, stepup_mm=None, clearing=clearing)
            _, left = run(replace(common, id="upper", floor_z_mm=UPPER), common, tool=tool)
            cut, left_once = run(replace(common, floors_mm=(UPPER,)), tool=tool)
            self.assertIn(17.2, cut)
            self.assertAlmostEqual(left_once, left, delta=5)

    def test_a_floor_outside_the_operation_is_refused(self):
        for height in (LOWER - 1, TOP + 1, float("nan")):
            with self.assertRaisesRegex((SimulationError, ValueError), "floors_mm|finite|JSON"):
                run(replace(ROUGH, floors_mm=(height,)))
        self.assertNotIn("floors_mm", ROUGH.to_dict())


if __name__ == "__main__":
    unittest.main()
