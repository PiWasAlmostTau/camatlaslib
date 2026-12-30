"""Adaptive clearing through a neck barely wider than the cutter: ramped down along, not slotted at the full depth.

A made-up block with two square rooms joined by a neck.
"""

import math
import unittest

import camlib
from camlib.simulation import OperationUpdate, Simulation, StockMesh, Update, checked_length
from test_finishing_gaps import faces

TOP, FLOOR, NECK, WIDE = 30.0, 10.0, 11.0, 10.0


def rooms(half=10, neck=NECK, solid=False):
    """Two rooms 24 mm square down to 10, and between them a neck twice `half` long, in a block 40 x 30.

    `solid`: the rooms are not there, only the neck.
    """
    xs, ys = (-half - 40, -half - 24, -half, half, half + 24, half + 40), (-20, -12, -neck / 2, neck / 2, 12, 20)
    low = {(2, 2)} if solid else {(i, j) for i in (1, 3) for j in (1, 2, 3)} | {(2, 2)}
    height = {(i, j): FLOOR if (i, j) in low else TOP for i in range(5) for j in range(5)}
    quads = []
    for (i, j), h in height.items():
        a, b, c, d = xs[i], xs[i + 1], ys[j], ys[j + 1]
        quads.append(((a, c, h), (b, c, h), (b, d, h), (a, d, h)))
        quads.append(((a, d, 0), (b, d, 0), (b, c, 0), (a, c, 0)))
        sides = (((a, c), (b, c), (i, j - 1)), ((b, c), (b, d), (i + 1, j)))
        sides += (((b, d), (a, d), (i, j + 1)), ((a, d), (a, c), (i - 1, j)))
        for p, q, beside in sides:
            for low_z, high_z in ((0.0, FLOOR), (FLOOR, TOP)):
                if height.get(beside, 0) <= low_z and h >= high_z:
                    quads.append(((*p, low_z), (*q, low_z), (*q, high_z), (*p, high_z)))
    return faces(*quads)


def sections(half=10, neck=NECK, blank=None, angle=3, **options):
    """How far each move in the neck goes down, its length and the stock it takes (mm3 for each mm of way).

    And from the report the length of all ramps and the depths of slots cut without one, and the stock left.
    """
    cutter = camlib.EndMill("e10", diameter=WIDE, flute_length=40, overall_length=100, shank_diameter=WIDE)
    tool = camlib.ToolAssembly("d10", cutter, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
    operation = camlib.Roughing(
        "rough",
        tool,
        rooms(half, neck),
        top_z_mm=TOP,
        floor_z_mm=FLOOR,
        stepdown_mm=options.pop("stepdown_mm", 20),
        clearance_z_mm=50,
        clearing=camlib.AdaptiveClearing(2),
        entry=camlib.StockEdgeEntry(helix=camlib.HelicalEntry(angle_deg=angle)),
        feed_mm_min=1000,
        plunge_mm_min=300,
        spindle_rpm=4000,
        tool_number=1,
        length_register=1,
        coolant="flood",
        **options,
    )
    found = []
    with Simulation(
        stock=camlib.DexelStockSpec((-half - 40, -20, 0), (half + 40, 20, TOP), 0.5, blank=blank),
        tools=(tool,),
        operations=(operation,),
        revision="made-up",
        initial_position_mm=(0, 0, 80),
    ) as sim:
        before = None
        for update in sim.run_operations():
            if isinstance(update, OperationUpdate) and update.stage == "end":
                fronts = [layer["clearing"] for layer in update.report["layers"]]
            if not isinstance(update, Update):
                continue
            curve = update.motion["curve"]
            start, end = curve["start"], curve["end"]
            inside = max(abs(start[0]), abs(end[0])) < half + 2 and max(abs(start[1]), abs(end[1])) < neck / 2 - 2
            length = checked_length(curve)
            if inside and update.motion["kind"] in ("cut", "lead") and length > 1:
                after = sim.state.volume()["remaining_upper_mm3"]
                taken = (before - after) / length if before is not None else 0
                found.append((start[2] - end[2], length, taken))
                before = after
            else:
                before = sim.state.volume()["remaining_upper_mm3"]
        left = sim.state.volume()["remaining_upper_mm3"]
    ramps = sum(front.get("confined_ramp_mm", 0) for front in fronts)
    slots = [front["confined_slot_depth_mm"] for front in fronts if front.get("confined_slots")]
    return found, ramps, slots, left


def most(found):
    return max((taken for *_, taken in found), default=0)


class SlotRampTests(unittest.TestCase):
    def test_a_neck_is_ramped_down_along(self):
        found, ramps, _, left = sections()
        self.assertGreater(ramps, 0)
        # Slotted at once it would be the cutter's width by 20 mm deep.
        self.assertLess(most(found), WIDE * 20 / 4)
        for down, length, _ in found:
            self.assertLessEqual(down, length * math.sin(math.radians(3)) + 1e-6)
        # All of it is cut: the part is left, and what the stock's cells do not settle.
        part = 100 * 40 * 30 - 20 * (2 * 24 * 24 + 20 * NECK)
        self.assertLess(left - part, 2300)

    def test_a_leg_over_a_long_neck_goes_down_no_more_than_a_pass_takes(self):
        """At 3 degrees one leg along 160 mm would go down 8 mm, and there and back 16."""
        found, ramps, _, _ = sections(half=80)
        self.assertGreater(ramps, 0)
        self.assertLess(most(found), 1.2 * 2 * 20)

    def test_legs_stay_shallow_with_a_clearance_over_the_stock(self):
        found, ramps, _, _ = sections(half=30, angle=8, stepdown_mm=2, ramp_clearance_mm=4)
        self.assertGreater(ramps, 0)
        self.assertLess(most(found), 1.25 * 2 * 2)

    def test_no_ramp_where_the_corner_strokes_take_little(self):
        """A neck 16 mm wide is cleared by passes; what they leave at its corners is no slot."""
        _, ramps, _, _ = sections(half=20, neck=16)
        self.assertEqual(ramps, 0)

    def test_no_ramp_along_a_neck_the_blank_has_open(self):
        """A casting: 0.3 mm stands on the neck's walls, nothing in its middle."""
        cast = rooms(half=15, neck=NECK - 0.6, solid=True)
        _, ramps, _, _ = sections(half=15, blank=StockMesh.from_triangles(cast.triangles))
        self.assertEqual(ramps, 0)

    def test_a_slot_too_short_for_a_ramp_is_reported(self):
        _, ramps, slots, _ = sections(half=1.5)
        self.assertEqual(ramps, 0)
        self.assertEqual([round(depth, 2) for depth in slots], [20])


if __name__ == "__main__":
    unittest.main()
