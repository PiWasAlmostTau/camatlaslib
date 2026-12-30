"""Adaptive clearing through a neck barely wider than the cutter: ramped down along, not slotted at the full depth.

A made-up block with two square rooms joined by a neck.
"""

import math
import unittest

import camlib
import numpy as np
from camlib.simulation import OperationUpdate, Simulation, StockMesh, Update
from test_finishing_gaps import faces

TOP, FLOOR, NECK, WIDE = 30.0, 10.0, 11.0, 10.0
STEP = 2.0  # The declared radial width of a pass.
CELL = 0.25


def rooms(half=10, neck=NECK, solid=False):
    """Two rooms 24 x 32 mm down to 10, and between them a neck twice `half` long, in a block 40 x 30.

    `solid`: the rooms are not there, only the neck.
    """
    xs, ys = (-half - 40, -half - 24, -half, half, half + 24, half + 40), (-20, -16, -neck / 2, neck / 2, 16, 20)
    low = {(2, 2)} if solid else {(i, j) for i in (1, 3) for j in (1, 2, 3)} | {(2, 2)}
    return block(xs, ys, low)


def block(xs, ys, low):
    """A block over the lines `xs` and `ys`, down to 10 in the fields `low` between them."""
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


def places(curve):
    """Tool tips along a line, an arc or a helix, about a cell apart."""
    a, b = np.array(curve["start"]), np.array(curve["end"])
    if curve["kind"] == "line":
        n = max(1, math.ceil(math.dist(a, b) / CELL))
        return a + np.linspace(0, 1, n + 1)[:, None] * (b - a)
    centre, sweep = np.array(curve["center"][:2]), curve["sweep_rad"]
    out = a[:2] - centre
    n = max(1, math.ceil(math.hypot(*out) * abs(sweep) / CELL))
    turned = math.atan2(out[1], out[0]) + np.linspace(0, sweep, n + 1)
    level = centre + math.hypot(*out) * np.stack([np.cos(turned), np.sin(turned)], 1)
    return np.column_stack([level, np.linspace(a[2], b[2], n + 1)])


class Loads:
    """What the cutter takes over each stretch of its way, mm3 for each mm: its own height grid, not camlib's stock."""

    def __init__(self, half, opened=lambda x, y: False):
        self.x = np.arange(-half - 40, half + 40, CELL) + CELL / 2
        self.y = np.arange(-20, 20, CELL) + CELL / 2
        self.top = np.where(opened(self.x[:, None], self.y[None, :]), FLOOR, TOP) + np.zeros((len(self.x), len(self.y)))

    def cut(self, tip):
        i, j = (slice(*np.searchsorted(axis, (at - 5, at + 5))) for axis, at in ((self.x, tip[0]), (self.y, tip[1])))
        near = (self.x[i, None] - tip[0]) ** 2 + (self.y[None, j] - tip[1]) ** 2 <= 25
        over = np.where(near, np.maximum(self.top[i, j] - tip[2], 0), 0)
        self.top[i, j] -= over
        return over.sum() * CELL * CELL

    def along(self, curve):
        """For each mm of `curve` (for all of it, where it is shorter): where it ends, and what it takes."""
        tips = places(curve)
        taken = [self.cut(tip) for tip in tips]
        step = math.dist(tips[0], tips[1])
        n = max(1, round(1 / step)) if step else 1
        # What the cutter meets at the very start is the move before's.
        return [(tips[k], sum(taken[max(1, k - n + 1) : k + 1]) / (n * step or 1)) for k in range(1, len(tips))]


def rough(half=10, neck=NECK, blank=None, cell=0.5, opened=lambda x, y: False, angle=3, stepdown_mm=20, **options):
    """What each stretch of the path takes (kind, tool tip, mm3 for each mm), the layers' reports and the stock left."""
    cutter = camlib.EndMill("e10", diameter=WIDE, flute_length=40, overall_length=100, shank_diameter=WIDE)
    tool = camlib.ToolAssembly("d10", cutter, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
    operation = camlib.Roughing(
        "rough",
        tool,
        rooms(half, neck),
        top_z_mm=TOP,
        floor_z_mm=FLOOR,
        stepdown_mm=stepdown_mm,
        clearance_z_mm=50,
        clearing=camlib.AdaptiveClearing(STEP),
        entry=camlib.StockEdgeEntry(helix=camlib.HelicalEntry(angle_deg=angle)),
        feed_mm_min=1000,
        plunge_mm_min=300,
        spindle_rpm=4000,
        tool_number=1,
        length_register=1,
        coolant="flood",
        **options,
    )
    loads, found, fronts = Loads(half, opened), [], []
    with Simulation(
        stock=camlib.DexelStockSpec((-half - 40, -20, 0), (half + 40, 20, TOP), cell, blank=blank),
        tools=(tool,),
        operations=(operation,),
        revision="made-up",
        initial_position_mm=(0, 0, 80),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, OperationUpdate) and update.stage == "end":
                fronts = [layer["clearing"] for layer in update.report["layers"]]
            if isinstance(update, Update):
                kind, curve = update.motion["kind"], update.motion["curve"]
                found += [(kind, tip, taken) for tip, taken in loads.along(curve)]
        left = sim.state.volume()["remaining_upper_mm3"]
    return found, fronts, left


def through(found, half, neck=NECK):
    """The stretches in the neck and on the ways into it, clear of the rooms' corners."""
    return [load for _, (x, y, _), load in found if abs(x) < half + 5.2 and abs(y) < neck / 2 + 0.2]


def ramps(fronts):
    """The length of the ramps into slots, mm."""
    return sum(front.get("confined_ramp_mm", 0) for front in fronts)


class SlotRampTests(unittest.TestCase):
    def test_a_neck_is_ramped_down_along(self):
        """And so is the arc into it, which takes the cutter's whole width only where it ends."""
        found, fronts, left = rough()
        self.assertGreater(ramps(fronts), 0)
        # Slotted at once it would be the cutter's width by 20 mm deep: 200.
        self.assertLess(max(through(found, 10)), 1.5 * STEP * 20)
        for (_, before, _), (kind, tip, _) in zip(found, found[1:]):
            if kind == "lead" and tip[2] < before[2] and max(abs(before[0]), abs(tip[0])) < 10:
                along = math.dist(before[:2], tip[:2])
                self.assertLessEqual(before[2] - tip[2], along * math.tan(math.radians(3)) + 1e-6)
        # All of it is cut: the part is left, and what the stock's cells do not settle.
        part = 100 * 40 * 30 - 20 * (2 * 24 * 32 + 20 * NECK)
        self.assertLess(left - part, 2700)

    def test_a_leg_over_a_long_neck_goes_down_no_more_than_a_pass_takes(self):
        """At 3 degrees one leg along 160 mm would go down 8 mm, and there and back 16."""
        found, fronts, _ = rough(half=80)
        self.assertGreater(ramps(fronts), 0)
        self.assertLess(max(through(found, 80)), 1.5 * STEP * 20)

    def test_a_neck_shorter_than_the_cutter_is_ramped_too(self):
        """8 mm long: the cutter takes more than half its width over 3.5 mm only, but nearly all of it."""
        found, fronts, _ = rough(half=4)
        self.assertGreater(ramps(fronts), 0)
        self.assertLess(max(through(found, 4)), 1.5 * STEP * 20)

    def test_legs_stay_shallow_with_a_clearance_over_the_stock(self):
        found, fronts, _ = rough(half=30, angle=8, stepdown_mm=2, ramp_clearance_mm=4)
        self.assertGreater(ramps(fronts), 0)
        self.assertLess(max(through(found, 30)), 1.5 * STEP * 2)

    def test_no_ramp_where_the_corner_strokes_take_little(self):
        """A neck 16 mm wide is cleared by passes; what they leave at its corners is no slot."""
        _, fronts, _ = rough(half=20, neck=16)
        self.assertEqual(ramps(fronts), 0)

    def test_no_ramp_along_a_neck_the_blank_has_open(self):
        """A casting: 0.3 mm stands on the neck's walls, nothing in its middle."""
        cast = rooms(half=15, neck=NECK - 0.6, solid=True)
        _, fronts, _ = rough(half=15, blank=StockMesh.from_triangles(cast.triangles))
        self.assertEqual(ramps(fronts), 0)

    def test_the_most_a_stroke_without_a_ramp_takes_is_reported(self):
        """The strokes into the rooms' square corners: more than half the cutter's width, over less than 1 mm."""
        for half in (10, 1.5):
            found, fronts, _ = rough(half=half)
            (front,) = fronts
            kind, tip, load = max(found, key=lambda one: one[2] if one[0] == "lead" and one[1][2] < FLOOR + 0.01 else 0)
            self.assertGreater(load, 2 * STEP * 20)
            # An estimate: the most at one place, not over 1 mm, of whole cells.
            self.assertGreater(front["confined_max_section_mm2"], 0.75 * load)
            self.assertLess(front["confined_max_section_mm2"], 1.75 * load)
            self.assertGreater(front["confined_max_section_width_mm"], WIDE / 2)
            x, y = front["confined_max_section_at_mm"]
            corner = min(math.dist((abs(x), abs(y)), at) for at in ((half + 5, 11), (half + 19, 11)))
            self.assertLess(corner, 2)

    def test_the_load_reported_for_a_layer_is_that_layers_own(self):
        """Cells the layer above has cut in part still have their old top as a bound."""
        found, fronts, _ = rough(stepdown_mm=5)
        self.assertEqual(len(fronts), 4)
        for k, front in enumerate(fronts):
            level = [one[2] for one in found if one[0] == "lead" and abs(one[1][2] - (25 - 5 * k)) < 0.01]
            self.assertGreater(front["confined_max_section_mm2"], 0.75 * max(level))
            self.assertLess(front["confined_max_section_mm2"], 1.75 * max(level))

    def test_the_load_reported_from_coarse_cells_is_not_far_too_low(self):
        found, fronts, _ = rough(half=20, neck=16, cell=2)
        load = max(one[2] for one in found if one[0] == "lead" and one[1][2] < FLOOR + 0.01)
        self.assertGreater(fronts[0]["confined_max_section_mm2"], load / 2)
        self.assertLess(fronts[0]["confined_max_section_mm2"], 2 * load)


if __name__ == "__main__":
    unittest.main()
