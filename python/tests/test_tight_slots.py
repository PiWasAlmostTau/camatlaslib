"""Slots the cutter fits by the part as given, too tight for roughing to prove a path in: named in the report.

They were left with only an area in `residual_unresolved_area_mm2` to show for it. A made-up block with two square
rooms, joined by a slot or with one beside them.
"""

import math
import unittest
from dataclasses import replace

import camlib
from camlib.simulation import OperationUpdate, Simulation, StockMesh, Update
from test_finishing_gaps import faces, window
from test_limits import limited
from test_slot_ramps import FLOOR, TOP, WIDE, block, rooms

ERROR = 0.02  # What the mesh says it may be off by.
REASON = "tighter_than_tolerances"


def rough(part, blank=None, limits=None, **options):
    """The tool tips of every move, and the areas each layer names."""
    cutter = camlib.EndMill("e10", diameter=WIDE, flute_length=40, overall_length=100, shank_diameter=WIDE)
    tool = camlib.ToolAssembly("d10", cutter, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
    operation = camlib.Roughing(
        "rough",
        tool,
        part,
        top_z_mm=TOP,
        floor_z_mm=FLOOR,
        clearance_z_mm=50,
        clearing=camlib.AdaptiveClearing(2),
        feed_mm_min=1000,
        plunge_mm_min=300,
        spindle_rpm=4000,
        tool_number=1,
        length_register=1,
        coolant="flood",
        **{"stepdown_mm": 20, **options},
    )
    tips, layers = [], []
    with Simulation(
        stock=camlib.DexelStockSpec((-50, -20, 0), (50, 20, TOP), 0.5, blank=blank),
        tools=(tool,),
        operations=(limited(operation, limits) if limits else operation,),
        revision="made-up",
        initial_position_mm=(0, 0, 80),
    ) as sim:
        for update in sim.run_operations():
            if isinstance(update, OperationUpdate) and update.stage == "end":
                layers = [layer["clearing"].get("unentered_areas", []) for layer in update.report["layers"]]
            if isinstance(update, Update):
                tips.append(update.motion["curve"]["end"])
    return tips, layers


def neck(width, error=ERROR, solid=False):
    return replace(rooms(half=10, neck=width, solid=solid), surface_error_mm=error)


def in_neck(tips):
    return [p for p in tips if abs(p[0]) < 9 and p[2] < TOP]


def round_room_and_slot(facets, width):
    """A round room, its wall in `facets` pieces a little uneven, and a slot 32 mm long right of it."""
    xs, ys = (-50, -44, -12, -6, 34, 50), (-20, -16, -width / 2, width / 2, 16, 20)
    around = block(xs, ys, {(3, 2)}).triangles
    # The square the room is in, without its top: that has the hole.
    kept = [t for t in around if not all(-44 <= x <= -12 and -16 <= y <= 16 and z == TOP for x, y, z in t)]
    wall, edge = [], []
    for k in range(facets):
        turn = 2 * math.pi * k / facets
        x, y, r = math.cos(turn), math.sin(turn), 14 + 0.02 * math.sin(37 * turn)
        wall.append((-28 + r * x, r * y))
        side = 16 / max(abs(x), abs(y))
        edge.append((-28 + side * x, side * y))
    quads = []
    for k in range(facets):
        (a, b), (c, d) = (wall[k - 1], wall[k]), (edge[k], edge[k - 1])
        quads.append(((*a, TOP), (*d, TOP), (*c, TOP), (*b, TOP)))
        quads.append(((*a, FLOOR), (*a, TOP), (*b, TOP), (*b, FLOOR)))
        quads.append(((-28, 0, FLOOR), (-28, 0, FLOOR), (*a, FLOOR), (*b, FLOOR)))
    return camlib.SurfaceMesh((*kept, *faces(*quads).triangles), 0.0)


class TightSlotTests(unittest.TestCase):
    def named(self, areas):
        """One area, the neck: its places are on the neck's middle line, and go along it."""
        self.assertEqual([area["reason"] for area in areas], [REASON])
        (area,) = areas
        self.assertLess(abs(area["at_mm"][0]), 15.5)
        self.assertLess(abs(area["at_mm"][1]), 0.2)
        self.assertLess(area["min_mm"][0], -4)
        self.assertGreater(area["max_mm"][0], 4)
        self.assertGreater(area["needed_mm"], 0)

    def test_a_neck_narrower_than_the_mesh_error_can_prove_is_named(self):
        """0.02 mm of play on each side, all of it the mesh's own error."""
        tips, (areas,) = rough(neck(10.04))
        self.assertEqual(in_neck(tips), [])
        self.named(areas)

    def test_every_layer_names_it(self):
        _, layers = rough(neck(10.04), stepdown_mm=10, stepup_mm=5)
        self.assertEqual(len(layers), 4)
        for areas in layers:
            self.named(areas)

    def test_a_ramp_entry_names_it_too(self):
        _, (areas,) = rough(neck(10.04), entry=camlib.RampEntry(3, min_length_mm=6))
        self.named(areas)

    def test_a_slot_narrowed_by_the_simplified_outline_is_named(self):
        """The outline of a part with many corners is simplified to a quarter of the allowance, inwards."""
        # A room, and right of it a slot on its own.
        ys = (-20, -16, -5.27, 5.27, 16, 20)
        part = block((-50, -34, -10, -4, 36, 50), ys, {(1, 1), (1, 2), (1, 3), (3, 2)})
        tips, (areas,) = rough(part, radial_allowance_mm=0.25)
        self.assertEqual([p for p in tips if p[0] > -4 and p[2] < TOP], [])
        self.assertEqual([area["reason"] for area in areas], [REASON])
        # And as the part is, without it.
        _, (areas,) = rough(part, radial_allowance_mm=0.25, contour_tolerance_mm=0)
        self.assertNotIn(REASON, [area["reason"] for area in areas])

    def test_a_neck_the_cutter_does_not_fit_is_not_named(self):
        for width in (9, 9.9):
            _, (areas,) = rough(neck(width))
            self.assertEqual(areas, [])

    def test_a_slot_too_narrow_for_the_allowance_is_not_named(self):
        """10.38 for a cutter and allowance of 10.5: its simplified outline is known to 0.125, the exact one is asked."""
        ys = (-20, -16, -5.19, 5.19, 16, 20)
        part = block((-50, -34, -10, -4, 36, 50), ys, {(1, 1), (1, 2), (1, 3), (3, 2)})
        for allowance in (0.25, 1):
            _, (areas,) = rough(part, radial_allowance_mm=allowance, contour_tolerance_mm=allowance / 4)
            self.assertEqual(areas, [])

    def test_corners_of_a_cleared_room_are_not_named(self):
        """However far the outline is simplified: what stands there is beside finished cuts."""
        room = {(i, j) for i in (1, 2, 3) for j in (1, 2, 3)}
        part = block((-50, -46, -10, 10, 46, 50), (-20, -16, -5, 5, 16, 20), room)
        _, (areas,) = rough(part, radial_allowance_mm=3, contour_tolerance_mm=3)
        self.assertEqual(areas, [])

    def test_a_slot_beside_a_finely_faceted_wall_is_named_on_every_layer(self):
        """An exact offset of such an outline often cannot be made: the room is measured instead."""
        for facets in (1500, 1800):
            _, layers = rough(round_room_and_slot(facets, 10.52), radial_allowance_mm=0.25, stepdown_mm=5)
            for areas in layers:
                self.assertEqual([area["reason"] for area in areas], [REASON])

    def test_a_containment_too_narrow_for_the_cutter_is_not_named(self):
        """Its sides are no walls of the part: nothing of them is simplified."""
        part = round_room_and_slot(400, 30)
        for width, names in ((10.3, 0), (10.52, 1)):
            limits = window((-46, -18, -10, 18), (-7, -width / 2, 35, width / 2))
            _, (areas,) = rough(part, limits=limits, radial_allowance_mm=0.25)
            self.assertEqual([area["reason"] for area in areas], [REASON] * names)

    def test_a_gap_of_exactly_the_cutter_does_not_fail_the_run(self):
        """The cutter, and 0.00032 mm a side by which its shadow is enclosed: the outline there touches itself."""
        tips, _ = rough(neck(10.00064, error=0))
        self.assertGreater(len(tips), 100)

    def test_a_slot_a_groove_crosses_is_named_once(self):
        """Each layer names it, once, though the groove has parted the stock in it."""
        xs, room = (-50, -40, -2, 2, 40, 50), {(1, 3), (2, 3), (3, 3)}
        for width, error in ((10.04, ERROR), (10.3, 0)):
            ys = (-20, -14, -14 + width, 1, 17, 20)
            slot = replace(block(xs, ys, {(1, 1), (2, 1), (3, 1)} | room), surface_error_mm=error)
            groove = block(xs, ys, {(2, 1)})
            _, (areas,) = rough(slot, blank=StockMesh.from_triangles(groove.triangles))
            self.assertEqual(len(areas), 1, areas)

    def test_a_neck_that_is_cut_is_not_named(self):
        tips, (areas,) = rough(neck(10.04, error=0))
        self.assertNotEqual(in_neck(tips), [])
        self.assertEqual(areas, [])

    def test_a_neck_the_blank_has_open_is_not_named(self):
        blank = StockMesh.from_triangles(neck(10.04, error=0, solid=True).triangles)
        _, (areas,) = rough(neck(10.04), blank=blank)
        self.assertEqual(areas, [])

    def test_a_block_with_only_that_slot_is_named_and_not_refused(self):
        tips, (areas,) = rough(neck(10.04, solid=True))
        self.assertEqual(in_neck(tips), [])
        self.named(areas)
