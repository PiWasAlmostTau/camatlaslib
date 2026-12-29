"""Rest roughing square on to a slope that is finished already, but for a ridge left on it.

The solid stock knows a face oblique to its grid only to within what a cell rises, so in the setup that looks at the
slope square on, the finished face seemed to stand up to a millimetre over itself, and all of it was roughed again."""

import math
import unittest

import camlib
from camlib.simulation import Update, checked_length

FLOOR, LEAVE, HIGH, HALF, WIDE = 20.0, 0.25, 6.0, 40.0, 25.0


def leaning(deg):
    """A setup turned so far about X, then as far about its own Y: square to no axis of the stock."""
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    x, y, z = (c, 0, -s), (s * s, c, s * c), (c * s, -s, c * c)
    return camlib.WorkFrame((0, 0, 0), x, y, z)


def ridged(frame, half_ridge, high=HIGH, floor=FLOOR, cell=0.75):
    """A slab with a ridge across it, in the stock's coordinates."""
    r = half_ridge
    profile = [(-HALF, 0), (-r, 0), (r, 0), (HALF, 0), (HALF, floor), (r, floor), (r, FLOOR + high)]
    profile += [(-r, FLOOR + high), (-r, floor), (-HALF, floor)]
    n = len(profile)
    at = [(x, y, z) for y in (-WIDE, WIDE) for x, z in profile]
    quads = [(k, (k + 1) % n, n + (k + 1) % n, n + k) for k in range(n)]
    for a, b, c, d in ((0, 1, 8, 9), (1, 2, 5, 8), (2, 3, 4, 5), (8, 5, 6, 7)):
        quads += [(d, c, b, a), (n + a, n + b, n + c, n + d)]
    corners = [tuple(sum(p[i] * w[k] for i, w in enumerate((frame.x, frame.y, frame.z))) for k in range(3)) for p in at]
    mesh = camlib.StockMesh(corners, [t for a, b, c, d in quads for t in ((a, c, b), (a, d, c))])
    low, high = ([pick(p[k] for p in corners) for k in range(3)] for pick in (min, max))
    return camlib.DexelStockSpec(low, high, cell_size_mm=cell, blank=mesh)


def rough(frame, half_ridge, **stock):
    """Rough down to the slab: the job's stock before and after, and what was cut and fed over it (mm)."""
    cutter = camlib.EndMill("e8", diameter=8, flute_length=20, overall_length=80, shank_diameter=8)
    tool = camlib.ToolAssembly("d8", cutter, 50, 90, (camlib.HolderSection(50, 90, 12, 12),))
    corners = ((-HALF, -WIDE, FLOOR), (HALF, -WIDE, FLOOR), (HALF, WIDE, FLOOR), (-HALF, WIDE, FLOOR))
    slab = camlib.SurfaceMesh([(corners[0], corners[1], corners[2]), (corners[0], corners[2], corners[3])])
    operation = camlib.Roughing(
        "rest",
        tool,
        slab,
        top_z_mm=FLOOR + HIGH + 2,
        floor_z_mm=FLOOR,
        stepdown_mm=8,
        clearance_z_mm=90,
        clearing=camlib.AdaptiveClearing(1.6, path_strategy="engagement_front"),
        bottom_allowance_mm=LEAVE,
        entry=camlib.StockEdgeEntry(),
        feed_mm_min=800,
        plunge_mm_min=200,
        spindle_rpm=3000,
        tool_number=1,
        length_register=1,
        coolant="flood",
    )
    setup = camlib.Setup(
        "square-on",
        stock=None,
        frame=frame,
        tools=(tool,),
        operations=(camlib.OperationNode(operation, sources=()),),
        initial_position_mm=(-60, -40, 100),
    )
    length = 0
    with camlib.Job("j", "1", (setup,), stock=ridged(frame, half_ridge, **stock)).regenerate(None) as done:
        for event in done:
            if isinstance(event.update, Update) and event.update.motion["kind"] in ("cut", "link", "lead"):
                length += checked_length(event.update.motion["curve"])
    return done.results["square-on"].state.volume(), length


class RestOnAFinishedSlopeTest(unittest.TestCase):
    def test_only_the_ridge_is_cut(self):
        for deg in (30, 45):
            with self.subTest(deg=deg):
                volume, length = rough(leaning(deg), 5)
                # The slab is left, and what the roughing leaves of the ridge's foot; the ridge was 2875 mm3 more.
                left = 2 * HALF * 2 * WIDE * FLOOR + 10 * 2 * WIDE * LEAVE
                self.assertLess(abs((volume["remaining_lower_mm3"] + volume["remaining_upper_mm3"]) / 2 - left), 500)
                # Going over the whole slab took 4200 mm.
                self.assertLess(length, 2500)

    def test_a_ridge_thinner_than_a_stock_cell_is_cut_too(self):
        # No ray of the stock is certain of it, so it counts as standing.
        self.assertGreater(rough(leaning(30), 0.3)[1], 500)

    def test_a_low_rib_over_a_deeper_floor_is_cut(self):
        # Hardly tilted, 0.8 of a cell over the level and with the floor 2.2 mm under it: a ray that meets the rib with
        # part of its cell is certain of the floor only, and halfway between the two is under the level.
        length = rough(leaning(4), 1.2, high=LEAVE + 1.2, floor=FLOOR + LEAVE - 2.2, cell=1.5)[1]
        self.assertGreater(length, 300)


if __name__ == "__main__":
    unittest.main()
