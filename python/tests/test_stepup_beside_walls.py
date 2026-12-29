"""Step-up layers beside upright walls that stand askew to the stock's cells. A made-up block, one side sloped."""

import math
import unittest

import camlib
from camlib.simulation import Simulation, Update, checked_length
from test_finishing_gaps import faces

TURN = math.radians(13)
HIGH = 20.0


def turned(x, y, z=0.0):
    return (math.cos(TURN) * x - math.sin(TURN) * y, math.sin(TURN) * x + math.cos(TURN) * y, z)


def block():
    """40 mm square on top, three sides upright, the fourth down at 45 degrees; turned from the stock's cells."""
    top = [turned(x, y, HIGH) for x, y in ((-20, -20), (20, -20), (20, 20), (-20, 20))]
    foot = [turned(x, y) for x, y in ((-20, -20), (40, -20), (40, 20), (-20, 20))]
    sides = ((foot[k], foot[(k + 1) % 4], top[(k + 1) % 4], top[k]) for k in range(4))
    return faces(tuple(top), tuple(reversed(foot)), *sides)


def roughed():
    """Cutting (mm) of the step-up layers beside the upright sides and beside the slope, and the stock left."""
    cutter = camlib.EndMill("e10", diameter=10, flute_length=40, overall_length=100, shank_diameter=10)
    tool = camlib.ToolAssembly("d10", cutter, 60, 120, (camlib.HolderSection(60, 120, 40, 40),))
    operation = camlib.Roughing(
        "rough",
        tool,
        block(),
        top_z_mm=HIGH,
        floor_z_mm=0,
        stepdown_mm=10,
        stepup_mm=2.5,
        clearance_z_mm=50,
        clearing=camlib.AdaptiveClearing(2, path_strategy="engagement_front"),
        radial_allowance_mm=0.3,
        entry=camlib.StockEdgeEntry(),
        feed_mm_min=1000,
        plunge_mm_min=300,
        spindle_rpm=4000,
        tool_number=1,
        length_register=1,
        coolant="flood",
    )
    upright = slope = 0.0
    with Simulation(
        stock=camlib.DexelStockSpec((-40, -40, 0), (60, 40, HIGH), 1),
        tools=(tool,),
        operations=(operation,),
        revision="made-up",
        initial_position_mm=(0, 0, 80),
    ) as sim:
        for update in sim.run_operations():
            if not isinstance(update, Update) or update.motion["kind"] != "cut":
                continue
            curve = update.motion["curve"]
            (x0, y0, _), (x1, y1, z) = curve["start"], curve["end"]
            if min(abs(z), abs(z - 10)) < 0.1:
                continue
            if math.cos(TURN) * (x0 + x1) / 2 + math.sin(TURN) * (y0 + y1) / 2 < 15:
                upright += checked_length(curve)
            else:
                slope += checked_length(curve)
        return upright, slope, sim.state.volume()["remaining_lower_mm3"]


class StepUpBesideWallsTest(unittest.TestCase):
    def test_walls_the_full_layer_cut_are_not_cut_again_a_step_up_higher(self):
        upright, slope, left = roughed()
        # Six step-ups, each 100 mm of upright wall. The way round a corner counts once or twice.
        self.assertLess(upright, 250)
        # The slope is still cut at each: 40 mm wide, and what stands on it is one step-up high.
        self.assertGreater(slope, 6 * 40)
        # The part is 40,000 mm3, 0.3 mm round it 1,000 more, and half a step-up over the slope 1,000.
        self.assertLess(left, 42500)


if __name__ == "__main__":
    unittest.main()
