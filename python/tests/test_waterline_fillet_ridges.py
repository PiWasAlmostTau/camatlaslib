"""Waterline's ridges in a rounding the ball nearly fills are no higher than elsewhere.

In a trough of radius F the contact of a ball of radius R goes F / (F - R) times as far as the ball does from one level
to the next, and the ridge left between them grows by as much. Levels were spaced as for a flat wall: a trough of
5 mm finished with a ball of 4 mm was left ridges 0.07 mm high at a stepdown that leaves 0.01 mm on a wall.
"""

import math
import unittest

import camlib
from test_finishing_gaps import COMMON, ball, faces, run

RADIUS = 4.0
HALF = 15.0
TOP = 3.0  # The trough's walls stand this far above its rounding.
STEP = 0.55
ACROSS = 0.37  # Y where the ridges are measured.


def trough(radius):
    """A trough along Y with upright walls, in a flat top at Z0; its deepest line is at -TOP - radius."""
    angles = [math.radians(-90 + 5 * k) for k in range(37)]
    line = [(radius * math.sin(a), -TOP - radius * math.cos(a)) for a in angles]
    line = [(-radius, 0.0), *line, (radius, 0.0)]
    out = radius + 12
    long = HALF + 12

    def flat(x0, x1, y0, y1):
        return ((x0, y0, 0), (x1, y0, 0), (x1, y1, 0), (x0, y1, 0))

    return faces(
        *(((x, -HALF, z), (u, -HALF, w), (u, HALF, w), (x, HALF, z)) for (x, z), (u, w) in zip(line, line[1:])),
        flat(-out, -radius, -long, long),
        flat(radius, out, -long, long),
        flat(-radius, radius, -long, -HALF),
        flat(-radius, radius, HALF, long),
    )


def finished(radius):
    """The trough's steep half cut by a ball of 4 mm: the ball's centres where they pass Y `ACROSS`."""
    pass_ = camlib.Waterline(
        "steep",
        ball(RADIUS),
        surface=trough(radius),
        floor_z_mm=-TOP - radius - 2,
        top_z_mm=-1,
        bottom_z_mm=-TOP - radius,
        stepdown_mm=STEP,
        slope_from_deg=45,
        clearance_z_mm=30,
        entry=camlib.RampEntry(3),
        **COMMON,
    )
    low, high = (-radius - 12, -HALF - 12, -TOP - radius - 3), (radius + 12, HALF + 12, 0)
    moves, report, _ = run(pass_, low, high)
    centers = []
    for move in moves:
        a, b = move["curve"]["start"], move["curve"]["end"]
        if move["kind"] == "cut" and (a[1] < ACROSS) != (b[1] < ACROSS):
            t = (ACROSS - a[1]) / (b[1] - a[1])
            centers.append((a[0] + t * (b[0] - a[0]), a[2] + t * (b[2] - a[2]) + RADIUS))
    return centers, report


def highest_ridge(radius, centers):
    """What the ball leaves at most where the rounding is 50 to 85 degrees steep."""
    most = 0.0
    for tenth in range(500, 851):
        a = math.radians(tenth / 10)
        x, z = radius * math.sin(a), -TOP - radius * math.cos(a)
        most = max(most, min(math.hypot(x - u, z - w) for u, w in centers) - RADIUS)
    return most


class WaterlineFilletRidgesTest(unittest.TestCase):
    def test_a_rounding_the_ball_nearly_fills_is_left_no_high_ridges(self):
        # 0.107 and 0.070 mm before.
        for radius in (4.5, 5.0):
            with self.subTest(radius=radius):
                centers, report = finished(radius)
                self.assertGreater(report.get("scallop_levels", 0), 0)
                self.assertLess(highest_ridge(radius, centers), 0.05)

    def test_a_wide_rounding_gets_no_more_levels(self):
        centers, report = finished(12.0)
        self.assertEqual(report.get("scallop_levels", 0), 0)
        self.assertLess(highest_ridge(12.0, centers), 0.06)


if __name__ == "__main__":
    unittest.main()
