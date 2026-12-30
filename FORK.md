# This fork

A fork of [stevecad/camlib](https://github.com/stevecad/camlib) (MIT; its licence and notices are kept as they are)
that Pocket Atlas builds from. Bugs met there are fixed here. The Python package and its imports are still `camlib`.

This repository is public. Every test and reproduction in it is a made-up shape. No part, name, size or file from
anywhere else goes in.

## Branches

| Branch | What |
|---|---|
| `main` | the original's `main`, unchanged. Nothing is committed here |
| `atlas` | the original plus our fixes. Atlas pins a commit of this branch |
| `fix/<name>` | one subject, from the original's `main`, so that it can be read, dropped or offered upstream alone |

`atlas` is never force-pushed: a commit Atlas pins must stay reachable.

## Staying current

About once a week, or when the original fixes something Atlas needs:

1. Bring `main` up to the original (`upstream` is stevecad/camlib:
   `git fetch upstream && git push origin upstream/main:main`).
2. Merge `main` into `atlas`. Where the original has fixed one of the bugs below its own way, take theirs and
   delete ours, here and in the list.
3. Run the engine tests, the Python tests and the benchmark comparison (AGENTS.md has the commands).
4. Move Atlas's pin only after Atlas's own tests and test parts pass on the new commit.

A change here follows the original's AGENTS.md: a test that fails without it, no weakened check, no silent fallback.
No issue or pull request is opened on the original unless the fork's owner asks.

## Our changes

The first two are on `fix/steering-grid-standing-stock`, the third on `fix/steering-windows` on top of them, the
fourth on `fix/rapid-descents`, the fifth on `fix/flat-arcs`, the sixth on `fix/contact-proof`,
the seventh on `fix/ring-windows`, the eighth on `fix/bull-nose`,
the ninth on `fix/ramps-in-air`,
the tenth on `fix/swarf-certificate`,
the eleventh on `fix/trace-breakthrough`,
the next six on `fix/finishing-gaps`, the next five on `fix/scallop-links`, the next three on
`fix/waterline-links`, the next five on `fix/scallop-walls`,
the next on `fix/thin-faces`, the next on `fix/waterline-speed`, the next on `fix/one-wall-at-a-time`, the next on `fix/fillet-ridges` and `fix/fillet-planning`, the next on `fix/ring-ramps`, the next on `fix/tilted-rest`, the next on `fix/ring-gaps`, the next on `fix/quiet-proofs`, the next on `fix/stepup-air`, the next on `fix/roughing-floors`, the last on `fix/slot-ramps`:

| What was wrong | What changed |
|---|---|
| adaptive roughing of a small leftover on a large part was refused for memory, or slow | a large steering grid covers only the box of the stock that still stands |
| "this is a planner defect" for a pass round an outside corner | the planner keeps off a corner as far as its own exact check asks |
| the same refusal for memory where the leftovers are spread over the part | each group of leftovers is planned with a small grid of its own, and walls already cut no longer count as leftovers |
| a plunge is fed from a height over the whole block, through air where the stock is gone | `Setup(rapid_descent_clearance_mm=...)`, off by default: a rapid to that far over the stock that still stands |
| "circular motion needs finite center" in adaptive roughing: a corner so slight that the arc round it is kilometres wide | such an arc is made a line |
| adaptive roughing refused with "no proven contact bound" where a curved move runs through solid material | a level arc has at most half the cutter in contact, as a line has, and becomes entry motion at the entry feed |
| rest roughing of a part whose outside was cut from another side goes round the whole part again, and takes minutes or is refused for memory | a pass along a wall looks at the stock's cells too, not only at the cuts along its own axis; a film within the outline's error is no leftover but for that pass; groups of leftovers are planned apart from 4 million grid cells, and from 18 cutter radii; the pass along a wall is no longer dropped where the cutter's centre runs outside the stock |
| `Pocket`, `Contour` and `Facing` took no bull nose | they do, with rows no wider apart than its flat bottom and wall passes no wider than half of it; `Roughing` and `AdaptivePocket` still refuse one |
| `Pocket`'s ramps start at `top_z_mm`, through air where an earlier operation has cut | where that is shorter, a ramp is made on a stretch of the pass where less stands, from there |
| `Swarf` with a bull nose whose flank starts at the wall's foot takes many minutes | where one place of a move and the flank's end at another are as near a wall point, the certificate closes by one place for the whole cell, instead of halving it without end |
| `Trace` refused every tip below the stock's bottom, so an edge there could not be broken | `allow_breakthrough_mm`, 0 by default, as drilling has it |
| `Pencil` leaves gaps of millimetres along a fillet the ball just fits | on a fillet's facets the contact goes over in several small steps, not one: they are taken together over the travel in which one pass leaves about the errors allowed |
| `Pencil` stops short of a containment's edge by an eighth of the ball's radius, or is left out where it runs nearer than that along it | it is judged every 0.1 mm |
| `slope_aware_stepover` heeds walls outside the slope limits: rows nine times as long, or refused | only facets within the limits count |
| `Waterline` in a slot the ball nearly fills comes out in bits, with the wall between them left and a ramp into each; on any wall its passes stop up to a quarter radius short of the containment | its contours are cut at the containment and the avoid areas exactly, not at samples a quarter radius apart |
| `Waterline` refused with "stream motion has invalid attribution" | the two halves of a ramp out and back meet at the same height to the last bit |
| one pass whose ramp has no room refuses the whole operation | a raster's row is tried from its other end; `leave_unentered`, off by default, leaves out a pass no entry reaches and reports it |
| `Scallop` in a containment lifts at the end of nearly every pass: they are offsets of the whole surface's edge, cut off at the containment | they are offsets of what the limits leave, one ring inside the other, joined on the surface; pieces the limits still cut are linked again |
| `Scallop` and `Geodesic` lift to a short pass between two rings and enter it on its own | it is cut out and back from the ring beside it |
| `Scallop` crashes on a ring drawn together to a point, and refuses rings about the origin ("query coordinates must be finite") | such a ring is left out; a length of rounding is 0 |
| a ramp into a bent pass is reached straight across the bend, through an avoid area or standing stock | along the pass |
| `steep_and_shallow` offers rows or a spiral for the shallow part | also `shallow="scallop"` |
| `Waterline` ramps down from the top of the stock again at every level it can't step down to, though the levels above have cut most of the way: the stock's cells beside a wall keep the wall's height | what those passes have cut counts as gone, for the height a ramp starts at, all along the loop, and for what a link may meet |
| `Waterline` lifts and enters anew at every level of a straight wall, depending on where its contour starts: the same contour at two levels is not seen as one stack | a point just inside the contour is asked too |
| `Waterline` with `slope_from_deg` ends a level early in a rounding the ball nearly fills: the contact jumps past steep surface | the level after such a jump over a rounding is cut too |
| `Scallop` leaves 0.2 to 0.4 mm high on steep walls beside a rounding little larger than the ball: rings there are dropped as out of its reach | how far the ball rests from the contact is measured square to the surface, not straight up |
| `Scallop` and `Geodesic` drop rings round a pocket's plane walls without a word: the ball reaches none of their corners, their only vertices | the pass between two such corners is looked at every half radius |
| `Scallop` cuts conventional down a pocket's slopes and climb on its floor | a ring is turned by where on the ball it cuts, which on a slope is uphill of the axis |
| `Scallop` and `Geodesic` inside slope limits run in waves with hooks: the edge of the area is a staircase of whole triangles, and every ring repeats it | the area ends where the surface itself has the limit's slope |
| `steep_and_shallow` with rows leaves up to 0.3 mm in a fillet the ball just fits, unless a pencil pass follows | the pass along the boundary runs there too |
| `Scallop` inside machining limits cuts side to side, with a lift at every pass, instead of in rings: cutting the area out left a triangle of no width, and one had the area refused | such triangles are mended, and the surface stays closed |
| `Waterline` takes up to a hundred times as long on a level with one sharp inside corner: every cell of the level is halved for it, down to the finest | only the cell that cannot be proven is split |
| `Waterline` cuts a pocket's wall, an island in it and the outline round both in turns, entering each again from the top at every level | each wall is cut from top to bottom on its own; a wall an island runs into comes after the island |
| A steep pass ends in scraps of a few millimetres along the foot of a wall and where the slope is about the limit, each with a ramp from the top | a stretch shorter than four ball radii there (within 5 degrees of the limit) is cut on through |
| `Waterline` spaces its levels as for a flat wall in a rounding the ball nearly fills: ridges many times as high as asked | an in-between level there, where the ridge is too high |
| `Scallop` and the other patterns start a ramp above the highest stock under a flat disc of the ball's radius: beside a wall, a radius too high; where the pass climbs further on, as high as it climbs | a ramp starts as far above the pass as stock stands over it, by the cutter's own shape |
| Rest roughing in a tilted setup cuts a slope again that is finished: a face oblique to the solid stock's grid is bounded up to a cell's height over itself, and all of it counts as stock | an estimate of the surface goes with the bounds, and decides what is worth a cut; the bounds alone still prove each move |
| `Scallop` rings along the edge of the allowed area come apart into scraps with a lift each, though they are inside it: a sample was kept only with half a sample's step to spare | where there is less, the way itself is checked; the short pieces of a pass that wavers across a zigzag edge are still left out |
| `Scallop` cuts closing passes under a millimetre on their own, hundredths beside a ring, where the nearest way to them crosses a corner | other places on the rings are tried, and one that near is joined directly |
| `MultiaxisFinish` plans slowly beside walls: each move it is about to halve was first searched for how deep it cuts, and the answer dropped | that is asked only of a move that is not halved again; the path is the same |
| Adaptive `Roughing` goes round walls it has cut again at every step-up, where they stand askew to the axes: the proof that they are clear ran out of work | the proof goes along the path, from one committed cut to the next |
| One `Roughing` steps evenly down, so a part with several flat floors needs one for each, and each goes over the same ground and slopes again | `floors_mm`: a layer of its own on each floor, after the full layer below it. The same change follows a cut round a corner, where the proof above still ran out of work |
| Adaptive clearing slots a neck barely wider than the cutter at the layer's whole depth, as entry motion | it ramps down along the neck first, back and forth at no more than the entry's angle. 0070c962 left the arc into the neck out where it took the whole width only at its end; the commit after 46ada2cb ramps along that too |
| `Roughing` leaves a slot barely wider than the cutter without a word, where the mesh states an error or the outline was simplified: its play is less than those, so the check for such places never looked there | the layer's report names it in `unentered_areas` as `tighter_than_tolerances`; the paths are the same |

## Known and not fixed yet

Worst first, as Atlas meets them:

1. One connected leftover that runs all over a large part (a thick skin left on every wall, stock given only as
   heights) still needs the large grid for a small cutter.
2. Five-axis undercut finishing, and a small cutter with much stock left to clear, take minutes.
3. `Contour`'s ramps and levels start at the block's top, through air where the stock there is already gone, a `Pocket`'s
   ramp into the pass along a wall with a skin on it starts at the level above, and travel between passes stays over the
   whole block.
4. `Roughing` and `AdaptivePocket` take no bull nose. What one cut is not known to later proofs: a pocket or a wall
   deeper than its flutes is refused.
5. `Waterline` judges slope limits every quarter radius along a contour, so it can stop that much short of them.
   Over a wall with much stock left on it, it still lifts and enters each level on its own.
6. `Scallop` can take minutes. A panic was seen once and has not been reproduced.
7. `Pocket` fails to offset some valid outlines.
8. `Trace` lifts to the top between levels in the same place.
9. A `Pocket` open to the stock's edge with a `RampEntry` can be refused with "planner defect: the ramp entry ... does
   not show the path". The original does it too.
10. `Pencil` joins or loses two creases closer together than its samples, unless `sample_mm` is finer. So does the
    original.
11. `Flat` refuses a floor whose surrounding walls come as finely faceted strips ("constructed region failed topology
    validation"): slivers 0.00007 mm long left by its own offsets.
12. `Flat` takes no bull nose, where `Pocket`, `Contour` and `Facing` do.
13. `Scallop` inside limits cuts a ragged strip along the foot of a wall as separate slivers, each with its own lift.
14. Adaptive `Roughing`'s step-ups are refused beside a wall higher than the flutes are long where the shank is as wide as
    the cutter.
15. `Facing` cuts its depth twice where the stock's top is a rounding error more than one `stepdown_mm` over the floor.
16. `Roughing` by offset goes round upright walls again at every step-up.
17. In a stock of solid cells, a pass made deeper than the flutes are long is not recorded beside a wall, where a film
    thinner than the skin may stand over the flutes. A later layer over it then goes round that wall again, in air.
18. A slot shorter than the cutter's radius, or that takes more than half its width over less than 0.4 of it, is still
    cut at the layer's whole depth as a lead. So is one that would need more than 1000 legs, and with a `RampEntry` one
    shorter than its `min_length_mm` or no deeper than one leg goes down along it. The report gives the heaviest such
    stroke: `confined_max_section_mm2`, its width and its place. (They replace `confined_slots` and
    `confined_slot_depth_mm` of 46ada2cb, which counted short strokes into corners as slots.)
19. The last stroke into a square corner takes about three times what a pass does, over less than 1 mm (115 mm3 for each
    mm, where a 2 mm pass 20 mm deep takes 40), and so does the way through a neck 7 mm long for a 10 mm cutter between
    square rooms (122). Both are leads, at the entry's feed.
20. `Roughing` with a `RampEntry` refuses the whole run at the first enclosed area too short to ramp in, so a long slot
    beside a short nick stays uncut. With a helix such an area is listed in `unentered_areas` and the rest is cut.
    (As reported from use, not yet reproduced here.)
21. `Roughing` leaves a slot the cutter fits with less play than the mesh's declared error, and with a radial allowance
    also one the simplified outline narrows, though there the exact outline would let it in. Both are now listed
    (`tighter_than_tolerances`), not cut.
