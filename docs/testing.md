# Testing Reference Guide

Required verification and testing procedures for this project. Test code and
assets live in `test/`; the harnesses that drive whole runs live in `tools/`.

All commands assume a Python 3.11+ interpreter with the dependencies from
[../README.md](../README.md) installed. Set `LATTICEGEN2_PYTHON` if the
interpreter you want is not the default `python`.

## Unit testing

Parameter validation, lattice mathematics, the junction template, the interior
shell build, classification, the mesh gates, the connectivity rule, and the STEP
header rewrite.

- Run everything:
  ```
  python -m pytest test -q
  ```
- Run the fast, kernel-free subset (pure maths — CLI, lattice, connectivity,
  STEP header) during iterative development:
  ```
  python -m pytest test/test_cli.py test/test_lattice.py test/test_connect.py test/test_stepmeta.py -q
  ```
- Run one file:
  ```
  python -m pytest test/test_junction.py -q
  ```

| File | Covers | Needs the geometry kernel |
|---|---|---|
| `test_lattice.py` | docs/algorithm.md §2.3's verified identities, including the mutual orthogonality the architecture rests on; index ranges; naming, with values rounded to at most 2 decimals so the longest name adds 64 characters to the stem | no |
| `test_cli.py` | Flags, ranges, the `t < a` cross-constraint, path resolution, preflight checks, the name and path length limits (`check_path_lengths`: one character past each refused, naming the excess and what to shorten). Also print orientation and support: that `--orient` stands on its own, that `--support-thickness` is refused without `--support` and defaults to 1 mm whatever `t` is, the support grid rule (`support_grid`: the finest division whose thinnest member holds the value) against a table, and that a value above `a − t` is refused naming the largest possible — rounded down, so the figure named is itself accepted —, that every change a refusal's fix suggests is accepted on its own and that range fixes name the parameter, range and unit, while a run without `--support` is not refused for it, that the removed `--overhang` is refused by name, the two fixed support angles, and the `-rotx…y…z…` and `-sup<thickness>` name tags | no |
| `test_orient.py` | Print orientation (docs/algorithm.md §14.0). First **the property the missing bypass rests on**: zero angles give *exactly* the identity, and the unrotated lattice frame equals the canonical expressions element for element — there is no identity special case in the pipeline, so this and the golden samples are what guarantee the unrotated lattice. Then the convention (extrinsic X, Y, Z about the bed), the Euler round trip the window's drag depends on including both gimbal poles, §2.3's identities re-asserted about the build direction, and that bounding candidates by surface points drops only nodes that cannot reach the body and keeps the rest in order | no |
| `test_support.py` | Print supports (docs/algorithm.md §14), in three layers. *Detection, against closed forms*: a box's lid and nothing else, a sphere's cap area to 3 %, a keel edge whose two faces are each steep enough, the tip of a hanging cone, and a surface at exactly 60° left out by the strict bar. *The stage's contract and assembly*: a result must be support solids and never a lattice solid; supports ship beside the lattice as separate bodies, the lattice passing through as the same objects, with additive volumes; a support overlapping another support, or the lattice, fails rather than ships. *Whole runs on a small box*: through the real generator, the stages land between `simplify` and `validate`, support bodies are written after a lattice identical to the run without supports, and the summary's lattice and support volumes add up to the output's; with a stand-in generator run in process, it receives the unified lattice, the samples, the orientation and parameters, its slab ships as a body of its own, and the summary's lattice and support volumes add up to the written file's, with face counts retaken on the product. And a run without `--support` never imports the package | yes |
| `test_support_frustum.py` | The support algorithm (docs/algorithm.md §14.3). *The grid*: the division rule against its definition; the lemma the thinnest-member figure rests on (a support node carries a rod on at most one side per axis at `m ≥ 2`, on both at `m = 1`); and a support node less its rods, built with the kernel, whose volume and the chord across its thinnest arm match `cli.support_grid` at `m = 1, 2, 3`. *Both manifold repairs*, against a brute-force search of every 2×2 and 2×2×2 window: a diagonal pair, the rod-corner pattern that broke the cylinder's top support, a corner contact round a rod, and random support nodes with random rods — nothing a fill could resolve is left, and no rod's node is ever filled. *The fine grid*: every fine support node's corners agree with its centre about the lattice, so rods are whole nodes; a staircase's faces all lie on lattice planes and its volume is its nodes'. *Whole supports* in a box chamber with its lattice: valid, manifold, no overlap with any junction, every face on the body or a lattice plane, the gates passed, every ceiling point backed, assembled beside the lattice. *Trims the kernel refuses*: a body whose whole trim is refused is trimmed in halves and joined again, to the same volume, and a piece refused at every size is dropped, named, and its unbacked ceiling points counted | yes |
| `test_support_regions.py` | Ceiling points against closed forms: a box lid refined to the step, well-shaped refinement on the hole-block roof, a sphere cap ending on the exact 60° isocline, a tube's underside within 30° of its bottom, and the chamfered hole-block's 30° facet left out by the strict bar | yes |
| `test_support_voids.py` | Pockets (docs/algorithm.md §14.3 S7) on a cup under a lid: the fill is exactly the cup, a pocket the lattice sealed is left alone, a support sealing nothing fills nothing, a witness the cut disagrees with fails loudly, and the generator's own supports on the cup leave nothing sealed | yes |
| `test_lattice_micro_caps.py` | Sub-micron caps on lattice bodies, removed in `simplify` (docs/algorithm.md §9). A cube's corner — the trihedral a junction presents to a wall — pressed 1e-4 mm into a cylinder's crest is removed, valid, every edge used twice; the local check accepts the repair and names a wrong one; a repair refused by the local check, or by the whole-solid check, keeps the unrepaired solid and reports the cap; serial and pool paths report the same caps | yes |
| `test_lattice_micro_corners.py` | Sub-micron corner facets, the "curve on curve" error (docs/algorithm.md §9): a strut's corner poking out through a curved wall leaves a ~1e-10 mm² facet of the wall in the outer wires of the strut faces. Against `corner-facet-junction.brep`, junction (197, −258, −279) of a user's `TDHX_error_report_test.stp` at `cc=7, t=1.4, --orient 180 0 0`: valid and manifold, 7 mesh edges used once at every rung of the ladder; collapsed to one vertex, valid, every edge used twice, 0 readings, in `simplify` and on support bodies alike. Also the local check naming a wrong repair, a refused repair keeping the facet, a synthetic shaved cube corner, one past the bar left alone, and the round-trip failure naming where the body breaks rather than blaming an input seam gap 50 mm away | yes |
| `test_support_micro_caps.py` | Sub-micron caps on support bodies (docs/algorithm.md §14.3 S6). Against `support-micro-cap.brep`, the support body of `test-cylinder.STEP` at `--orient 140.5 -76.7 103.6 --support` that the STEP round-trip check refused: valid and manifold, 3 mesh edges used once at every rung of the ladder, and after the repair three faces fewer, valid, every edge used twice, and **0** readings. Synthetic: a support node's corner pressed 5e-5 and 2e-4 mm into a cylinder's crest is filled back to the cylinder's own three faces; pressed 0.5 mm it is material and left alone; on the seam, where the hole is part of the outer wire, it is left alone too. Also a cap on the wall's outer wire, now collapsed rather than left, and a **lens** against `support-lens.brep` -- a 2 mm cut of support body 32 of a user's `TDHX_error_report_test.stp`, two descriptions of one edge 3.1e-04 mm apart enclosing a -5.2e-06 mm^2 face, 4 readings at every rung -- collapsed onto one edge; a half-disc, two edges far apart, is left alone | yes |
| `test_support_join.py` | Joining support bodies: face-sharing supports become one body with merged faces, overlapping ones their union, edge-only contacts stay apart, and a fuse that loses volume is redone one at a time or, where it cannot be, kept as it was or fails | yes |
| `test_inputfix.py` | An input vertex placed at the wrong point (docs/algorithm.md §7.5), against `input-defect.step`: that the fixture carries the defect (one edge 13 mm from its vertex, the near roof face meshing to half its area); that the repair splits the edge there, leaving every edge used twice, the body valid, exactly 24,000 mm³ and closed when meshed; that a refused repair leaves the body as built with the vertex's tolerance restored; that no split is planned where no edge runs through the curve's end; that every committed part is returned unchanged, the rehearsal's 0.016 mm gap declined rather than touched; and what the run says in each case: a `note:` the user sees, one warning with both points, or a log line under a tenth of `t` | yes |
| `test_inputfix_cusp.py` | An input face crossing its own boundary at a cusp (docs/algorithm.md §7.5), against `cusp-block.brep`, a 19 x 11 x 15 mm cut of a user's `TDHX_error_report_test.stp` holding both cusps of its face 266: that the fixture carries the defect (two crossings 8.3e-5 mm from their vertex over a 4.2e-9 mm sliver; valid in memory, invalid after a STEP round trip), as does junction (196, −283, −257) trimmed against it; that the repair moves each vertex to the crossing, the body and that junction then valid after a round trip with their volumes unchanged; that a refused repair leaves the body and its tolerances as built. Synthetic cusps with the user's numbers: invalid at the nominal vertex, valid at the crossing; repaired at two overlaps, a line joining two cusps moved twice; circles tangent or apart left alone; a sliver wider than a rounding reported, not moved. Plus a face storing its wire reversed rebuilt as it was, and the `note:` and warning the run prints | yes |
| `test_connect.py` | The junction graph and the floating-body rule's three outcomes | no |
| `test_stepmeta.py` | Quote-aware STEP header editing, including never overwriting a populated `FILE_SCHEMA` | no |
| `test_junction.py` | Cap integrity across the parameter range, the inradius argument behind it, and the exact `N x volume(J)` identity for instanced grids | yes |
| `test_weld.py` | Ring matching, adoption of boundary topology by the instancing index, the every-edge-twice-and-once-each-way proof, and that tiling the boundary sew (docs/specification.md §11) produces the same watertight result as sewing in one call. Also both rungs of the sew's vertex-tolerance repair (docs/algorithm.md §8), against the **real** rehearsal faces rather than synthetic stand-ins — including that neither rung replaces a topology object, which is what makes it safe on an already-proven-watertight shell, and `SpiralTest`'s own fat-tolerance face, where a *fixed* absolute cap disabled rung 2 outright. Also that a boundary layer still short of its expected free edges after the unsplit sew fails in `stitch` rather than in `assemble`, and the two properties the round-2 check rests on: that the batch validity scan behind the repair returns exactly what the per-face predicate does, and that `free_edges` does not count a degenerate edge as a hole | yes |
| `test_boundary.py` | That a junction wholly inside the body is checked by docs/algorithm.md §7.2's detector and kept (its real-junction tests went with `SpiralTest.step`). Also the symmetric interface rule (docs/algorithm.md §7.1): caps are tagged not dropped, an interface needs both sides to present agreeing material, and what `resolve_interfaces` produces never trips `connect`'s invariant. Also pinhole-wire removal (§7) and the two guards on it, tested against the **real** failing junctions in `TD_HX_rehearsal_test.step` rather than synthetic stand-ins — both the `cc=5, t=1` junction the repair was built for and the `cc=12, t=2.5` one whose repair a relative-volume bar wrongly refused (G19) — see the note below | yes |
| `test_classify.py` | Distance primitives, spatial indices, ray parity, node classes, and both mesh gates — including the pole-degeneracy regression from issue #6. Also that the strided parallel sweep (docs/algorithm.md §5.4) returns *identical* classes to the serial one, across a real process boundary — identical rather than equivalent, because stride arithmetic invites off-by-ones that a tolerance would hide | yes |
| `test_main.py` | Exit codes and the "exactly one reason line" rule, before and after the log file opens | yes |
| `test_pipeline.py` | Same-domain unification's fallback ladder — a kernel that refuses to merge must yield a larger file, never a failed run | yes |
| `test_progress.py` | The NDJSON event schema (docs/algorithm.md §10): every event carries exactly the fields it declares, the reader returns `None` on kernel chatter and truncated lines rather than raising, and a dead consumer cannot abandon a run mid-pipeline | no |
| `test_runlog_events.py` | **The guarantee that watching a run does not change it.** The same sequence of writes with and without an emitter produces an identical `.log`; `stage_begin` emits without logging; `substage` rate-limits without ever dropping a stage's final count | no |
| `test_gui.py` | Print orientation and support in the window: the orientation panel is gridded from the start, the two support fields are greyed rather than hidden until the box is ticked, the derived filename and the child's arguments follow, the thickness starts at 1 mm and is always passed with `--support`, a thickness above `a − t` greys out `Start!`, and the red line beneath the fields says what to change — before an input is chosen too, asking for the file last, the lattice-angle warning appears without disabling `Start!`, a drag writes angles into the boxes that reproduce the rotation, the view rests the part on the bed and marks what overhangs at three orientations, and a supported run's bar is laid out over the stages it announced. And the front-end's testable half (specification.md §3.1): the stage weights, the elapsed clock in whole seconds as `0h 00m 00s`, the reduction from an event stream to what the window shows — fed deliberately hostile input — the argv handed to the child, the cancel sentinel, and the **verbose** tick box: that unticked the pane holds only what the child wrote outside the event stream and is hidden when that is empty, that ticking it reveals the run's whole log, and that it stays enabled while a run is in flight. Several tests build widgets in one shared withdrawn Tk root, guarded by `importorskip` | no |
| `test_gui.py`, the bad-geometry viewer | That a place prints exactly the line it replaces, so a warning reads byte for byte as before; that warnings and failures keep their places across a process boundary; a `mark` event read into marks with hostile places dropped; the button appearing on the first mark, during a run, and not for a parameter failure; one viewer, raised again rather than opened twice, gaining a failure's red mark live and forgotten once closed; a failure's face found among the preview faces by box; thinning a preview keeping every face; the camera zooming about the cursor and fitting the part; and, in the viewer itself: the canvas filling the window, the controls described top-left, no print bed, the issue list overlaid at the top right, open by default and folding to its title while the overhang box stays, red and yellow marks, a click opening a detail box bordered in the mark's colour and a click elsewhere closing it, a list pick centring the place, a left click that does not rotate, a left drag that turns the view but not the run's orientation, middle-drag pan, wheel zoom and F to fit, and the overhang tint off by default and blue | no |
| `test_export_truth.py` | What `BRepCheck_Analyzer` structurally cannot ask (docs/algorithm.md §7.3, §9). First **the premise**, pinned against the kernel: a 6.573e-02 mm vertex tolerance does not survive a STEP round trip, and AP214 declares exactly one tolerance per file — if a future OCCT ever carried per-subshape tolerance, that test is what would say so. Then the gate, against `spiral-island-unwritable.brep`, the one body this project has produced that cannot be written: **§8's rung-2 repair makes it `BRepCheck`-valid and it still tessellates into 11 broken edges**, which is the whole case for the check. Plus the control (a box survives), a test that the three disproved proxies stay out of the deciding seat, and — the reason that body stays refused — that the 42.4 micron gap between two of `SpiralTest.step`'s **own** surfaces is where it comes from (docs/algorithm.md §7.4). Plus the degenerate-triangle skip: that a cone's apex and a sphere's poles are not defects, that a cone with its base removed still reports all 63 segments of that hole, that the island carries 0 degenerate triangles so its pins cannot move — and that the gate does **not** refuse `TD_HX_rehearsal_test.step`'s own accepted input, which read 86 non-manifold edges before the skip and 0 after, one per apex of its 54 apex-touching cones (G24). Then **the second pass**, which is what turns a reading into a verdict: that a clean body is never re-measured at all (`refinement is None`, so the cost rides the failing path alone), that every reading is attributed to a face, that the neighbourhood is the core plus one ring, that the island's count *rises* under refinement and is refused — and, the control the whole rule rests on, that a **genuine hole never resolves at any rung**, because refining subdivides its boundary rather than closing it. Plus the oracle: the cut-out neighbourhood must reproduce the whole solid's **per-rung counts**, not merely its verdict; a second attribution through `PolygonOnTriangulation` must agree with the one through interned points; and no way of failing to measure may read as clean. Two of them drive `pipeline._check_export_truth` with a canned reading, because the reporting path around a body the refinement *cleared* is otherwise reachable only through a 93-minute run | yes |
| `test_verify_geometry.py` | The one part of the harness whose failure mode is a plausible number rather than an exception: `material_outside`'s per-solid cut, the contradiction against a boolean-free containment check, and that a face lying *on* the input surface is a tie rather than a protrusion. Also the final-print check's three detectors, each with a true positive in free space and the same solid rooted on a floor, the lattice, another support or a tilted wall that trims it, a saddle whose edges all rise and is not a tip, a point where two empty octants of a sewn staircase touch, and the line between near and free. The only test file that reaches into `tools/` — see the note below | yes |

## E2E verification

```
python tools/e2e.py
```

Runs every scenario in [specification.md](specification.md) §6.1 as a subprocess
and applies every applicable §6.2 check. Scenarios are independent — one failing
scenario does not prevent the others from running — and the exit code reflects the
run as a whole. `--only smoke-fast,invalid-input` restricts the set.

`rehearsal-support` is **opt-in**: it is about five hours with its checks, so a plain
`python tools/e2e.py` leaves it out and it runs only when named with `--only`.
`--keep <dir>` writes a run's output, log and (on failure) temp folder into a
folder of your choosing instead of a temporary one, which is what makes a
failure of a run that long worth having.

Each generated run writes its own `<output-stem>.log` containing the required run
data (parameters, start time, duration, run characteristics, peak memory). Save
it for analysis and attach it to the pull request.

To drive a single scenario by hand:

```
python src/main.py -i test/80mm-test-ball.step -cc 20 -t 4 -o /tmp/smoke.step -v
```

### What the harness checks

| Check | How |
|---|---|
| Exit code and one human-readable reason line | subprocess return code and stderr |
| STEP written and non-empty | filesystem |
| Parses back successfully | `STEPControl_Reader` round trip |
| **Exact B-rep validity** | `BRepCheck_Analyzer` on every solid |
| **Export fidelity, reported not gated** | `vg.curve_on_surface` re-reads the written STEP and measures, per edge/face pair, the exact pcurve-to-3D-curve distance (`GeomLib_CheckCurveOnSurface`). Printed as a `[NOTE]`, never as a pass or fail: three quantities of this kind were tried as bars and two false-positive on sound rehearsal solids (docs/algorithm.md §9). What decides is the manifold check above, which is the same question asked directly |
| Closed manifold | every mesh edge used by exactly 2 triangles, each solid welded on its own — support bodies share faces with the lattice and each other |
| No self-intersections | `triangles_properly_cross` — plane-straddle pre-check, then edge piercing — between triangles of one solid. Support bodies share faces with the lattice by design and their tessellations cross where both meet a curved ceiling; overlap between bodies is asked exactly by `vg.supports_disjoint` |
| No material outside the input body | boolean cut of output against input **per solid**, volume ≈ 0; a non-zero remainder is contradicted against a boolean-free containment check and reported as unmeasured if the two disagree (see below). Where that fallback cannot clear a point either, it is contradicted **again** by its exact distance to the body (`BRepExtrema`, no tolerance, no boolean) — the classifier returns OUT for points lying exactly on the boundary, which a trimmed lattice's faces all do, and the tolerance sweep stops at 2e-03 mm so a 1e-09 mm tie and a 1 mm protrusion read identically there. Measured on `spiral-stress`: 37 points the sweep could not clear, 6.3e-08 mm from the input at worst, against protrusions of 0.239–0.771 mm when §7.2's repair was missing |
| Bounding box within input + (cc+t) | direct comparison |
| Runtime budget | wall clock: 10 min for `smoke-fast` and `dense-lattice`, 20 min for `smoke-verified` |
| Golden-sample match | symmetric-difference volume both ways, tolerance `t³` |
| **Every inner overhang is supported** (with `--support`) | `vg.overhang_coverage` samples the input's surface overhanging more than 60° afresh, moves each a hair into the body and asks the written file's own tessellation whether that point is inside it. Independent of how supports were placed or built. A miss on the mesh is re-asked of the exact solid a hair deeper, a point on its boundary counting |
| **No support exceeds the limit** (with `--support`) | `vg.self_supporting` — every facet of the written file that is neither on the input's own surface nor a lattice strut face must be inside the lattice rod angle, 54.74° |
| **Support stages in place** (with `--support`) | `stage overhang`, `stage support` and `stage pockets` appear in the log, in that order, between `simplify` and `validate`. A run whose body has no overhang at its orientation prints a note, and the support checks above report `SKIP`; one whose lattice backs every overhang prints another, and only the checks of the support bodies are skipped |
| **The final print hangs nowhere** (with `--support`) | `vg.final_print_overhangs`: the input's side is `overhang_coverage`'s bare samples, broken down into faces, keels and tips; the supports' side samples every support body afresh with copies of the pipeline's own three detectors (`support/overhang.py`), turned from the void to the material — faces facing down past the rod angle, convex edges running flatter than it, and vertices lower than everything attached to them — edges *and faces* rising from them, since a staircase saddle has every edge rising and is not a tip, and no material within 0.02 mm below them in any direction, since where two empty octants of a staircase touch at a point one B-rep vertex there sees only rising edges and faces. A sample within `ROOT_TOL` (2e-3 mm, exact) of the input's wall, the lattice or another support is rooted there and passes; one within `NEAR_TOL` (0.05 mm, coverage's sliver bar) is counted as near and passes; one farther would be printed onto powder. The lattice is not analysed. Found 143 free tips on the ball and the cylinder on 2026-11-05, nodes the fine-grid manifold repair filled under rods; the support grid now runs through the rod axes and there are none (docs/algorithm.md §14.3 S4) |
| **Support bodies** (with `--support`) | `vg.supports_disjoint`: no support overlaps the lattice or another support, exactly, one boolean per pair whose boxes touch. `vg.supports_on_strut_planes`: a support face resting on a strut lies on its plane within 1e-6 mm. And the manifold check above, welded per solid, holds every support body to edges used by exactly two faces |
| **Watching a run does not change it** | the `progress-stream` scenario runs `smoke-fast` twice, with and without `--progress-stream`, and requires an identical `.step` and an identical `.log` |
| **Warnings and failures reach the bad-geometry viewer** | `bad-geometry-warning` and `bad-geometry-failure` run the two parts `tools/make_bad_geometry_parts.py` writes: every warning a yellow `mark`, the failure a red one just before `result`, each place a line of its message with the same figures, the failure's face found in the preview helper's own mesh, and the window's reduction showing the button. The first also runs without the stream and compares `.log` and `.step`. `invalid-input` checks a parameter refusal marks nothing |

The `progress-stream` scenario is the gate the whole front-end rests on, and it
is cheap enough to run every time because it doubles a seven-second scenario
rather than adding a new class of cost. It earns its place because the event
emission is not confined to a corner: it reaches into `RunLog.line` and into
`WorkerPool.run`'s dispatch loop, which every parallel stage goes through. Two
runs and a byte comparison is the only thing that can hold "additive" as a claim
about that. Its log comparison masks the four quantities that legitimately vary
between any two runs — clock times, elapsed times, measured memory and the run's
own directory — which leaves every count and every geometric figure under test.

**A crossing found at the default deflection is re-asked at an eighth of it
before it is believed.** Where a strut ends on a curved wall, the wall patch is
meshed by chords that sag below the true surface while the strut's own lateral
triangles end on it, so at a coarse deflection the two can cross without
sharing a vertex. Measured on the 80 mm ball at `cc=20, t=4` with the lattice
rotated (`oriented-lattice`): 3 crossing pairs at the default 0.4 mm, and 0 at
0.1, 0.02 and 0.005 mm, on a solid `BRepCheck_Analyzer` calls valid. The
unrotated ball never showed it only because no strut happens to end there.
Geometry that really intersects itself does so at every deflection.

The self-intersection check's plane-straddle pre-check is load-bearing, not
decoration: without it, two separate solids merely *touching* along a coincident
face report hundreds of false crossings purely because their independent
triangulations are not vertex-aligned. Measured on two boxes sharing one exact
face with zero volume overlap: 344 false positives without the pre-check, 0 with
it.

The material-outside check has a similar story and a sharper edge to it. A
lattice trimmed from a body has a large share of its faces lying *exactly on*
that body's surface, which is the classic ill-conditioned input for a boolean —
and at 43,530 faces the cut duly mis-classified, reporting the **entire** solid
as outside. It did not decline: `IsDone`, `HasModified` and `HasGenerated` were
all true and it returned 43,672 faces where 43,530 went in, so a test for "the
result came back unchanged" would not have caught it. What catches it is that a
trustworthy answer here is *exactly* zero, so any remainder is contradicted
against `surface_points_outside` — an exact solid classification of the solid's
own tessellation vertices, no boolean involved. Disagreement means unmeasured,
never a pass. The same output measures exactly 0 mm³ on eight of its nine solids
and, on the ninth, 1 of 55,513 surface points outside at 1e-06 mm and none at
1e-05 mm — so nothing was actually wrong with the geometry; the check simply
could not say so.

**`SpiralTest.step` was removed on 2026-10-30, with its `spiral-stress`
scenario and the unit tests that read it.** It was the only committed part whose
dominant component tiled and the only scenario exercising §7.2 — the
intersection that returns its own operand, the local-block re-trim, and a
junction dropped for containment — so **§7.2 now has no automated coverage**
beyond the box-only unit test that a junction wholly inside is checked and kept,
and 	est/fillet-seam-block.brep (	est/test_boundary_fillet_seam.py), a cut of a
user's part on which the exact trim and the local block both leave material
outside and the fuzzy rung trims it exactly.
`TD_HX_rehearsal_test.step` at `cc=5, t=1` re-trims 35 junctions per
half-strut, but it is far too slow to be a scenario. The measurements made on
`SpiralTest` stay in docs/algorithm.md as the record they are.
`test/spiral-island-unwritable.brep`, cut from an older version of that part,
stays: it is the STEP round-trip check's one body that cannot be written, and reads
no `SpiralTest.step`.

Two things follow for anyone extending this file. A boolean-based check needs a
scale at which it is known to work, and `dense-lattice`'s 15,966 faces is not
evidence about 43,530. And a check whose failure mode is a *plausible number*
rather than an exception is worse than one that raises: the harness reported a
354,733 mm³ violation with total confidence.

That second point is why `test/test_verify_geometry.py` exists at all, and it is
the only test file that imports from `tools/`. The rest of the harness is tested
by running it — a broken `manifold_check` shows up as a failed scenario — but a
`material_outside` that quietly reports the wrong number cannot be caught by
reading a passing run's output, so the contradiction logic is pinned directly.
It uses boxes rather than the real part: "contained", "sticking out" and "flush
with the boundary" are known there by construction, and the real part is covered
by this harness and by specification.md §11.

**The supported rehearsal of 2026-10-31 found two more of this kind**, both
failing a sound file:

* a cut came back at **−1.5e-03 mm³** for a 151 mm³ support body, 0 of 273 of
  whose surface points lie outside. "Exactly zero" was tested one-sidedly, so
  the negative remainder was believed and its absolute value failed the run;
  it now goes to the containment check like any other non-zero remainder
  (`test_a_negative_cut_remainder_is_not_believed`).
* `self_supporting` exempted a facet as "on the input's surface" by its
  centre's distance to the input's *mesh*, within three deflections. On that
  part OCCT's real sag is several times the deflection asked for, and a support
  face lying on a countersink's 60° cone read 0.097 mm off it: 1.57 mm² past
  the limit, worst 60.00°. A facet that misses the mesh test is now asked again
  at its exact point on its own face, against the input exactly, to
  `CONTAINMENT_TOL`; on that file the over-limit area is 0.

### A small part for what only the rehearsal can show

`test/support-gaps.step` and `test/support-clipped-*.step` exist because the
rehearsal takes five hours to say that a ceiling is bare. Between them they hold
all three ways that happened, and `support-gaps` and `support-clipped` run in
about a minute: use them first for anything touching S1, the anchors or the
support grid. `tools/make_support_gaps_part.py` writes them, against the lattice
at `cc=10, t=1.5` and `cc=7, t=1.4` respectively, so a change to either has to
keep the scenarios' "present" checks green. The clipped parts are cut from the
rehearsal part rather than drawn: 120 placements of an idealised cone never
produced the grazing contact they hold.

`test/input-defect.step` is the same idea for a defect in the *input*: a block
whose roof carries the contradiction of a user's file, written by
`tools/make_input_defect_part.py`. Its `input-defect` scenario judges the output
against the block as the file means it, which the same tool writes, because the
defective file's own roof meshes to half its area and sampling it would test half
the ceiling.

The generator's own `support_ceiling_points_uncovered` is a report and **not** the
check. It read 0 on `support-gaps` while 48 samples were bare, because the
question it asked was the wrong one, and it asks only its own ceiling points,
which a sliver can fall between. Ask the written file, as `overhang_coverage` does.

### Testing against real geometry, not a reproduction of it

`test_boundary.py`'s pinhole-wire tests load `test/TD_HX_rehearsal_test.step`
and trim two named junctions from it, rather than constructing a small synthetic
case the way the rest of the suite does. That is deliberate, and it is worth
knowing why before "simplifying" it.

The defect those tests pin was misdiagnosed for two days as a *small edge*, and
the fix built for that diagnosis was validated by a synthetic reproduction which
matched the real symptom's scale to four significant figures — a genuine,
non-degenerate ~3e-06 mm edge produced by a real boolean — swept a tolerance,
measured drift across 25 configurations, and passed. It was repairing ordinary
two-owner small edges. The real defect is a one-owner *pinhole wire* bounding no
area, which OCCT's small-edge machinery cannot see at all
(`tools/prototypes/RESULTS.md` G10).

The second junction, at `cc=12, t=2.5`, is there for the opposite reason: not a
defect the repair missed, but a valid repair a *guard* refused. Its wire is
shorter than either of the first junction's and it shifts the volume OCCT
reports seven orders further (G19), which is exactly the kind of thing no
synthetic case would have suggested was possible.

`test_weld.py`'s `self-intersecting-wire-fat-vertex.brep` is the third instance
of the same policy, and the clearest. It is one 0.0053 mm² face lifted straight
out of a failed `SpiralTest.step` run, and the only thing distinguishing it
from the two rehearsal faces beside it is a number: the shared vertex OCCT
recorded at **6.573e-02 mm**, sixteen times the fixed cap rung 2 used to carry,
where the rehearsal's are 8.7e-04 to 1.5e-03 mm. The repair logic was correct
and unchanged; only the bound was wrong, and no amount of testing against the
rehearsal's faces could have shown that, because a bound is only exercised by
input that reaches it.

`test/spiral-island-unwritable.brep` is the fourth, and the one whose diagnosis
took the longest. It is 36 faces and 4.1629 mm³ lifted out of a `SpiralTest.step`
run after `simplify`, and it is committed because *three* plausible measurements
of it are wrong: a fault count says it is clean, its worst face scores better
than the sound body beside it, and the share of its surface that is loosely
described condemns two sound rehearsal solids alongside it. Only tessellating
the exported body separates it, and only on the real geometry — nothing
synthetic reproduces a pcurve that regenerates 2.118e-02 mm away from its own 3D
curve on a face of 0.05 mm².

So where the geometry that actually fails is committed to the repo, test against
it. A synthetic case proves the code does what you think; only the real one
proves it does what the part needs. The cost here is about 2 s.

### Golden samples

`test/80mm-test-ball-cc20t4-golden-sample.step` and
`test/test-cylinder-cc10t1.5-golden-sample.step` are reviewed baselines,
committed after manual verification of the geometry they contain. Both are
reproduced by the current implementation with a symmetric-difference volume of
0 mm³.

Two more pin print supports:
`test/80mm-test-ball-cc10t1.5-rotx35y20z-110-sup1-golden-sample.step`
(`support-tilted`) and `test/test-cylinder-cc10t1.5-rotx0y-90z0-sup1-golden-sample.step`
(`support-cylinder`). Each is that scenario's output of the 2026-11-10 e2e run,
committed on the user's decision with every §6.2 check passing: one support body
of 4,481 mm³ on the ball and three of 11,487 mm³ on the cylinder, every overhang
sample backed, no overlap, nothing hanging over powder. Their exact comparison
is the costliest in the harness: 404 s and 888 s measured, adding about 22
minutes to a full e2e run. `rehearsal-support`
still has none: its output is about 820 MB, past GitHub's 100 MB file limit, so its comparison
stays `SKIP`.

Regenerating one is a review decision, not a routine step: a golden sample only
has value while somebody has actually looked at it. If you do replace one,
confirm the volume-based comparison against the *existing* sample first — that
is what distinguishes a change in how the geometry is described from a change in
the geometry itself.

Both are compared with `golden_sample_volume_diff`, which cuts candidate and
golden against each other both ways and takes the larger remainder. That
comparison is a general boolean between two complete lattices, so it is slow at
lattice scale: seconds for the ball, **306 s** for the cylinder. The harness
gives it a generous budget (`GOLDEN_EXACT_BUDGET_S`) and only falls back to a
sampled equivalence check if it is exceeded — the fallback is labelled as
weaker wherever it is reported, and never turns an unmeasured result into a
pass.

A mismatch is a stop-the-line result: **never adjust a tolerance to make it
pass**, and do not assume the generator is at fault either. Investigate, and
escalate to the user for manual verification.

To compare two files directly:

```python
import sys; sys.path.insert(0, "tools")
import verify_geometry as vg
vg.golden_sample_volume_diff("candidate.step", "test/80mm-test-ball-cc20t4-golden-sample.step")
```

## Performance work

Every run writes `<output-stem>.log` with a header, one line per pipeline stage
with its wall-clock duration, template and mesh statistics, classification counts,
boundary-trim progress, the aggregate floating-body line, and the end-of-run
summary including peak memory. To iterate:

1. Run with `-v`, or just read the `.log` afterwards — it is always written in
   full regardless of `-v`.
2. Compare per-stage timings across runs to find the current bottleneck.
3. Cross-reference [algorithm.md](algorithm.md) §12 for the lever that affects
   that stage.
4. Re-run and compare the same stage.

For reference, the committed parts on a 6-core / 32 GB workstation:

| Scenario | Total | Dominant stages |
|---|---|---|
| 80 mm ball, `cc=20 t=4` | ~6 s | boundary trim, export |
| test cylinder, `cc=10 t=1.5` | ~40 s | simplify, boundary trim, stitch |
| `TD_HX_rehearsal_test`, `cc=5 t=1` | **91 min, 18.65 GB peak, 2.15 GB written** — 14 solids, 584,114 faces (specification.md §11) | validate (35 m 05 s, 95 % of it the STEP round-trip check), boundary trim, simplify, stitch |
| `TD_HX_rehearsal_test`, `cc=7 t=1.4` | **~20 min, 8.76 GB peak, 990 MB written** — 33 solids, 280,612 faces. The cheapest real part for anything touching `validate` | validate (11 m 24 s), boundary trim, simplify |

**The rehearsal row is not comparable with the others, and not with its own
past figures.** It is a single run rather than a controlled pair, and most of
what separates it from the ~52 min this part used to take is one stage:
`validate` carries the unbounded STEP round-trip check, **2,003 s of its 2,105 s**
(docs/algorithm.md §9). Read it as the current cost of the whole part, not as a
performance measurement. **Prefer a controlled pair run back to back on the same
machine** for any performance claim here — the standard this file holds itself
to, because untouched stages have swung 25-36 % between sessions on machine load
alone.

**The part ships, and what used to be refused there is worth knowing before
touching that gate.** Of the 26 readings its dominant body once carried, 3 were
real duplicate material at a declined cap (#34), 9 plus a collapsed key were the
counter miscounting a cone apex (#36), and the remaining **13** are sound faces
the gate's own 0.05 mm mesh does not fully cover — 51 %, 69 % and 87 % on three
`BRepCheck`-valid faces (G24). The gate now re-measures those over a
neighbourhood of the faces carrying them and clears the body only on an exact
zero; on this part that reads `0.01:8 0.002:4 0.0005:4 0.0001:0 -- resolved`,
which is G24's whole-solid sweep reproduced by the cheap route.

**Use `cc=7, t=1.4` as the inner loop, not `cc=5, t=1`.** It is the same part,
exercises the same gates, and takes ~20 minutes against ~91. It is also the only
committed case that exercises the unification degrade (docs/specification.md
§11): its dominant body is valid at 279,358 faces, unification returns an
invalid one at 193,721, and the run keeps the un-unified solid and says so.

**Cheaper still, for the STEP round-trip check specifically**, are the committed
fixtures — `spiral-island-unwritable.brep` (refused, 13 → 17) and a cone with
its base disk removed (a genuine hole, 63 → 71 → 158, never resolved). Both run
in `test_export_truth.py` in seconds, and between them they pin both directions
of the rule. `g24_residual_coverage.py --extract` remains the way to cut a
neighbourhood out of a production body by hand; do not `--sweep` an extract, as
it is open and its own cut boundary dominates.

The cylinder's ~45 s → ~40 s since comes from two changes, measured together as
a controlled pair on `dense-lattice` (**50.30 s → 40.50 s, −19.5 %**, output
byte-identical outside the header timestamp):

| Stage | before | after | |
|---|---|---|---|
| **classify** | 10.70 s | **4.08 s** | −61.9 % — the strided parallel sweep, §5.4 |
| **validate** | 5.49 s | **2.11 s** | −61.6 % — OCCT's own parallel flag, on the master, §9 |
| boundary | 8.10 s | 7.08 s | −12.6 % — a side effect: the pool is now built before `classify`, so `boundary` no longer pays worker spawn |
| everything else | | | +1.8 % to +7.1 % |

The untouched stages drifting up ~4–7 % rather than the ~1 % an ideal pair
shows is worth naming rather than glossing: it is thermal, the two runs being
seconds apart. It does not threaten the reading, since the two changed stages
moved an order of magnitude further and in the opposite direction — but a
smaller claim than −62 % would not survive that much drift, which is the reason
to run the pair on an otherwise idle machine.

**A stage measured in a clean window and a whole-run total are not the same kind
of claim**, and the rehearsal's history is the worked example. Runs of it have
measured 55.3, 51.7 and 56.8 minutes; the slowest was competing with another
process from `stitch` onward, and its `boundary` reproduced a known slow band
(889 s at **4.28 cores**, against 14 m 51 s at **4.22 cores** on untouched
code). Per-stage figures from windows that were clean are usable and are quoted
in [profiling-reports.md](profiling-reports.md) — whole-run totals from the same
runs are not.

The last row is the scale rehearsal, the largest part this project measures
against and the one that currently produces no output — it is refused at
the STEP round-trip check (specification.md §10). Its per-stage history, and the honest
result for each of the parallelism paths tried on it, are in
[specification.md](specification.md) §11.

**`stitch` grew from 1 m 13 s to 11 m 18 s between those two profiles, and
almost all of it is the price of a correct result rather than new overhead.**
The 08-15 figure was measured on a run whose round-2 seam-only split was
silently producing a broken shell (118,760 open edges — docs/specification.md
§11). With the free-edge check that catches that in place, this part's one
tiled component fails it and is redone with a **full unsplit sew**, which the
run reports as `stitch_repaired_components: 1` — exactly the documented
fallback cost in docs/algorithm.md §8, "at the cost of the saving only for the
repaired components". So the honest comparison is against the untiled round 2,
not against 1 m 13 s. The per-face `BRepCheck_Analyzer` scan that
`occ.fix_vertex_tolerances` (§8) added is the small remainder: measured at
0.215 ms on real trimmed boundary faces, or **~1.1 min** across this part's
301,505 of them.

**`stitch` now reports its own per-phase timings**, so this is measured rather
than apportioned. On the 2026-08-17 re-run:

    round1 49.1s   split 3.0s   round2 15.1s   repair 651.2s
    retolerance 44.6s   rings 6.7s

The repair is **85 %** of the stage. Two things follow, and the second is the
one worth carrying:

* The retolerance scan is 44.6 s — the easy half, worth ~1.2 % of the run.
  **Done, 2026-08-18: 44.1 s → 22.6 s in a controlled pair** (docs/algorithm.md
  §8). What bit was not the predicate change §11 warns about but *when* the
  predicate is evaluated — repairs widen shared tolerances, so scanning every
  face before repairing anything counts the neighbours a repair fixes for free
  as unrepaired. See specification.md §11: the first explanation fitted the
  symptom and was wrong, and shipping it is what disproved it.
* **Running the unsplit sew speculatively alongside the seam-only one, so the
  discarded attempt leaves the critical path, recovers at most 15.1 s.** That
  proposal was worth building only while the discarded attempt was assumed
  expensive. It is not. The 651 s means making the seam-only split correct on
  heavily trimmed geometry — and **that is now disproved rather than merely
  hard** (G21): the sewn subset has to grow until no edge straddles it, which is
  the whole tile, at the unsplit sew's own cost. `stitch`'s repair is the price
  of a correct shell on this part, not an unfixed inefficiency.
* **That last conclusion was wrong (G26, 2026-11-09).** The split failed
  because round 2 sent the component to a worker: the seam faces came back from
  the `.brep` as new objects, and every edge they shared with the carried faces
  was duplicated. Sewn in the master, the same split gives exactly the expected
  count. A split component's round 2 now stays in the master
  (docs/algorithm.md §8). The 651 s should go with it, but that is not yet
  re-measured on this part.

The general lesson is one this file keeps re-learning: a stage timer that lumps
six phases together tells you the stage is slow and nothing about which proposal
would help. These timers cost nothing and retired a proposal on their first run.

What is worth knowing before doing performance work on this project at all, now
that the paths 1–4 chapter is closed:

* **The `stitch` stage is no longer a top-3 cost.** Round 2's seam-only split
  (only sew the faces round 1 left with a free edge, carry the rest through
  unchanged) plus dispatching it across the shared pool took it from 8 m 57 s
  to **1 m 13.5 s** — this single change is 95 % of the run's total
  improvement (73.1 → 47.1 min).
* **`simplify` is the largest stage and both obvious levers are now
  disproved.** It cannot be spread *below* the body: unified tiles reassemble
  by shared topology only while they stay in one process, so dispatching them to
  worker processes duplicates every seam edge (G15), while threads keep identity
  perfectly and deliver 1.04x on six of them because OCP holds the GIL for the
  whole call (G17, which retains 3.7 % of Python throughput during it). The two
  transports fix and break exactly opposite things, and there is no third. It
  also cannot
  usefully be fed *less*: restricting its face merge to the region that can
  still merge was exact (byte-identical output, 46 % less input at rehearsal
  scale) and no faster, because a correct restriction skips exactly the faces
  the kernel would have returned unchanged — the cheap ones — and keeps the ones
  that merge. Elasticity ~0.3, against 0.98 for a generic subset of the same
  size (G16), so the selection is what defeats it and no implementation can do
  better. Both are written up in docs/specification.md §11. **Do not propose a
  new way to parallelise or restrict this call without reading them first.**
* **Parallelising `simplify` across the pool is correct but was not a
  wall-clock win on this part.** It still measures at 0.99 cores in
  `profile_report.py` — this part's 14 solids are one dominant body plus 13
  small scraps, so there is nothing to spread across workers, and the added
  `.brep` round trip cost a few percent (+8 %) rather than saving anything.
  Correct behaviour on a part with more evenly sized components; not this one.
  See specification.md §11 for the full account of why this was kept anyway.
* **`validate` no longer uses the worker pool at all, and this is the one
  distinction worth carrying away from that chapter.** Per-*body* dispatch
  failed for `simplify` and `validate` alike, for the same reason. Going
  *below* the body is where they part company: `simplify` must hand back
  geometry, so its tiles must reassemble by shared topology and G15's file
  boundary destroys that; `validate` hands back a boolean, so nothing
  reassembles. G18 then found `BRepCheck_Analyzer` has a `theIsParallel` flag
  of its own — OCCT's native threads, which G17's GIL result does not bind —
  worth **1.60×** with the verdict unchanged on all four committed invalid
  faces. It runs on the master because `--cores` cannot absorb `W` processes ×
  `W` threads, which also deletes a 464 MB round trip. Controlled pair on
  `dense-lattice`: **5.49 s → 2.11 s**. The rule this leaves behind: before
  reaching for the process pool, ask whether the stage returns geometry or a
  number, and whether the kernel call already has a parallel flag.
* **`boundary` was for a long time the only stage that used more than one
  core** — parallel by construction, not by that chapter's changes. `classify`
  now joins it (docs/algorithm.md §5.4): it is pure NumPy, every node is decided
  independently, and it measured 10.33 s → 3.39 s on `dense-lattice` (3.05× on
  six cores) for a bit-identical classification. It is worth knowing *why* that
  one was easy where the rest were not — nothing OCCT crosses its process
  boundary, so neither the GIL result (G7, G17) nor the tile-identity result
  (G15) has anything to attach to. Treat that as the test to apply to any new
  candidate stage before reaching for a pool.
* **The round-trip re-import stage is gone.** It cost 22 m 29 s on
  2026-08-14 — the single most expensive stage in that run — to re-establish
  in-process what `tools/e2e.py` already checks in dev/CI on every committed
  scenario (see the check table above). Removed by deliberate decision, not
  cheapened; docs/algorithm.md §9 has the reasoning in full.

Note that the `simplify` stage (same-domain unification, docs/algorithm.md §9)
has a *negative* net cost even setting parallelisation aside: it takes ~8 s at
`dense-lattice` scale but halves the face count, which takes more than that
back out of `export`. Removing it would make the run slower as well as the
output twice as large.

### Profiling a run

Wall-clock per stage comes from the `.log`. For CPU, memory and I/O over time,
wrap the run:

```
python tools/profile_run.py --out run-profile.csv -- python src/main.py -i part.step -cc 5 -t 1 -o out.step -v
```

It samples the whole process tree — master plus every boundary and sew worker —
every 2 s and propagates the child's exit code, so it is a transparent prefix.
Then join the samples to the stage boundaries:

```
python tools/profile_report.py run-profile.csv out.log --cores 6
```

That prints a per-stage table of duration, mean and peak CPU, **core-equivalents**
(1.00 is one core fully busy), RSS, process count and I/O, and ranks the stages
where parallelism would recover the most wall time. Core-equivalents is the
number to look at: it is what shows that `boundary` uses the machine and nothing
else does.

Reports kept from past runs, with a note between consecutive ones on what
changed in between, are in [profiling-reports.md](profiling-reports.md). Append
there rather than rewriting: the series is the value, and a stage delta only
means something when the untouched stages beside it agree.

`profile_run.py` needs `psutil` for **sampling the process tree**. `psutil` is
not a runtime dependency of latticegen2 itself — the CLI's former `--ram`
budget was its only use in `src/`, and that budget was removed (specification.md
§11) — so it is not installed by any of README.md's routes and does not
ship in a release bundle. It is purely a development-only dependency of
`tools/`, which is itself `export-ignore`d and never reaches a bundle. The
script says so plainly if `psutil` is missing:
`python -m pip install psutil`.

The measurements behind the architecture's load-bearing choices (junction cap
integrity, join-mechanism throughput, per-junction intersection latency, STEP
writer throughput, boundary-stitching scaling, the seam-split repair and the
pinhole-wire repair) are in
[`../tools/prototypes/RESULTS.md`](../tools/prototypes/RESULTS.md), with the
scripts that produced them alongside. Re-run one with, e.g.:

```
python tools/prototypes/g2_instancing_join.py
```

## Release bundles

The offline bundles are built by `tools/build_release.py` and verified by
`tools/smoke_bundle.py`. Both run locally, not only in CI:

```
python tools/build_release.py --flavour both
```

```
python tools/smoke_bundle.py --platform win64
```

The smoke script is the gate that stands between a green build and a published
release, and it deliberately tests the **archive** rather than the staging tree.
Extraction is where the executable bit is lost, where a CRLF shebang bites, and
where a relocated interpreter stops finding its own libraries — none of which
appear in a build log. It extracts outside the repository, scrubs
`LATTICEGEN2_PYTHON`/`PYTHONPATH`/`PYTHONHOME` from the environment so a bundle
cannot borrow the development machine's interpreter, runs one generation through
the bundle's own launcher, and checks the result with `tools/verify_geometry.py`
(exact B-rep validity, no material outside the input, closed manifold).

Note that the builder packages a **git ref**, not your working tree, so
uncommitted changes will not appear in a bundle. It must also run under the
Python version the bundle targets when downloading wheels, since wheels are
version-specific; it says so plainly if you get that wrong.

The full release procedure is [release.md](release.md).

## Testing the Linux bundles from Windows, via WSL

The Windows dev machine can build and smoke-test the **linux-x86_64** bundles
directly, using WSL, without a separate Linux box. This needs Python 3.11 on
the WSL side (`python3` there defaults to whatever Ubuntu ships — 3.12 on
24.04 "noble" — which is too new for the pinned wheels).

**Install Python 3.11 in WSL once, ahead of time:**

```bash
sudo add-apt-repository -y ppa:deadsnakes/ppa && sudo apt update && sudo apt install -y python3.11 python3.11-venv
```

Ubuntu 24.04's own repos have no `python3.11` package at all (`apt-cache
policy python3.11` returns nothing) — deadsnakes is the standard source for
it. This needs a password prompt for `sudo`, so run it interactively yourself
rather than through a non-interactive tool call.

**Do the work from WSL's native filesystem, not the Windows-mounted repo.**
A worktree's `.git` file points at an absolute Windows path
(`E:\Git\...\.git\worktrees\...`), which WSL's `git` cannot resolve — `git
archive`, which `tools/build_release.py` depends on, fails immediately with
`fatal: not a git repository`. Clone into WSL's own filesystem instead (also
faster than building on a DrvFs-mounted path):

```bash
git clone /mnt/e/Git/latticegen2 ~/build/latticegen2 && cd ~/build/latticegen2 && git checkout <commit-or-branch>
```

**Build and smoke-test:**

```bash
python3.11 tools/build_release.py --flavour both
python3.11 -m venv ~/build/testenv
~/build/testenv/bin/python -m pip install --no-index --find-links dist/wheels -r requirements-bundle.txt
PATH="/path/to/python3.11/bin:$PATH" ~/build/testenv/bin/python tools/smoke_bundle.py --platform linux-x86_64
```

Two things that are easy to trip on:

* `tools/smoke_bundle.py` imports `tools/verify_geometry.py`, which needs
  `numpy`/`OCP` — the same "development interpreter" requirement `release.md`
  describes for the host build. Running it with a bare `python3.11` that has
  no packages installed fails at that import, not at anything the gate is
  actually checking. Use the venv above.
* The **wheels** flavour's own launcher and `install.sh` require a `python3`
  on `PATH` that is exactly 3.11 (by design — see `docs/release.md`'s
  reproducibility notes). If WSL's default `python3` is newer, the bundle
  correctly refuses to install/run, and the smoke gate reports that as a
  failure — which is the gate doing its job, not a bug. Put the 3.11
  interpreter first on `PATH` for the smoke run so it matches what CI's
  runner provides.

**Unit tests and e2e** run the same way as anywhere else, just under the venv
interpreter:

```bash
~/build/testenv/bin/python -m pytest test -q
~/build/testenv/bin/python tools/e2e.py
```

## Verification checklist

1. `python -m pytest test -q` passes. (Python has no separate lint step here;
   test failures are the signal.)
2. Edge cases for any modified boundary logic, in particular:
   - Parameter bounds (`-cc`/`-t` at 0.4/50/20) and the `t < a` cross-constraint.
   - Classification margin edges (a strut exactly at `r + d`).
   - Cap integrity at high `t/cc` ratios (docs/algorithm.md §3.3).
   - The interior shell's edge-use tally: every edge twice, opposite directions.
   - The floating-body rule's three outcomes: dropped, kept-because-connected,
     and kept-because-large.
3. `python tools/e2e.py` passes.
4. If packaging, launchers or dependencies changed: `python tools/build_release.py`
   then `python tools/smoke_bundle.py --platform <host>` passes.
5. Run `/code-review` (per CLAUDE.md) and address findings before pushing.
