# latticegen2

Generates a parameterised diamond-strut lattice that fills the solid volume of an
input STEP file, and writes it back out as an exact B-rep AP214 STEP body in the
same coordinate system.

```bash
latticegen2.bat -i part.step -cc 10 -t 1.5
```

The lattice is a simple cubic grid of nodes rotated so its body diagonal points
along +Z — cube cells standing on a tip. Struts run along the cube edges, each
with a square profile turned 45° so one diagonal is horizontal (a "diamond"
cross-section). `-cc` sets the XY-plane distance between the bottom nodes of
adjacent cells and `-t` the strut profile's side length.

---

## Dependencies

| Dependency | Version | Why | License |
|---|---|---|---|
| Python | 3.11 or newer | Runtime | PSF |
| [OCP](https://github.com/CadQuery/OCP) (`cadquery-ocp`) | 7.7+ | Python bindings for the Open CASCADE (OCCT) geometry kernel — STEP I/O, booleans, sewing, meshing, exact validity checking | Apache-2.0 (OCP), LGPL-2.1 (OCCT) |
| NumPy | 1.24+ | Vectorised classification and indexing | BSD-3-Clause |
| `tkinter` | stdlib | The graphical front-end only. Ships with Python; on Debian and Ubuntu it is the separate `python3-tk` package, and the command line works without it | PSF (Tcl/Tk: BSD-style) |

Nothing else to install. License texts are in [`licenses/`](licenses/), cross-referenced in
[`licenses/LICENSES.md`](licenses/LICENSES.md).

**Nothing contacts the network at runtime.** Installation does, once — unless
you use a release bundle, which never does.

## Releases (offline / air-gapped)

Each tagged release publishes ready-made offline bundles on the
[Releases page](../../releases), in two flavours per platform:

| Asset | Python needed on the target? | Use when |
|---|---|---|
| `latticegen2-<ver>-win64-portable.zip` | **no** | The machine has no Python, or you cannot install anything |
| `latticegen2-<ver>-win64-wheels.zip` | yes, exactly 3.11 x86-64 | The machine already has Python 3.11 |
| `latticegen2-<ver>-linux-x86_64-portable.tar.gz` | **no** | as above |
| `latticegen2-<ver>-linux-x86_64-wheels.tar.gz` | yes, exactly 3.11 x86-64 | as above |

The portable bundles carry their own interpreter with every dependency
installed: extract, run, no admin rights and no network at any point. Linux uses
`.tar.gz` because ZIP loses the executable bit that `runtime/bin/python3` needs.

After transferring the file, check it against the release's `SHA256SUMS.txt`:

```bash
sha256sum -c SHA256SUMS.txt
```

```bash
certutil -hashfile latticegen2-2.0.0-win64-portable.zip SHA256
```

Then extract and run — each bundle contains a `README-OFFLINE.md` with the
specifics for its flavour:

```bash
latticegen2.bat -i part.step -cc 10 -t 1.5
```

Every asset is extracted and run end to end by CI before it is published. The
release procedure is documented in [docs/release.md](docs/release.md).

## Installation

Not needed if you use a release bundle above. From a source checkout:

Online, on a machine that can reach PyPI:

```bash
python -m pip install numpy cadquery-ocp
```

Offline (the deployment target — specification.md §2), download the wheels on a
connected machine and carry them over. Use `requirements-bundle.txt` so you get
the exact versions the releases are built and tested against:

```bash
python -m pip download -r requirements-bundle.txt -d wheels
```

then, on the offline workstation:

```bash
python -m pip install --no-index --find-links wheels -r requirements-bundle.txt
```

Wheels are specific to a Python minor version, so download them with the same
version you will install into.

> `cadquery-ocp` requires `vtk`, which pulls in matplotlib and its dependencies.
> latticegen2 never imports any of it, but the OCP extension module links
> against the VTK libraries and will not load without them, so it cannot be
> omitted — see [requirements-bundle.txt](requirements-bundle.txt) for the
> measurements. It is most of the download size.

No install step is needed for latticegen2 itself — it runs straight from a
checkout via `src/main.py` or the wrapper scripts. To install it as a command
instead, `python -m pip install .` provides a `latticegen2` entry point.

### Settings file

[`config.ini`](config.ini), beside the launchers, holds settings that tune
latticegen2 itself — such as how much detail the window's 3D views draw —
and never the lattice it generates. Open it in a text editor; each setting is
explained in the file. latticegen2 reads it at every start and refuses to start,
naming the problem, if it is missing or a setting is invalid. An installed copy
(`pip install .`) has no application folder to find it in: set
`LATTICEGEN2_CONFIG` to the file's path.

## Usage

### The window

**Start the launcher with no arguments** — double-click `latticegen2.bat`, or run
`./latticegen2.sh` — and a small window opens:

```bash
latticegen2.bat            # Windows
./latticegen2.sh           # Linux
```

Pick the input STEP file and an output folder, set `cc`, `t` and the core budget,
and press **Start!**. The output filename is derived from the input and the
parameters and is shown as you type; the parameters are checked live, so an
invalid combination greys the button out and says why rather than failing a run
minutes later.

While a run is going, two bars show which pipeline stage is running and how far
into it — `boundary trim: 9,776 / 19,552` — with peak memory and elapsed time
(`1h 02m 05s`) beneath them. **Stop!** cancels the run exactly as Ctrl+C would: workers are shut
down in order, the temp folder is kept for analysis and the window says where it
is. When the run finishes, **Open export folder** takes you to the result and the
inputs re-enable for another run.

When the run warns about, or fails on, a place in the part, **Show bad
geometry** appears beside it — from the first such warning, while the run is
still going. It opens a large, resizable view of the input at the run's print
orientation with every such place marked on it: **red** for a failure,
**yellow** for a warning, as a dot, a box, a pair of points, or a whole input
face. Click a mark, or pick it from the issue list over the top-right corner,
for what was said about it. Rotate with a left drag, pan with a middle drag,
zoom with the wheel, and press F to fit the part again; **Show overhangs**
tints what will be supported in the same blue as the small view.

The **verbose** tick box beside `cores` is the window's `-v`: ticked, a pane
appears carrying every line the run logs. Unticked it holds only what the run
said unprompted — kernel chatter, and anything on stderr, which is where a
failure's reason line lands — and is hidden entirely when there is none of
that, so an ordinary run shows no pane at all. Everything else a clean run
logs is already on screen: the parameters in the input boxes, the stage in the
bar, duration and peak memory in the resource line, the outcome in the banner.

Like `-v` it changes only what is shown, never the run, the `.log`, or what the
command line prints. It is the one control that stays live while a run is in
flight, because every line reaches the window either way and the box only
filters them: tick it forty minutes in — or after a failure, to read what led
to it — and the pane fills in what was hidden.

**Print orientation** is always on screen: three boxes, `rot X`, `rot Y` and
`rot Z`, stepping by 5°, beside a small 3D view of the print bed with the part's
axes and the input geometry standing on it. Drag the view to turn the part and
the boxes follow; edit the boxes and the part turns. The lattice is oriented to
the bed, with or without support.

Tick **Generate support** to carry every inner overhang down to the nearest
strut or wall. **Min thickness** (0.1 mm steps) starts at 1 mm, the command
line's default,
and is greyed out until the box is ticked; Start! is greyed out for a value no
support grid can hold (above `a − t`). Whenever Start! is greyed out, a red
line beneath the fields says what to change, e.g. `To start, lower Min
thickness to at most 5.57 mm, or raise cc to at least 10.61 mm.` With it
ticked, the parts of the
surface that overhang more than 60° from vertical at the current orientation —
what will be supported — are tinted blue in the view, and the tint follows every
change, so the orientation can be checked before a long run is started.

The window is deliberately small and plain, so it can sit in a corner of the
screen for the hour a large part takes. It adds nothing the command line cannot
do; it is the same `src/main.py`, run as a child process. Full behaviour is in
[docs/specification.md](docs/specification.md) §3.1.

It uses `tkinter` from the Python standard library. A release bundle carries
everything it needs. On a source checkout, Debian and Ubuntu put `tkinter` in a
separate `python3-tk` package — without it the command line works exactly as
usual and only the window is unavailable.

### The command line

**Any argument at all** gives the command line, unchanged:

```bash
latticegen2.bat -i part.step -cc 10 -t 1.5 -v          # Windows
./latticegen2.sh -i part.step -cc 10 -t 1.5 -v         # Linux
python src/main.py -i part.step -cc 10 -t 1.5 -v       # directly
```

On a machine with no display, starting with no arguments still prints usage and
exits 2, as it always has.

Set `LATTICEGEN2_PYTHON` if the interpreter you want is not the default `python`.
The launchers otherwise fall through to whatever `python` resolves to on PATH,
which on a machine with several environments is often not the prepared one:

```bash
set LATTICEGEN2_PYTHON=C:\path\to\python.exe
```

If that interpreter cannot load `numpy` and `OCP`, the launcher says so, shows
the underlying error and exits 1 — worth knowing because the failure happens
during import, before the tool runs, so it is not otherwise distinguishable from
latticegen2's own errors. A conda environment invoked without being activated is
the usual cause, and it can fail inside MKL rather than as a clean
`ModuleNotFoundError`.

### Parameters

| Flag | Type | Required | Units | Range | Default | Description |
|---|---|---|---|---|---|---|
| `-i`, `--input` | path | yes | — | — | — | STEP file whose solid defines the lattice bounds |
| `-cc` | float | yes | mm | 0.4 – 50 | — | XY distance between the bottom nodes of adjacent cells |
| `-t` | float | yes | mm | 0.4 – 20 | — | Side length of the diamond strut profile |
| `-o`, `--output` | path | no | — | — | `<input_stem>-lattice-cc<cc>t<t>.step` | Output STEP **file** — a directory such as `-o .\` is rejected, not filled in. `.step` is appended if missing. Values in the default name are rounded to at most 2 decimals. A file name over 255 characters, or a path over 259 on Windows (4,095 bytes on Linux) counting the run's temp files, is refused before the run starts |
| `--cores` | int | no | count | 1 – 128 | logical cores on the machine | Maximum cores this run may use — one worker process per core, honoured exactly, in the shared pool used across every process-parallel stage (classification, boundary trim, boundary sew, same-domain unification). It also caps OCCT's *own* native thread pool, which the validity check uses instead of the process pool, so the total stays within the budget either way |
| `--orient` | 3 × float | no | degrees | −360 – 360 each | `0 0 0` | Print orientation `<rx> <ry> <rz>` of the input relative to the print bed: rotations about the bed's X, then Y, then Z axis. The lattice is oriented to the bed. Works with or without `--support` |
| `--support` | flag | no | — | — | off | Generate print supports for inner overhangs |
| `--support-thickness` | float | no | mm | 0.2 – 20, at most `a − t` | 1 | Thinnest free-standing support member; sets how finely the support grid divides the lattice cube. Requires `--support` |
| `-v`, `--verbose` | flag | no | — | — | off | Verbose console output (a full `.log` is always written) |
| `-h`, `--help` | flag | no | — | — | — | Usage |

`-t` must be smaller than the cell edge `a = cc/√2`; a thicker strut cannot fit
inside one cell. That is the only cross-constraint.

**Print orientation.** The cell stands on its tip relative to the *print bed*,
so that its struts support themselves in the build direction. `--orient 30 0 0`
tips the part 30° about the bed's X axis; the lattice turns with the bed and
the output stays in the input's own coordinate system. A rotated run adds
`-rotx<rx>y<ry>z<rz>` to the default file name.

**Print support** (metal powder-bed fusion). With `--support`, every part of
the input's inner surface that acts as a ceiling more than 60° from vertical is
carried down to the nearest lattice rod below it — or, where no rod is
reached, to the enveloping wall — by solid supports built from support nodes of
a grid in the lattice's own frame ([docs/algorithm.md](docs/algorithm.md) §14). Every
support face lies on a plane of that frame or on the input's own surface, so no
face overhangs more than the rod angle (54.74°). Neither angle is a parameter.
`--support-thickness` is the thinnest free-standing support member, and it is
met by construction: the grid divides the lattice cube `m` times, its thinnest
member is `a/m − t/2` (`a − t` at `m = 1`), and `m` is the finest division
still that thick — 4 at `cc 10, t 1.5` and the default 1 mm, giving 1.02 mm. A value
above `a − t` is held by no division and is refused.
Supports are written as **separate bodies** beside the unchanged lattice,
sharing faces with the struts and the walls so that they merge into the
enveloping part in your CAD tool; every support body is a manifold solid, and
pockets of powder they would trap are filled and joined to them. A supported
run adds `-sup` and the support thickness to the default file name:

```bash
python src/main.py -i part.step -cc 10 -t 1.5 --orient 30 0 0 --support
# -> part-lattice-cc10t1.5-rotx30y0z0-sup1.step
```

`--cores` is an optional budget; it resolves to a concrete figure from the
machine when omitted. There used to be a second budget, `--ram`, but it was
never actually enforced — the run's peak lives in the master holding the
finished result while `export` serialises it, a place no worker-count or
tile-size lever can reach — so it was removed rather than kept as a number that
only printed itself (docs/specification.md §11). **Every run executes at
below-normal process priority**, master and workers alike, so the machine stays
usable for other work — this was the `-bg` flag through v2.x and is now
unconditional.

### Output

* **`<output>.step`** — the lattice, AP214, millimetres, exact B-rep. Usually one
  solid; more if the input geometry trims struts into genuinely disconnected
  islands (specification.md §1). The STEP header carries the part name
  `<input_stem>+lattice+cc<cc>+t<t>` and the generation parameters.
* **`<output>.log`** — always written, with the full run header, per-stage
  timings, and the end-of-run summary. `-v` only raises *console* verbosity; it
  never changes what the log contains.

**A run can stop because a body cannot be written faithfully**, and this is
exit 4 rather than a body quietly missing from the output. STEP AP214 declares
one modelling tolerance for a whole file where an OCCT B-rep carries one per
vertex, edge and face, so a solid can be valid in the generator and not in the
file. Every output solid is measured for it before export — each is written,
read back and tessellated, and the run refuses rather than shipping or
discarding a body whose triangles no longer meet edge to edge. The message
names the face and its position, the `connect` stage above names the junctions
the body was built from, and the temporary folder is kept. See
docs/algorithm.md §7.3 and §9.

Cheaper proxies for that question — how much of a body's surface is described
more loosely than its own feature size, and how many faults a round trip
introduces — are measured and logged because they say *why* a body is fragile,
but they decide nothing: each was tried as the gate and each refused sound
geometry from a part that had been inspected and accepted.

The check is a full write and re-read per solid, so on a large part it is not
cheap — `export_truth_s` in the run summary reports what it cost. It is deliberately not bounded by size: a body nobody looks at is exactly
where an unwritable description would do the most damage.

### Exit codes

| Code | Meaning |
|---|---|
| 0 | Success |
| 2 | Parameter validation failure (before any computation) |
| 3 | Input geometry could not be read, parsed, or faithfully meshed |
| 4 | Geometry processing failure |
| 5 | Resource limit |
| 6 | Output write failure |
| 130 | Cancelled by the user with Ctrl+C |

Every non-zero exit prints one human-readable reason line.

---

## Output warnings reference

These are the situations a run can detect and warn about. **Each one is a
possibility rather than something to expect**: most runs print none of them. A
warning means the run finished or carried on, but what it wrote may be wrong,
incomplete or degraded in a way you should look at. A problem it cannot
tolerate stops the run with a non-zero exit code instead, and a repair that left
the output as intended is logged as a `note:`, not a warning.

A warning always reaches the console and the `.log`, whatever `-v` says. In the
window it opens the text pane, with **verbose** ticked or not. Each has the same
form: `WARNING: `, its title, what went wrong, what it may cause, then one line
per place to inspect, in the input's coordinate system and in millimetres. At
most 20 places are listed, followed by how many more there are.

| Warning | What was detected | What it may cause | Where it points |
|---|---|---|---|
| **faces of the input do not meet** | Two faces sharing an edge of the input body sit apart by more than a thousandth of `t`, held together only by the file's own tolerance. | The trim cuts that region into features smaller than the gap, and the run may fail at the STEP round-trip check. Fix the input model there if it does. | The worst gap |
| **lattice junctions left out** | No intersection could keep a junction inside the input body, so it was discarded. | A gap in the lattice at each one. The lattice still stays within the boundary. | Each junction |
| **trims resting on their own tolerance** | Junctions in an output body needed a tolerance comparable to the feature they bound. | The body may not survive being written to STEP. The STEP round-trip check refuses the run if so, so this can also appear on a run that then succeeds. | Each body's worst face |
| **struts closed off where they should join** | A cap faces a junction that produced no matching cap. | The output stays watertight, but the lattice is not joined across that cap and a strut may end there. | Each junction |
| **struts not joined where two trims disagree** | The two sides of a cap present regions that differ. | An extra solid in the output rather than a hole, with the lattice not joined there. | Each junction |
| **struts not welded where two trims disagree** | The holes on the two sides of a cap do not correspond edge for edge. | An extra solid in the output rather than a hole, with the lattice not joined there. | Each junction |
| **boundary faces left invalid** | A sewn boundary face is invalid, and correcting its vertex tolerances does not repair it. | The validity check refuses the run (exit 4) unless a later repair clears the face. | Each face |
| **solids exported without merging their faces** | The geometry kernel declined to unify a solid, or unifying it gave an invalid result, so the solid as built was kept. | The geometry is unchanged, but the solid carries more faces, making the file larger and slower to open. | Each solid's bounding box |
| **support pieces dropped** *(`--support`)* | The geometry kernel could not trim a piece of support to the input at any setting, so it was left out. | That support volume is missing, and the overhang it backed may print unsupported. | Each piece |
| **enclosed pockets may remain unfilled** *(`--support`)* | The geometry kernel could not cut a region of the support envelope, so it was not searched for pockets. | Powder may be trapped in enclosed pockets there. | Each region's x, y and z range |
| **ceiling left without support** *(`--support`)* | Points of an inner overhang are backed by nothing in the output. | Those overhangs may print unsupported. | Each point |

docs/algorithm.md §10 gives the form and links each warning to the section of
the algorithm it comes from.

---

## How it works

Full detail is in [docs/algorithm.md](docs/algorithm.md); the measurements behind
the design choices are in
[tools/prototypes/RESULTS.md](tools/prototypes/RESULTS.md).

```
import (+ repair the input where it contradicts itself)
       → tessellate → classify → instance interior → trim boundary
       → connect → stitch → simplify → validate → write STEP
```

The load-bearing idea is that **the lattice needs almost no boolean operations at
all.** The three strut directions are mutually orthogonal, so if every strut is
cut at its midpoint and each half assigned to its nearer node, every node owns
six half-struts whose union — the *junction solid* — is congruent at every node in
the lattice. All strut-strut overlap lives inside that solid; two adjacent
junctions never overlap in volume, they meet exactly on a shared square face.

So the whole interior is one solid, instanced. Neighbouring instances drop their
shared face and reference the *same* vertices and edges through a precomputed
index correspondence, which makes the result watertight by construction rather
than by tolerance. Only junctions that straddle the input surface need a boolean,
and each gets exactly one single-operand intersection, distributed across worker
processes.

*Which* shared faces get dropped is then decided once, on the master, with both
sides of every face in hand: a face is opened only when the junctions on both
sides of it opened theirs. Deciding that locally would be quicker and is unsound —
the two sides come from two independent booleans, which can disagree on grazing
geometry, and the result of an unmatched drop is a hole in the output rather than
an error. Where the two sides genuinely disagree the face simply stays, which
costs an extra solid in the file and is reported in the run log.

Instancing does have one cost, and it is paid at the end. Because nothing is ever
merged, two neighbouring junctions leave their coplanar lateral faces sitting
side by side unmerged at every strut interface — twice as many faces as the
geometry needs. A same-domain unification pass before export merges them back,
halving the face count and the file size.

| Lever | Effect |
|---|---|
| Classify before intersecting | Booleans run only for the O(surface area) boundary junctions, not the O(volume) interior |
| One junction template, instanced | The only general fuse in the program is six operands, once per run (~40 ms) |
| Indexed shared-topology shell | Interior assembly is O(nodes) with exact watertightness — no sewing, no tolerance |
| One object operand per intersection | Makes OCCT's operand-fragmentation failure mode structurally unreachable |
| Interfaces resolved from both sides | A shared face is opened only when both junctions opened it, so the output cannot contain a hole nothing fills |
| Connectivity by graph, not by boolean | The floating-body rule is a BFS over surviving interfaces |
| Sewing confined to the boundary | The boundary layer is sewn first and the interior is then built *onto* its topology, so the volume-scaling shell never enters a geometric search. Sewing's cost is dominated by total face count, so handing it the interior made stitching the bottleneck on large parts — see [docs/algorithm.md](docs/algorithm.md) §8 |
| Process-parallel boundary junctions | Constant-size independent jobs |
| Process-parallel classification | Every node is decided independently of every other, and the sweep is pure NumPy — the one parallel stage that moves no geometry at all, so it needs neither the GIL argument nor the shared-topology one. Measured 10.70 s → 4.08 s on six cores for a bit-identical classification |
| One shared worker pool for the whole run | Classification, boundary trim, boundary sew and same-domain unification all dispatch through it, so process-creation cost is paid once per run rather than once per stage. Built before classification, which also means boundary trim starts with warm workers |
| Sub-micron caps removed in the same job | A strut or support node corner grazing the input's wall within a micron leaves a cap no mesher closes, which the STEP round-trip check would refuse. It is removed exactly, checked locally, and reported as a `note:`; a solid without one pays a bounding box per face ([docs/algorithm.md](docs/algorithm.md) §9) |
| Same-domain unification before export | Instancing merges nothing, so coplanar faces meet unmerged at every strut interface; unifying them halves the face count and file size — and makes the run *faster*, since export then handles half as much. It dispatches across the shared worker pool rather than threads: OCP holds the GIL around the call (measured, `tools/prototypes/RESULTS.md` G7) |
| Validity checked with OCCT's own threads | The validity gate is the one heavy call with an internal parallel flag, and the one heavy stage returning a number rather than geometry — so neither the GIL result nor the shared-topology result applies to it. Run on the master with that flag rather than dispatched per solid: measured 1.60×, verdict identical on every known-bad face, and it deletes a serialization round trip that existed only to reach the workers (`RESULTS.md` G18) |
| Measured, not assumed, mesh deviation | The classification margin is an upper bound on the mesher's real error |
| Lattice oriented to the print bed | The frame is rotated into the part's coordinates and the body is never transformed, so the output stays where the input is. One code path: the rotation is applied even at `0 0 0`, where it is exactly the identity, and both golden samples still compare at 0 mm³ through it |
| Candidates bounded by the surface, not its box | The body's own mesh vertices are bounded in lattice index space instead of the corners of its axis-aligned box — 23,064 → 10,608 candidates on the test cylinder, the same interior and boundary nodes |
| Supports added to the completed lattice | The support stage runs after `simplify`: the generator sees the unified lattice and returns supports only, which the stage checks overlap nothing and appends beside the lattice as separate bodies. One validation pass then judges the product, and nothing upstream knows supports exist ([docs/algorithm.md](docs/algorithm.md) §14.2) |
| Support overlap check across the worker pool | Junction instances share no volume, so a support's overlap with them is the sum over any grouping: each support is checked against groups of 8–32 nearby junctions, and each touching pair of supports on its own, as jobs on the shared worker pool, largest first. A junction no face of the support comes near is decided by classifying its node, which is exact. Measured 3× faster on the ball's and the cylinder's supports ([docs/algorithm.md](docs/algorithm.md) §14.2) |
| Supports on the lattice grid | Each support is a box of support nodes from its anchor to the ceiling it backs, the grid being the lattice's own frame divided to rod resolution, so self-support and shared strut faces hold by construction and the only booleans are one trim per support body against the input, each checked by a sampled estimate ([docs/algorithm.md](docs/algorithm.md) §14.3) |

### Memory

Peak memory is dominated by the finished B-rep held in the master process before
export. Measured: **270 MB** for the 80 mm test ball at `cc=20, t=4`, **762 MB**
for the test cylinder at `cc=10, t=1.5`. It scales roughly linearly with face
count, which scales with the number of lattice nodes. Worker processes each hold
one junction and the input body — 214 MB at peak on the cylinder — and the run
log reports their high-water mark alongside the master's.

### Performance

Measured on a 6-core / 32 GB Windows workstation:

| Scenario | Nodes (interior / boundary) | Faces | Output | Time |
|---|---|---|---|---|
| 80 mm ball, `cc=20 t=4` | 27 / 176 | 1,338 | 4.7 MB | **6 s** |
| test cylinder, `cc=10 t=1.5` | 594 / 968 | 15,966 | 52.6 MB | **~40 s** |

Both match their golden samples with a symmetric-difference volume of 0 mm³, put
0 mm³ of material outside the input body, and pass `BRepCheck_Analyzer` with zero
self-intersections.

The cylinder figure is the whole run wall clock and has come down in two steps,
each measured as a controlled pair with the output byte-identical either side:
building the interior's lateral faces pre-merged (~56 s → ~45 s), then
parallelising classification and the validity gate (50.3 s → 40.5 s). Per-stage
timings for any run are in its `.log`; [docs/testing.md](docs/testing.md)
explains how to profile one.

---

## Repository layout

| Path | Contents |
|---|---|
| `src/latticegen2/` | The package |
| `src/latticegen2/gui/` | The graphical front-end. Imports no geometry module — it runs `src/main.py` as a child process |
| `src/main.py` | Runnable entry point for a bare checkout |
| `config.ini` | Settings for the tool itself, read at every start |
| `test/` | pytest suite and the STEP test assets |
| `tools/` | `e2e.py`, `verify_geometry.py`, and `prototypes/` (standalone benchmarks for the design's load-bearing assumptions) |
| `docs/` | Specification, algorithm, and testing guide |
| `licenses/` | Dependency license texts |

## Testing

```bash
python -m pytest test -q      # unit tests
python tools/e2e.py           # end-to-end scenarios
```

See [docs/testing.md](docs/testing.md).
