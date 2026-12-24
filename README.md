# PhysiCell heterogeneity: Python configuration and execution

Reproduce PhysiCell's **heterogeneity** sample with **PhysiCell Settings** and
**physicellpy**, then compare it with the original C++ sample.

- PhysiCell Settings constructs the model configuration and writes XML.
- physicellpy runs PhysiCell and lets Python supply the sample's tumor placement
  and oxygen/oncoprotein phenotype callback.
- PhysiCell/BioFVM perform the mechanics, diffusion, division and death in both runs.

The model is in [demo.py](demo.py). The separate [compare.py](compare.py) handles
the reference run, verification and video, keeping those tasks out of the model.
Neither library needs to depend on the other: PhysiCell XML connects them.

![Side-by-side comparison](media/preview.png)

[Watch the silent comparison video](media/comparison.mp4).

## Run it

Tested on Linux with Python 3.13 and GCC/OpenMP. Install Python's venv support,
Git, patch, and a C++17 compiler with OpenMP first. On Debian/Ubuntu, those build
tools are provided by `build-essential`, `git`, `patch` and `python3-venv`.
The environment, dependencies and build stay inside this folder.

```bash
bash setup.sh
.venv/bin/python compare.py
```

The default comparison simulates the first **72 hours (4,320 minutes)** of the
original **45-day** model, saves hourly snapshots and produces:

```text
runs/comparison/cpp/output/       Original C++ sample outputs
runs/comparison/python/output/    Python model outputs
results/validation.json           Machine-readable comparison
media/comparison.mp4              Side-by-side video from the actual saved states
media/preview.png                 Last hourly frame
```

The only changes to the original sample's configuration are the viewing duration
and the thread count, set to one for reproducibility. The Python construction
retains the same domain, mesh, time steps, seed, rates, tumor size and oncoprotein
distribution. XML formatting differs; disabled distributions/rules and disabled
SVG plotting options also have different default representations.

For a quick one-hour check, using separate output folders:

```bash
.venv/bin/python compare.py --minutes 60 --run-dir runs/quick \
  --results-dir results/quick --media-dir media/quick
```

Run only the Python model:

```bash
.venv/bin/python demo.py --run-dir runs/python-only --minutes 4320
```

To run the full original duration, use `--minutes 64800` in either command and a
fresh run directory. Existing run directories are never overwritten. Each run
uses a new process because PhysiCell has global state. Re-render and recheck a
completed comparison with `compare.py --existing --run-dir runs/comparison`.

## What is compared

Verification requires both processes to exit successfully. It checks **every
saved numerical value** in all mesh, oxygen and cell MAT files, the cell graphs,
and the MultiCellDS XML at the initial state, hourly states and final state.
It also compares the SVG files. Numeric tolerance is **zero**. Only timestamps,
wall-clock runtime metadata and the SVG runtime footer are excluded.

The video renders both trajectories independently from their respective saved
cell data, with shared axes and colors. It uses all saved cell radii and positions;
the common viewing extent includes every cell throughout. Living cells are blue
to yellow by oncoprotein; apoptotic cells are red and necrotic cells orange. The
last frame is held for two seconds. There is no audio.

This is a deterministic interoperability check for this sample and pinned build,
not a claim that arbitrary models, platforms, thread counts or addons are equivalent.
The full 45-day trajectory is not established by the shorter demonstration.

## A small physicellpy addition

The pinned physicellpy bindings do not expose PhysiCell's normal random sampler.
Python's `random.gauss` uses a different stream and would change the initial
oncoprotein values even with the same seed. [normal-random.patch](normal-random.patch)
exposes the existing `PhysiCell::NormalRandom` function as `pc.normal_random`.
It changes four binding lines and leaves the simulator and C++ sample unchanged.
Setup applies the patch locally; nothing is submitted to the upstream repository.

Both executables link to the **same** `physicell_core` archive in one CMake build.
This isolates the XML construction and Python callbacks from differences in the
simulation engine. The original sample's legend call is also reproduced: it
constructs a temporary cell, consuming a cell ID before the first division.

Pinned sources:

- [PhysiCell Settings 0.7.0](https://pypi.org/project/physicell-settings/0.7.0/)
- [physicellpy f1fec3b](https://github.com/rheiland/physicellpy/tree/f1fec3bea5075b90f376b9586af32a965eed0dbf),
  including its bundled PhysiCell 1.14.2 engine
- [Original heterogeneity sample](https://github.com/rheiland/physicellpy/tree/f1fec3bea5075b90f376b9586af32a965eed0dbf/PhysiCell-development/sample_projects/heterogeneity)

See [NOTICE.md](NOTICE.md) for attribution. Dependency checkouts, environments,
compiled files and raw simulation runs are ignored by Git. The scripts, patch,
documentation, validation result and compact media can be shared separately from
the PhysiCell Settings repository.
