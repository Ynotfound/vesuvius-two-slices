# Reproducing the Scroll 1 study

[Design, eligibility and metrics](PROTOCOL.md) · [Implementation](../METHOD.md) · [Data credits](../DATA.md)

## Check the published numbers without downloading CT

From the root of a clean checkout, use Python 3.11 or later.

```sh
python bench/check.py
```

This standard-library script checks the method and protocol files against [the local snapshot](frozen.sha256), verifies strip pairings, recomputes per-cube rates and compares the means and paired changes to the JSON summaries. It does not verify the underlying CT lookups. To do that, run the full experiment and `bench.audit` below.

The snapshot records the solver, task and scoring code used before the first evaluation of the test split. Hashes normalize CRLF to LF. This is a local reproducibility record. The experiment was not registered with an external service.

## Run the tools from source

```sh
python -m pip install ".[figures]"
python -m unittest discover -s tests -v
```

We ran the study on Windows with Python 3.11.1, NumPy 2.4.6, SciPy 1.17.1, Numba 0.68.1, tifffile 2026.3.3 and Matplotlib 3.10.8. The optional second lookup used pynrrd 1.1.4. Numerical differences near half-voxel rounding thresholds can change small counts across versions.

Obtain the [public harmonized instance archive](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/instance-labels-harmonized.zip) under the [data terms](../DATA.md). Place the original ZIP in `data/`. Leave it compressed. The runner checks the entire archive hash and reads only the requested pairs. Allow about 1.47 GB for the input and additional room for any saved grids. Choose fresh output directories for each run.

A single development block without the external comparator takes this command.

```sh
python -m bench.run --archive data/instance-labels-harmonized.zip --split dev --cube 10192_04304_03024 --out work/first --keep-arrays
python -m bench.summary work/first
```

## Add RectoBridge

For the paired panel use a separate checkout of [SuperSourApple/recto-bridge](https://github.com/SuperSourApple/recto-bridge/tree/4119cb0a983d4cd775e274ac1528485af1898709) at the revision below. Review the upstream license. Only the `rectobridge` package, NumPy and SciPy are needed by the comparator. No models or additional datasets are required.

```sh
git clone https://github.com/SuperSourApple/recto-bridge.git work/recto-bridge
git -C work/recto-bridge checkout --detach 4119cb0a983d4cd775e274ac1528485af1898709
git -C work/recto-bridge rev-parse HEAD
```

On a POSIX shell run `export PYTHONPATH="$PWD/work/recto-bridge"`. On PowerShell run `$env:PYTHONPATH = (Resolve-Path work/recto-bridge).Path`. In both cases verify with `python -c "import rectobridge as rb; print(rb.__file__)"`. The adapter records the expected revision. Check your own checkout with Git.

RectoBridge targets holes in traced meshes. Its author describes strong results for enclosed holes with a reliable surrounding rim. Our application is an **open strip** with support at the two ends and no lateral rim. The adapter adds two exterior rows of dense anchors for RectoBridge. Treat these numbers as performance in this specific tracing task. They cannot be used to rank the tools on closed-hole repair. No version of the external solver is bundled.

## Run a whole split

```sh
python -m bench.run --archive data/instance-labels-harmonized.zip --split test --out work/test --keep-arrays --external
python -m bench.summary work/test --csv work/test.csv --json work/test.json
python bench/check.py work/test.csv
python -m bench.figures work/test --archive data/instance-labels-harmonized.zip --out work/charts
```

Run the same commands with `dev` or `val` in place of `test` and a new chart directory to reproduce the development splits. Keep the three sets separate. Use `--external` for the published paired comparison or omit it to run only the full-grid study. Use `--keep-arrays` for figures and audits. The study's evaluation runs used a single BLAS thread. Set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to 1 before starting Python to match this.

The case images use the common two-voxel grids. Each mesh is bilinearly subdivided for display of CT texture. The viewer averages five CT samples at offsets −2 through +2 along estimated unit normals. A local contrast filter and a per-panel 1st–99th percentile stretch reveal structural variation. XY overlays intersect actual mesh triangles with the indicated Z plane. Comparison percentages and maps use the original grid points, without subdivision. See [views.py](views.py) and [figures.py](figures.py).

## Verify the raw lookups independently

```sh
python -m pip install pynrrd==1.1.4
python -m bench.audit work/test --archive data/instance-labels-harmonized.zip
```

This optional script expects all cubes in the split. It reads the source masks through pynrrd in Fortran index order, uses direct XYZ indexing and checks six-slice runs with sliding windows. It compares every stored count with the new lookup. A disagreement stops the check. It reuses the saved proposals and therefore checks scoring, not optimization.

## Try a surface across a cube boundary

```sh
python -m bench.example --archive data/instance-labels-harmonized.zip --join-x --one --out work/joined
python -m bench.mosaic work/joined --archive data/instance-labels-harmonized.zip --out work/joined-check --external
```

Open `work/joined/review.html` locally. This example concatenates two neighboring development cubes along X and uses one harmonized ID with a shared span across their boundary. The second command reads the exported tifxyz, verifies the coordinates against another solve and scores the 16 columns straddling the join. These are development data reused for a demonstration. They add no observations to the test set.
