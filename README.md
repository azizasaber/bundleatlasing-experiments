# BundleAtlasing experiments

Code to reproduce the experiments of

> A. Saber Jabdaragh, D. Romero-Bascones, J. S. Park, S. Chigurupati,
> S. Koudoro, B. Q. Chandio, E. Garyfallidis.
> *BundleAtlasing: an automatic tool for creating atlases of bundles.*
> (submitted to Medical Image Analysis)

BundleAtlasing builds a white matter atlas directly in streamline space:
subject bundles are registered to each other and combined pairwise up a binary
tree, so the atlas is itself a bundle of streamlines. The method is part of
DIPY (`dipy.atlasing.bundles.compute_atlas_bundle`). This repository
reproduces the paper's PPMI results end to end on public data:

| step | script | paper items |
| --- | --- | --- |
| 0 | `00_fetch_data.py` | downloads the PPMI bundles and the HCP-842 atlas |
| 1 | `01_registration.py` | pairwise registration with SLR, HSLR and BundleWarp |
| 2 | `02_build_atlases.py` | builds the BA-PPMI-HC atlas with DIPY's BundleAtlasing |
| 3 | `03_validate_atlases.py` | scores the atlases against every subject of a cohort |
| 4 | `04_tables_figures.py` | Figure 10, Tables 1, 2, A.2–A.5 and A.22 from steps 1 and 3 |
| 5 | `05_figure4_hslr_convergence.py` | Figure 4 |
| 6 | `06_figure9_repeated_registration.py` | Figure 9 |

## Installation

Python 3.10 or newer. The atlasing module and halfway registration are not in
a DIPY release yet, so DIPY is installed from the pull request that adds them
([dipy/dipy#4307](https://github.com/dipy/dipy/pull/4307)), pinned to one
commit in `pyproject.toml`. Building DIPY from source needs a C compiler.

```bash
git clone https://github.com/azizasaber/bundleatlasing-experiments
cd bundleatlasing-experiments
python -m venv .venv && source .venv/bin/activate   # or a conda env
pip install -e ".[test,figures]"
pytest tests                                        # a few minutes
```

The test runs the steps on DIPY's small example bundles (5 subjects), so it
checks the installation without downloading the PPMI data. The `figures`
extra installs FURY, which only Figure 4 (3D renderings) needs.

## Data

**PPMI.** The DIPY Processed PPMI Data Derivatives
([doi:10.35092/yhjc.12033390](https://doi.org/10.35092/yhjc.12033390),
CC BY 4.0) contain 30 tracts extracted with RecoBundles for 32 healthy controls
and 32 Parkinson's disease patients, in MNI ICBM-2009a space (`rec_bundles`)
and in each subject's native space (`org_bundles`). The archive is a single
31.7 GB file; the fetch script streams it (resuming if the connection drops)
and writes only the tracts it needs (9 tracts, both spaces, both groups:
about 16 GB):

```bash
python scripts/00_fetch_data.py --out data/ppmi
```

**Pre-built atlases.** The atlases of the paper are available at
[doi:10.6084/m9.figshare.35243938](https://doi.org/10.6084/m9.figshare.35243938).
Unpack the archive (`BundleAtlasing_atlases/`) next to the data. The tables
use BA-PPMI-HC (`PPMI/mni_space/control_rec_bundles_hslr`); the archive also
holds the other atlases described in its README, which the scripts do not use.

**HCP-842.** By default the 30-bundle HCP-842 atlas distributed with DIPY
([doi:10.6084/m9.figshare.12089652](https://doi.org/10.6084/m9.figshare.12089652))
is used; DIPY downloads it into `~/.dipy` on first use. The same atlas is also
released with DSI Studio ([brain.labsolver.org](https://brain.labsolver.org/hcp_trk_atlas.html));
that release is offset from DIPY's by about 1 mm, which changes the HCP-842
scores slightly but not the comparison. To use it instead, add
`--no-hcp842 --atlas HCP-842=<folder>` to step 3.

**HCP-1065** (Yeh, 2022) is not redistributed here, so its column in the
atlas tables is left empty ('--') by default. To fill it, download it from
[brain.labsolver.org](https://brain.labsolver.org/hcp_trk_atlas.html),
convert it to one `<TRACT>.trk` per tract and add
`--atlas HCP-1065=<folder>` to step 3.

**Your own data.** Every script reads

```
<data_root>/<group>/<subject>/<space>/<bundle file>
```

with the PPMI file names (`moved_<TRACT>__recognized.trk` in `rec_bundles`,
`streamlines_moved_<TRACT>__labels__recognized_orig.trk` in `org_bundles`;
`.trx` also works). Arrange another cohort the same way and point
`--data-root` at it.

## Reproducing the paper's PPMI results

Defaults are the paper's settings (`src/ba_experiments/paper.py`), so no
options are needed beyond the paths. `--n-jobs` sets the number of parallel
processes.

```bash
# Atlas closeness (Tables 1, 2, A.2, A.3): score the published BA-PPMI-HC
# atlas, HCP-842 and the most representative subject against the 32 controls
# the atlas was built from, then against the 32 held-out patients.
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --ba-atlases BundleAtlasing_atlases --out results/validation --cohort control
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --ba-atlases BundleAtlasing_atlases --out results/validation --cohort patient

# Pairwise registration (Figure 10, Tables A.4, A.5, A.22): 32 controls in
# native space, 9 tracts, SLR, HSLR and BundleWarp.
python scripts/01_registration.py --data-root data/ppmi --out results/registration

# Tables and Figure 10.
python scripts/04_tables_figures.py --registration results/registration \
    --validation results/validation --out results/paper

# Figures 4 and 9.
python scripts/05_figure4_hslr_convergence.py --data-root data/ppmi --out results/paper
python scripts/06_figure9_repeated_registration.py --data-root data/ppmi --out results/paper
```

`results/paper/` then holds only the paper's items, named by their number:

| file | paper |
| --- | --- |
| `Figure_4_hslr_convergence.pdf` | Fig. 4, HSLR convergence (AF_L by default; `--tracts AF_L CST_L CCMid ML_L` for the paper's four rows) |
| `Figure_9_repeated_registration.pdf` | Fig. 9, repeated registration |
| `Figure_10_volume_change.pdf` | Fig. 10, volume change induced by registration |
| `Table_1_atlas_closeness_control.tex` | Table 1 |
| `Table_2_atlas_closeness_patient.tex` | Table 2 |
| `Table_A2_atlas_closeness_control_full.tex` | Table A.2 |
| `Table_A3_atlas_closeness_patient_full.tex` | Table A.3 |
| `Table_A4_registration_volume_time.tex` | Table A.4 |
| `Table_A5_registration_accuracy.tex` | Table A.5 |
| `Table_A22_registration_time.tex` | Table A.22 (reported for HCP in the paper; here for PPMI) |

**Building the atlas instead of downloading it.** Step 2 builds BA-PPMI-HC
from the controls; pass its output to step 3 with `--built` instead of
`--ba-atlases`:

```bash
python scripts/02_build_atlases.py --data-root data/ppmi --out results/atlases
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --built results/atlases --out results/validation_rebuilt --cohort control
```

**Number of registration pairs.** The paper registered 400 random pairs per
tract. That is on the order of 300 CPU-hours, so `01_registration.py` uses the
first 50 of the same pairs by default; add `--n-pairs 400` for the paper's
full run, or any other number.

**Resources.** About 20 GB of disk (16 GB of PPMI bundles, 1 GB for the
environment and the HCP-842 atlas) and less than 5 GB of memory. Run times
measured on one 24-core node (`--n-jobs 24`):

| step | time |
| --- | --- |
| fetch the PPMI data | about 40 min, depending on the connection |
| validation, per cohort | 1.5–2 h (most of it the most representative subject; `--no-best-subject` skips that column and takes minutes) |
| registration, 50 pairs | 45 min (400 pairs: about 6 h) |
| Figure 9 | 10 min |
| Figure 4 | 7 min per tract |
| building one atlas | a few minutes |

On a laptop the same steps take a few times longer. Every script takes
`--quick` or smaller options (`--tracts`, `--n-pairs`, `--max-subjects`) to
check a setup first.

**Figure 4 on a server.** FURY renders with OpenGL; on a machine without a
display run the script under `xvfb-run -a python scripts/05_...`.

## Measures

`src/ba_experiments/measures.py` defines every measure in one place:

- **BMD**, bundle minimum distance, reported in mm² as in the paper: it is
  `0.25 * (d1 + d2)^2`, where `d1` and `d2` are the mean distances from each
  bundle's streamlines to the nearest streamline of the other bundle (the
  form minimised by streamline linear registration). `bmd_linear` gives the
  same quantity in mm.
- **BMD-n**, BMD on the MDF divided by the mean streamline length.
- **BAdj**, bundle adjacency (DIPY's `ba_analysis`, 6 mm threshold).
- **Jaccard, Dice, overlap, overreach** on 1 mm voxel masks of the two bundles.
- **Volume, surface area, mean length, span** of a single bundle.

## Reproducibility notes

- Subject pairs and streamline subsets are drawn with fixed seeds, so every
  script gives the same result when run again. In step 3 each tract and each
  atlas is drawn with the same seed, so adding an atlas (e.g. HCP-1065) does
  not change the other columns.
- SLR and HSLR reproduce the paper's Figure 4 distances and Figure 9 curves
  exactly. BundleWarp starts with a random clustering step that DIPY does not
  seed; the scripts seed it, so their BundleWarp results are repeatable, but
  the paper's own BundleWarp curves in Figure 9 came from an unseeded run and
  differ slightly.
- `compute_atlas_bundle` does not yet take a seed, so atlases rebuilt from the
  same input differ slightly between runs (the streamline subsampling and the
  pairing tree are random). The published atlas is the one used in the paper.

## Licence

BSD 3-Clause, see [LICENSE](LICENSE).
