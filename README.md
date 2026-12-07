# BundleAtlasing experiments

Code to reproduce the experiments of

> A. Saber Jabdaragh, D. Romero-Bascones, J. S. Park, S. Chigurupati,
> S. Koudoro, B. Q. Chandio, E. Garyfallidis.
> *BundleAtlasing: an automatic tool for creating atlases of bundles.*
> (submitted to Medical Image Analysis)

BundleAtlasing builds a white matter atlas directly in streamline space:
subject bundles are registered to each other and combined pairwise up a binary
tree, so the atlas is itself a bundle of streamlines. The method is part of
DIPY (`dipy.atlasing.bundles.compute_atlas_bundle`). This repository holds
the experiments around it, run end to end on public data:

| step | script | what it does |
| --- | --- | --- |
| 0 | `00_fetch_data.py` | downloads the PPMI bundles and the HCP-842 atlas |
| 1 | `01_registration.py` | pairwise registration with SLR, HSLR (and BundleWarp) |
| 2 | `02_build_atlases.py` | builds the atlases with DIPY's BundleAtlasing |
| 3 | `03_validate_atlases.py` | scores atlases against every subject of a cohort |
| 4 | `04_tables_figures.py` | turns the results into the paper's PPMI tables and figure |

## Installation

Python 3.10 or newer. The atlasing module and halfway registration are not in
a DIPY release yet, so DIPY is installed from the pull request that adds them
([dipy/dipy#4307](https://github.com/dipy/dipy/pull/4307)), pinned to one
commit in `pyproject.toml`. Building DIPY from source needs a C compiler.

```bash
git clone https://github.com/azizasaber/bundleatlasing-experiments
cd bundleatlasing-experiments
python -m venv .venv && source .venv/bin/activate   # or a conda env
pip install -e ".[test]"
pytest tests                                        # about 2 minutes
```

The test runs every step on DIPY's small example bundles (5 subjects), so it
checks the installation without downloading the PPMI data.

## Data

**PPMI.** The DIPY Processed PPMI Data Derivatives
([doi:10.35092/yhjc.12033390](https://doi.org/10.35092/yhjc.12033390),
CC BY 4.0) contain 30 tracts extracted with RecoBundles for 32 healthy controls
and 32 Parkinson's disease patients, in MNI ICBM-2009a space (`rec_bundles`)
and in each subject's native space (`org_bundles`). The archive is a single
31.7 GB file; the fetch script streams it and writes only the tracts it needs:

```bash
python scripts/00_fetch_data.py --out data/ppmi
```

**HCP-842.** The 30-bundle HCP-842 atlas
([doi:10.6084/m9.figshare.12089652](https://doi.org/10.6084/m9.figshare.12089652))
is downloaded by DIPY into `~/.dipy` on first use.

**HCP-1065** (Yeh, 2022) is not redistributed here. To include it, download it
from [brain.labsolver.org](https://brain.labsolver.org/hcp_trk_atlas.html),
convert to one `<TRACT>.trk` per tract, and pass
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
options are needed beyond the paths. `--n-jobs` sets the number of threads.

```bash
# 1. Registration: 32 controls, native space, 400 random pairs, 9 tracts.
python scripts/01_registration.py --data-root data/ppmi --out results/registration

# 2. Atlases: BA-PPMI-HC (controls, MNI space, HSLR), 6 tracts.
python scripts/02_build_atlases.py --data-root data/ppmi --out results/atlases

# 3. Validation: the controls the atlas was built from, then the held-out
#    Parkinson's patients.
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --built results/atlases --out results/validation --cohort control
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --built results/atlases --out results/validation --cohort patient

# 4. Tables and figure.
python scripts/04_tables_figures.py --registration results/registration \
    --validation results/validation --out results/paper
```

| output | paper |
| --- | --- |
| `tab_reg_ppmi.tex` | pairwise registration on PPMI (BMD, Jaccard) |
| `tab_reg_vol_ppmi.tex` | mean pair volume and registration time |
| `vol_change_ppmi.pdf` | volume change induced by registration |
| `tab_ppmi_atlas_control.tex`, `tab_ppmi_atlas_patient.tex` | atlas closeness to the PPMI controls and patients |

**Run time.** Registration is the slow step: without clustering, one HSLR of
two 400-streamline bundles takes about 3 minutes on one core, so the full
experiment (9 tracts × 400 pairs × 2 methods) is on the order of 300 CPU-hours
and is meant for a cluster. Building one 32-subject atlas takes minutes.
Validation takes a few hours per cohort on one core, most of it in finding
the most representative subject (all subject pairs); `--no-best-subject`
skips that column. Every script takes `--quick`, which runs two tracts
on a few subjects or pairs, to check a setup before the full run.

**Pre-built atlases.** The atlases from the paper (BA-PPMI-HC, BA-PPMI-PD and
the HCP atlas BA-HCP; 29 tracts each, no vermis) are available at
[doi:10.6084/m9.figshare.35243938](https://doi.org/10.6084/m9.figshare.35243938). To score them without building, unpack the archive and
pass its folder to step 3:

```bash
python scripts/03_validate_atlases.py --data-root data/ppmi \
    --ba-atlases BundleAtlasing_atlases --out results/validation --cohort control
```

Step 4 then writes the tables with BA-HCP as an extra column. The archive also
holds native-space PPMI atlases, which the scripts do not use.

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

- Subject pairs and streamline subsets are drawn with fixed seeds, so
  registration and validation are deterministic for a given input.
- `compute_atlas_bundle` does not yet take a seed, so atlases rebuilt from the
  same input differ slightly between runs (the streamline subsampling and the
  pairing tree are random). In the paper's ADNI3 experiment, rebuilding with
  different random seeds changed atlas volume by at most 3%.
- Numbers can differ slightly from the paper because the paper's random pairs
  were drawn from a different subject ordering.

## Licence

BSD 3-Clause, see [LICENSE](LICENSE).
