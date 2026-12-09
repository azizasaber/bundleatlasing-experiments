"""Score atlases by how close they are to every bundle of a cohort.

    python 03_validate_atlases.py --data-root data/ppmi \
        --built results/atlases --out results/validation --cohort control
    python 03_validate_atlases.py ... --cohort patient     # held-out group
    python 03_validate_atlases.py ... --atlas HCP-1065=path/to/hcp1065

Atlases compared (columns of the result tables):
    HCP-842        DIPY's 30-bundle HCP-842 atlas (downloaded if needed)
    --atlas L=DIR  any other atlas, one <TRACT>.trk per tract; the paper's
                   tables have a column for --atlas HCP-1065=DIR, left
                   empty ('--') when it is not given
    --ba-atlases DIR  the published BA-PPMI-HC atlas (figshare folder)
    --built DIR    every atlas folder written by 02_build_atlases.py;
                   control/hslr is labelled BA-PPMI-HC, patient/hslr BA-PPMI-PD
    best_pop       the most representative single subject: the subject whose
                   bundle is, on average, closest to all other subjects

Each subject's bundle is compared with each atlas in the common MNI space
(``rec_bundles``); there is no further registration. Bundles are capped at
2000 streamlines of 20 points, as in the paper. For the directed measures,
overlap is the fraction of the subject's voxels the atlas covers and
overreach is the atlas volume outside the subject, relative to the subject.

Streamline subsets are drawn with the same seed for every tract and atlas,
so adding or removing an atlas does not change the other columns.

Writes into ``<out>/<cohort>/``:
    summary_<measure>.csv  one row per tract, ``mean+-std`` per atlas
    per_subject.csv        every value, for paired tests
"""

import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from ba_experiments import measures
from ba_experiments.data import hcp842_bundles_dir, reference_bundle
from ba_experiments.io import load_bundle, load_cohort, parse_tracts
from ba_experiments.paper import (ATLAS_TRACTS, QUICK_TRACTS, VALIDATION)

GROUP_LABEL = {"control": "HC", "patient": "PD"}


def built_atlases(root):
    """{label: folder} for the folders written by 02_build_atlases.py."""
    found = {}
    if not root or not os.path.isdir(root):
        return found
    for name in sorted(os.listdir(root)):
        parts = name.split("_")
        if len(parts) < 3 or not os.path.isdir(os.path.join(root, name)):
            continue
        group, method = parts[0], parts[-1]
        tag = GROUP_LABEL.get(group, group)
        label = (f"BA-PPMI-{tag}" if method == "hslr"
                 else f"BA-PPMI-{tag}-{method.upper()}")
        found[label] = os.path.join(root, name)
    return found


def published_atlases(root):
    """{label: folder} for the published atlas used in the paper's tables:
    BA-PPMI-HC, built from the healthy controls in MNI space."""
    folder = os.path.join(root, "PPMI", "mni_space", "control_rec_bundles_hslr")
    return {"BA-PPMI-HC": folder} if os.path.isdir(folder) else {}


def fmt(values, decimals):
    values = np.asarray(values, float)
    values = values[~np.isnan(values)]
    if values.size == 0:
        return np.nan
    return f"{values.mean():.{decimals}f}+-{values.std():.{decimals}f}"


def best_subject(bundles, measure, n_jobs):
    """Scores of the most representative subject against all others."""
    n = len(bundles)
    D = np.full((n, n), np.nan)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    vals = Parallel(n_jobs=n_jobs, prefer="threads")(
        delayed(measures.compare)(bundles[i], bundles[j], measure,
                                  symmetric=True) for i, j in pairs)
    for (i, j), v in zip(pairs, vals):
        D[i, j] = D[j, i] = v
    mean = np.nanmean(D, axis=0)
    pick = (np.nanargmax(mean) if measures.HIGHER_IS_BETTER[measure]
            else np.nanargmin(mean))
    return D[pick]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--cohort", default="control",
                   help="Group whose subjects are scored.")
    p.add_argument("--built", help="Output folder of 02_build_atlases.py.")
    p.add_argument("--ba-atlases", metavar="DIR",
                   help="The published BundleAtlasing atlases (unpacked "
                        "figshare folder): adds BA-PPMI-HC.")
    p.add_argument("--atlas", action="append", default=[],
                   metavar="LABEL=DIR", help="Extra reference atlas.")
    p.add_argument("--no-hcp842", action="store_true")
    p.add_argument("--no-best-subject", action="store_true",
                   help="Skip best_pop (quadratic in the number of subjects).")
    p.add_argument("--tracts", nargs="+")
    p.add_argument("--measures", nargs="+", default=VALIDATION["measures"],
                   choices=list(measures.MEASURES))
    p.add_argument("--max-subjects", type=int)
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--quick", action="store_true")
    a = p.parse_args()

    tracts = parse_tracts(a.tracts, QUICK_TRACTS if a.quick else ATLAS_TRACTS)
    atlases = {} if a.no_hcp842 else {"HCP-842": hcp842_bundles_dir()}
    for spec in a.atlas:
        label, _, folder = spec.partition("=")
        atlases[label] = folder
    if a.ba_atlases:
        published = published_atlases(a.ba_atlases)
        if not published:
            raise SystemExit(f"No BundleAtlasing atlases found in "
                             f"{a.ba_atlases}")
        atlases.update(published)
    atlases.update(built_atlases(a.built))
    print(f"cohort {a.cohort}; atlases: {', '.join(atlases)}", flush=True)

    out = os.path.join(a.out, a.cohort)
    os.makedirs(out, exist_ok=True)
    load = {"n_stream": VALIDATION["n_stream"],
            "n_point": VALIDATION["n_point"]}

    def rng():
        return np.random.RandomState(VALIDATION["seed"])
    summary = defaultdict(list)
    per_subject = []

    for tract in tracts:
        subjects, bundles, skipped = load_cohort(
            a.data_root, a.cohort, VALIDATION["space"], tract,
            min_streamlines=VALIDATION["min_streamlines"], rng=rng(), **load)
        subjects, bundles = subjects[:a.max_subjects], bundles[:a.max_subjects]
        print(f"{tract}: {len(bundles)} subjects ({len(skipped)} skipped)",
              flush=True)
        rows = {m: {"Bundle": tract} for m in a.measures}

        if not a.no_best_subject and len(bundles) > 2:
            for m in a.measures:
                rows[m]["best_pop"] = fmt(best_subject(bundles, m, a.n_jobs),
                                          1 if m.startswith("bmd") else 3)

        for label, folder in atlases.items():
            path = reference_bundle(folder, tract)
            atlas = load_bundle(path, rng=rng(), **load) if path else None
            for m in a.measures:
                if atlas is None:
                    rows[m][label] = np.nan
                    continue
                values = Parallel(n_jobs=a.n_jobs, prefer="threads")(
                    delayed(measures.compare)(b, atlas, m) for b in bundles)
                rows[m][label] = fmt(values, 1 if m.startswith("bmd") else 3)
                per_subject += [{"bundle": tract, "cohort": a.cohort,
                                 "subject": s, "atlas": label, "measure": m,
                                 "value": v} for s, v in zip(subjects, values)]
            print(f"  {label}: {'done' if atlas is not None else 'no bundle'}",
                  flush=True)

        for m in a.measures:
            summary[m].append(rows[m])
            pd.DataFrame(summary[m]).to_csv(
                os.path.join(out, f"summary_{m}.csv"), index=False)
        pd.DataFrame(per_subject).to_csv(os.path.join(out, "per_subject.csv"),
                                         index=False)
    print(f"Results in {out}")


if __name__ == "__main__":
    main()
