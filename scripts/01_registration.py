"""Pairwise registration comparison (SLR, HSLR and optionally BundleWarp).

For each tract, random pairs of subjects are registered with every method.
Each pair is scored on how well the two bundles align after registration and
on how much registration changed their geometry.

    python 01_registration.py --data-root data/ppmi --out results/registration
    python 01_registration.py --data-root data/ppmi --out results/quick --quick
    python 01_registration.py ... --n-pairs 400        # the paper's full run

Defaults are the paper's PPMI settings: the 32 healthy controls in native space
(``org_bundles``), SLR and HSLR (``--methods slr hslr bundlewarp``
adds BundleWarp), at most 400 streamlines per
bundle, 20 points per streamline, affine transformation. The paper used 400
random pairs per tract; the default is the first 50 of those pairs, which
takes hours instead of days (``--n-pairs 400`` for the paper's full run).

Writes ``pair_reg_<TRACT>.csv`` with one row per (pair, method):
    time                   registration time (s), wall clock in one worker
                           process; pairs run in parallel processes
    vol1 vol2 vol1r vol2r  voxel volume (mm^3) before and after registration
    len*, span*, surf*     mean length, endpoint span, surface area, likewise
    bmd ... overreach      alignment of the two registered bundles; overlap
                           and overreach are averaged over both directions
"""

import argparse
import os
import time

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from ba_experiments import measures
from ba_experiments.io import load_cohort, parse_tracts
from ba_experiments.paper import QUICK, QUICK_TRACTS, REGISTRATION, REGISTRATION_TRACTS
from ba_experiments.registration import METHODS, register_pair

PAIR_MEASURES = ["bmd", "bmd_norm", "ba", "jaccard", "dice", "overlap",
                 "overreach"]
GEOMETRY = {"vol": measures.volume_vox, "len": measures.mean_length,
            "span": measures.span, "surf": measures.surface_area_vox}


def score_pair(sub1, sub2, b1, b2, method, x0, seed):
    start = time.perf_counter()
    r1, r2 = register_pair(b1, b2, method, x0=x0, seed=seed)
    row = {"sub1": sub1, "sub2": sub2, "method": method,
           "time": time.perf_counter() - start}
    for name, func in GEOMETRY.items():
        row[f"{name}1"], row[f"{name}2"] = func(b1), func(b2)
        row[f"{name}1r"], row[f"{name}2r"] = func(r1), func(r2)
    for m in PAIR_MEASURES:
        row[m] = measures.compare(r1, r2, m, symmetric=True)
    return row


def random_pairs(n_subject, n_pairs, seed):
    """``n_pairs`` distinct subject pairs, drawn without replacement."""
    i, j = np.triu_indices(n_subject, k=1)
    order = np.random.RandomState(seed).permutation(len(i))[:n_pairs]
    return list(zip(i[order], j[order]))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--group", default=REGISTRATION["group"])
    p.add_argument("--space", default=REGISTRATION["space"])
    p.add_argument("--tracts", nargs="+")
    p.add_argument("--methods", nargs="+", default=REGISTRATION["methods"],
                   choices=METHODS)
    p.add_argument("--n-pairs", type=int, default=REGISTRATION["n_pairs"])
    p.add_argument("--n-stream", type=int, default=REGISTRATION["n_stream"])
    p.add_argument("--n-point", type=int, default=REGISTRATION["n_point"])
    p.add_argument("--x0", default=REGISTRATION["x0"])
    p.add_argument("--seed", type=int, default=REGISTRATION["pair_seed"])
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--quick", action="store_true",
                   help="Two tracts, 20 pairs, 200 streamlines: a short check.")
    a = p.parse_args()

    if a.quick:
        a.n_pairs, a.n_stream = QUICK["n_pairs"], QUICK["n_stream"]
    tracts = parse_tracts(a.tracts, QUICK_TRACTS if a.quick
                          else REGISTRATION_TRACTS)
    os.makedirs(a.out, exist_ok=True)
    print(f"{a.group} / {a.space}: {', '.join(tracts)}; methods "
          f"{', '.join(a.methods)}; {a.n_pairs} pairs", flush=True)

    for tract in tracts:
        rng = np.random.RandomState(REGISTRATION["stream_seed"])
        subjects, bundles, skipped = load_cohort(
            a.data_root, a.group, a.space, tract, n_stream=a.n_stream,
            n_point=a.n_point, rng=rng)
        if len(bundles) < 2:
            print(f"{tract}: fewer than 2 subjects, skipped")
            continue
        pairs = random_pairs(len(bundles), a.n_pairs, a.seed)
        print(f"{tract}: {len(bundles)} subjects ({len(skipped)} skipped), "
              f"{len(pairs)} pairs", flush=True)

        rows = []
        for method in a.methods:
            start = time.perf_counter()
            # separate processes, not threads: HSLR holds the GIL for much of
            # its run, so threads would serialise it and inflate its "time"
            rows += Parallel(n_jobs=a.n_jobs)(
                delayed(score_pair)(subjects[i], subjects[j], bundles[i],
                                    bundles[j], method, a.x0, k)
                for k, (i, j) in enumerate(pairs))
            print(f"  {method}: {time.perf_counter() - start:.0f} s", flush=True)

        out = os.path.join(a.out, f"pair_reg_{tract}.csv")
        pd.DataFrame(rows).to_csv(out, index=False)
        print(f"  wrote {out}", flush=True)


if __name__ == "__main__":
    main()
