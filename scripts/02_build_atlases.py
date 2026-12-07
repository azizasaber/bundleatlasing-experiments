"""Build bundle atlases with DIPY's BundleAtlasing.

One atlas per (group, tract, registration method), written to
``<out>/<group>_<space>_<method>/<TRACT>.trk``:

    python 02_build_atlases.py --data-root data/ppmi --out results/atlases
    python 02_build_atlases.py ... --groups control patient --methods hslr slr
    python 02_build_atlases.py ... --quick

Defaults are the paper's PPMI settings: the healthy controls (BA-PPMI-HC) in
MNI space (``rec_bundles``), HSLR, rlap combination with the MDF distance,
QuickBundles threshold 4 mm, d_max 300, at most 2000 streamlines per bundle.

The construction is ``dipy.atlasing.bundles.compute_atlas_bundle``; this script
only selects the subjects and gives every atlas a predictable path. Any cohort
in the layout ``<data_root>/<group>/<subject>/<space>/<bundle file>`` works.
"""

import argparse
import json
import logging
import os
import shutil
import tempfile
import time

import pandas as pd
from dipy.atlasing.bundles import compute_atlas_bundle

from ba_experiments.io import file_stem, list_subjects, parse_tracts
from ba_experiments.paper import ATLAS, ATLAS_TRACTS, QUICK, QUICK_TRACTS


def build_one(in_dir, participants, space, tract, method, settings, dest):
    """Run the builder in a scratch folder and move the atlas to ``dest``."""
    stem = file_stem(tract, space)
    # scratch in the system temp folder: the builder nests several levels
    # below it, which can exceed the Windows path limit inside deep folders
    with tempfile.TemporaryDirectory(prefix="ba_") as scratch:
        compute_atlas_bundle(
            in_dir=in_dir, subjects=participants, mid_path=space,
            bundle_names=[stem], out_dir=scratch, reg_method=method,
            n_stream_min=settings["n_stream_min"],
            n_stream_max=settings["n_stream_max"],
            n_point=settings["n_point"], x0=settings["x0"],
            distance=settings["distance"], comb_method=settings["comb_method"],
            d_max=settings["d_max"], qbx_thr=settings["qbx_thr"])
        (run,) = [d for d in os.listdir(scratch)
                  if d.startswith("bundle_atlasing_")]
        shutil.move(os.path.join(scratch, run, f"{stem}.trk"), dest)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--groups", nargs="+", default=["control"])
    p.add_argument("--space", default=ATLAS["space"])
    p.add_argument("--tracts", nargs="+")
    p.add_argument("--methods", nargs="+", default=[ATLAS["reg_method"]],
                   choices=["slr", "hslr", "bundlewarp"])
    for key in ("n_stream_max", "d_max", "qbx_thr"):
        p.add_argument("--" + key.replace("_", "-"), type=float
                       if key == "d_max" else int, default=ATLAS[key])
    p.add_argument("--max-subjects", type=int,
                   help="Use only the first N subjects of each group.")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--quick", action="store_true",
                   help="Two tracts, 8 subjects, 500 streamlines.")
    a = p.parse_args()
    logging.basicConfig(level=logging.WARNING,
                        format="%(asctime)s %(levelname)s %(message)s")

    if a.quick:
        a.n_stream_max = QUICK["n_stream_max"]
        a.max_subjects = a.max_subjects or QUICK["max_subjects"]
    tracts = parse_tracts(a.tracts, QUICK_TRACTS if a.quick else ATLAS_TRACTS)
    settings = {**ATLAS, "n_stream_max": a.n_stream_max, "d_max": a.d_max,
                "qbx_thr": a.qbx_thr}

    for group in a.groups:
        in_dir = os.path.join(a.data_root, group)
        subjects = list_subjects(a.data_root, group)[:a.max_subjects]
        for method in a.methods:
            folder = os.path.join(a.out, f"{group}_{a.space}_{method}")
            os.makedirs(folder, exist_ok=True)
            # a sorted participant list, so the input order does not depend
            # on the file system
            participants = os.path.join(folder, "participants.tsv")
            pd.DataFrame({"participant": subjects}).to_csv(
                participants, sep="\t", index=False)
            with open(os.path.join(folder, "settings.json"), "w") as f:
                json.dump({**settings, "reg_method": method, "group": group,
                           "space": a.space, "n_subjects": len(subjects)},
                          f, indent=2)

            for tract in tracts:
                dest = os.path.join(folder, f"{tract}.trk")
                if os.path.exists(dest) and not a.overwrite:
                    print(f"{group} {method} {tract}: exists, skipped")
                    continue
                start = time.perf_counter()
                try:
                    build_one(in_dir, participants, a.space, tract, method,
                              settings, dest)
                except Exception as exc:  # keep going with the other tracts
                    print(f"{group} {method} {tract}: FAILED ({exc})")
                    continue
                print(f"{group} {method} {tract}: "
                      f"{(time.perf_counter() - start) / 60:.1f} min -> {dest}",
                      flush=True)


if __name__ == "__main__":
    main()
