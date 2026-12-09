"""Figure 9: cumulative geometric change under repeated registration.

Two subjects' bundles of the same tract are centred and registered ten times
in a row with each method, alternating which bundle is moved. After every
registration the pair is scored on BMD, Jaccard, mean streamline length and
mean bundle volume. SLR shrinks the bundles, BundleWarp enlarges them, HSLR
leaves them unchanged.

    python 06_figure9_repeated_registration.py --data-root data/ppmi \
        --out results/paper

Defaults are the paper's: healthy controls 3805 and 3806 of PPMI in MNI space
(``rec_bundles``), AF_R, AF_L and CCMid, 200 streamlines of 20 points drawn
with seed 10, affine SLR and HSLR, and BundleWarp. With these settings the SLR
and HSLR curves are those of the paper. The BundleWarp curves differ slightly
from the paper's: BundleWarp's clustering step was not seeded when the paper's
figure was made; it is seeded here, so repeated runs give the same figure.

Writes ``Figure_9_repeated_registration.pdf``.
"""

import argparse
import os

import matplotlib
import numpy as np
from dipy.tracking.streamline import center_streamlines

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ba_experiments import measures  # noqa: E402
from ba_experiments.io import bundle_file, load_bundle  # noqa: E402
from ba_experiments.paper import (METHOD_COLOR, METHOD_LABEL,  # noqa: E402
                                  REPEATED)
from ba_experiments.registration import METHODS, register_pair  # noqa: E402

PANELS = [("bmd", "BMD (mm²)"), ("jaccard", "Jaccard"),
          ("length", "Bundle length (mm)"),
          ("volume", r"Bundle volume (cm$^3$)")]


def pretty(tract):
    """AF_L -> 'AF (L)', as in the paper's figures."""
    for side in ("L", "R"):
        if tract.endswith("_" + side):
            return f"{tract[:-2]} ({side})"
    return tract.replace("_", " ")


def score(b1, b2):
    return {"bmd": measures.bmd(b1, b2),
            "jaccard": measures.jaccard(b1, b2),
            "length": (measures.mean_length(b1) + measures.mean_length(b2)) / 2,
            "volume": (measures.volume_vox(b1) + measures.volume_vox(b2))
            / 2 / 1000}


def repeated(b1, b2, method, n_iter, x0):
    """Register ``n_iter`` times, swapping the two bundles after each."""
    curves = {k: [v] for k, v in score(b1, b2).items()}
    for i in range(n_iter):
        b1, b2 = register_pair(b1, b2, method, x0=x0, seed=i)
        b1, b2 = list(b2), list(b1)
        for k, v in score(b1, b2).items():
            curves[k].append(v)
        print(f"    {method} {i + 1}/{n_iter}", flush=True)
    return curves


def plot(results, tracts, n_iter, path):
    x = np.arange(n_iter + 1)
    fig, axes = plt.subplots(len(tracts), len(PANELS),
                             figsize=(3.3 * len(PANELS), 2.7 * len(tracts)),
                             squeeze=False)
    for r, tract in enumerate(tracts):
        for c, (key, title) in enumerate(PANELS):
            ax = axes[r][c]
            for method, curves in results[tract].items():
                ax.plot(x, curves[key], marker="o", ms=4,
                        color=METHOD_COLOR[method], label=METHOD_LABEL[method])
            ax.grid(True, alpha=0.4)
            if r == 0:
                ax.set_title(title, fontsize=11, weight="bold")
            if r == len(tracts) - 1:
                ax.set_xlabel("# Registration", fontsize=9)
            if c == 0:
                ax.set_ylabel(pretty(tract), fontsize=11, weight="bold")
    axes[0][0].legend(fontsize=9, loc="best")
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", pad_inches=0.1, dpi=300)
    plt.close(fig)
    print("wrote", path)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--group", default=REPEATED["group"])
    p.add_argument("--subjects", nargs=2, default=REPEATED["subjects"])
    p.add_argument("--space", default=REPEATED["space"])
    p.add_argument("--tracts", nargs="+", default=REPEATED["tracts"])
    p.add_argument("--methods", nargs="+", default=REPEATED["methods"],
                   choices=METHODS)
    p.add_argument("--n-iter", type=int, default=REPEATED["n_iter"])
    p.add_argument("--n-stream", type=int, default=REPEATED["n_stream"])
    p.add_argument("--n-point", type=int, default=REPEATED["n_point"])
    p.add_argument("--seed", type=int, default=REPEATED["seed"])
    p.add_argument("--x0", default=REPEATED["x0"])
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    paths = {(t, s): bundle_file(a.data_root, a.group, s, a.space, t)
             for t in a.tracts for s in a.subjects}
    missing = [f"{t} of {s}" for (t, s), p in paths.items() if p is None]
    if missing:
        raise SystemExit(f"Missing in {a.data_root}/{a.group}/<subject>/"
                         f"{a.space}: {', '.join(missing)}")

    results = {}
    for tract in a.tracts:
        print(f"{tract}: {a.subjects[0]} and {a.subjects[1]}", flush=True)
        rng = np.random.RandomState(a.seed)
        bundles = []
        for subject in a.subjects:
            b = load_bundle(paths[tract, subject], n_stream=a.n_stream,
                            n_point=a.n_point, rng=rng)
            bundles.append(center_streamlines(b)[0])
        results[tract] = {m: repeated(*bundles, m, a.n_iter, a.x0)
                          for m in a.methods}
    plot(results, a.tracts, a.n_iter,
         os.path.join(a.out, "Figure_9_repeated_registration.pdf"))


if __name__ == "__main__":
    main()
