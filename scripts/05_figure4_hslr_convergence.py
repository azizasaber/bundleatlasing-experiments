"""Figure 4: HSLR registration convergence.

Two bundles of one tract are centred and registered with HSLR ten times in a
row (swapping them after each registration). The figure shows them before
centring (Initial), after centring (Stage 0), after 2, 4 and 8 registrations
and after the last one (Final), with the inter-bundle distance under each
panel: the mean distance from every point of bundle 1 to the nearest point
of bundle 2, in mm.

    python 05_figure4_hslr_convergence.py --data-root data/ppmi --out results/paper
    python 05_figure4_hslr_convergence.py ... --tracts AF_L CST_L CCMid ML_L

As in the paper, the two bundles are the same tract of PPMI healthy control
3805, in its native space (``org_bundles``, bundle 1) and in MNI space
(``rec_bundles``, bundle 2); 500 streamlines of 20 points drawn with seed 10.
The paper's figure has AF_L, CST_L, CCMid and ML_L; the default is AF_L
(ML_L is not among the tracts fetched by 00_fetch_data.py by default).
``--subject2`` takes bundle 2 from another subject.

Rendering needs FURY 0.x (``pip install -e .[figures]``) and a display or an
off-screen OpenGL; on a headless Linux server run it under ``xvfb-run``.

Writes ``Figure_4_hslr_convergence.pdf``.
"""

import argparse
import math
import os
import tempfile

import matplotlib
import numpy as np
from dipy.tracking.streamline import center_streamlines
from scipy.spatial import cKDTree

matplotlib.use("Agg")
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt  # noqa: E402

from ba_experiments.io import bundle_file, load_bundle  # noqa: E402
from ba_experiments.paper import CONVERGENCE, VIEW  # noqa: E402
from ba_experiments.registration import register_pair  # noqa: E402

# Rendering and layout of the paper's figure.
COLOR1, COLOR2 = "#F23399", "#4073E6"     # bundle 1 fuchsia, bundle 2 cobalt
FINAL_EDGE, EDGE, INK = "#5B4B9E", "#3C3C40", "#FFFFFF"
CELL_PX, TUBE, OPACITY, MARGIN, VIEW_ANGLE = 1500, 0.55, 0.90, 0.06, 30.0
PANEL_IN, DPI = 2.3, 240
VIEW_LABEL = {"left": "Left lateral", "right": "Right lateral",
              "anterior": "Anterior", "posterior": "Posterior",
              "superior": "Superior", "inferior": "Inferior"}


def mean_min_distance(bundle1, bundle2):
    """Mean distance from each point of bundle1 to the nearest of bundle2."""
    d, _ = cKDTree(np.vstack(bundle2)).query(np.vstack(bundle1))
    return float(d.mean())


def stages(bundle1, bundle2, n_iter, keep, x0):
    """{stage: (bundle1, bundle2)} for 'initial' and the registrations in
    ``keep`` (0 = centred, before any registration)."""
    out = {"initial": (bundle1, bundle2)}
    b1, b2 = center_streamlines(bundle1)[0], center_streamlines(bundle2)[0]
    if 0 in keep:
        out[0] = (b1, b2)
    for i in range(1, n_iter + 1):
        b1, b2 = register_pair(b1, b2, "hslr", x0=x0)
        b1, b2 = list(b2), list(b1)
        if i in keep:
            out[i] = (b1, b2)
        print(f"    HSLR {i}/{n_iter}", flush=True)
    return out


def camera(points, view):
    """Camera looking at all the points from ``view``, as in the paper."""
    lo, hi = points.min(0), points.max(0)
    focal, (dx, dy, dz) = (lo + hi) / 2, hi - lo
    extent = {"left": max(dy, dz), "right": max(dy, dz),
              "anterior": max(dx, dz), "posterior": max(dx, dz),
              "superior": max(dx, dy), "inferior": max(dx, dy)}[view]
    d = extent * (1 + 2 * MARGIN) / (2 * math.tan(math.radians(VIEW_ANGLE / 2)))
    offset, up = {"left": ((-d, 0, 0), (0, 0, 1)),
                  "right": ((d, 0, 0), (0, 0, 1)),
                  "anterior": ((0, d, 0), (0, 0, 1)),
                  "posterior": ((0, -d, 0), (0, 0, 1)),
                  "superior": ((0, 0, d), (0, 1, 0)),
                  "inferior": ((0, 0, -d), (0, 1, 0))}[view]
    return tuple(focal + offset), tuple(focal), up


def hex_rgb(h):
    return tuple(int(h[i:i + 2], 16) / 255 for i in (1, 3, 5))


def render(bundle1, bundle2, cam, path):
    from fury import actor, window

    scene = window.Scene()
    scene.background((0, 0, 0))
    for bundle, color in ((bundle1, COLOR1), (bundle2, COLOR2)):
        colors = np.tile(hex_rgb(color), (len(bundle), 1))
        scene.add(actor.streamtube(bundle, colors=colors, opacity=OPACITY,
                                   linewidth=TUBE))
    scene.set_camera(position=cam[0], focal_point=cam[1], view_up=cam[2])
    scene.GetActiveCamera().SetViewAngle(VIEW_ANGLE)
    scene.reset_clipping_range()
    window.record(scene=scene, out_path=path, size=(CELL_PX, CELL_PX),
                  reset_camera=False)
    scene.clear()


def render_tract(pairs, view, folder, tract):
    """Render every stage with one camera; returns {stage: png path}."""
    # each stage's pair is shifted by one common vector so that it sits in
    # the middle of its panel; this changes neither the distance between the
    # two bundles nor their size
    centred = {}
    for key, (b1, b2) in pairs.items():
        pts = np.vstack([np.vstack(b1), np.vstack(b2)])
        shift = -(pts.min(0) + pts.max(0)) / 2
        centred[key] = ([s + shift for s in b1], [s + shift for s in b2])
    cam = camera(np.vstack([np.vstack(b) for pair in centred.values()
                            for b in pair]), view)
    paths = {}
    for key, (b1, b2) in centred.items():
        paths[key] = os.path.join(folder, f"{tract}_{key}.png")
        render(b1, b2, cam, paths[key])
    return paths


def compose(rows, columns, path):
    """rows: [(tract, view, {stage: png}, {stage: distance})]."""
    lab_w, head_h, ann_h, key_h, mar = 0.72, 0.62, 0.56, 0.52, 0.16
    W = lab_w + len(columns) * PANEL_IN + mar
    H = head_h + len(rows) * (PANEL_IN + ann_h) + key_h + mar
    fig = plt.figure(figsize=(W, H), facecolor="black")
    for j, (_, title) in enumerate(columns):
        fig.text((lab_w + (j + 0.5) * PANEL_IN) / W, 1 - head_h / H * 0.46,
                 title, ha="center", va="center", color=INK, fontsize=22,
                 fontweight="bold")
    for i, (tract, view, pngs, dist) in enumerate(rows):
        y0 = 1 - (head_h + i * (PANEL_IN + ann_h) + PANEL_IN) / H
        ymid = y0 + PANEL_IN / H * 0.5
        name = tract[:-2] + f" ({tract[-1]})" if tract[-2:] in ("_L", "_R") \
            else tract
        fig.text(lab_w / W * 0.34, ymid, name, ha="center", va="center",
                 color=INK, fontsize=16, fontweight="bold", rotation=90)
        fig.text(lab_w / W * 0.76, ymid, VIEW_LABEL[view], ha="center",
                 va="center", color=INK, fontsize=11, style="italic",
                 alpha=0.72, rotation=90)
        prev = None
        for j, (key, _) in enumerate(columns):
            ax = fig.add_axes([(lab_w + j * PANEL_IN) / W, y0, PANEL_IN / W,
                               PANEL_IN / H])
            ax.imshow(plt.imread(pngs[key]), interpolation="lanczos")
            ax.set_xticks([])
            ax.set_yticks([])
            final = j == len(columns) - 1
            for spine in ax.spines.values():
                spine.set_color(FINAL_EDGE if final else EDGE)
                spine.set_linewidth(1.6 if final else 0.8)
            d = dist[key]
            if prev is None:
                text = f"{d:.1f} mm"
            else:
                arrow = "↓" if prev > d else ("↑" if prev < d else "→")
                text = f"{d:.1f} mm  ({arrow}{abs(prev - d):.1f})"
            fig.text((lab_w + (j + 0.5) * PANEL_IN) / W, y0 - 0.32 / H, text,
                     ha="center", va="center", color=INK, fontsize=15)
            prev = d
    yk = (key_h * 0.45 + mar) / H
    for k, (color, label) in enumerate(((COLOR1, "bundle 1"),
                                        (COLOR2, "bundle 2"))):
        x = (lab_w + 2.2 + k * 2.0) / W
        fig.patches.append(plt.Rectangle((x, yk), 0.15 / W, 0.15 / H,
                                         transform=fig.transFigure,
                                         facecolor=color, edgecolor="none"))
        fig.text(x + 0.25 / W, yk + 0.075 / H, label, ha="left", va="center",
                 color=INK, fontsize=14)
    fig.text(1 - mar / W, yk + 0.075 / H,
             "values below each panel: distance mm ($\\Delta$ vs previous "
             "stage)", ha="right", va="center", color=INK, fontsize=14,
             alpha=0.75)
    fig.savefig(path, dpi=DPI, facecolor="black")
    plt.close(fig)
    print("wrote", path)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--tracts", nargs="+", default=CONVERGENCE["tracts"])
    p.add_argument("--group", default=CONVERGENCE["group"])
    p.add_argument("--subject", default=CONVERGENCE["subject"],
                   help="Subject of bundle 1 (native space).")
    p.add_argument("--subject2",
                   help="Subject of bundle 2 (MNI space); default: the same "
                        "subject as bundle 1, as in the paper.")
    p.add_argument("--n-iter", type=int, default=CONVERGENCE["n_iter"])
    p.add_argument("--stages", nargs="+", type=int,
                   default=CONVERGENCE["stages"],
                   help="Registrations to show after Initial; the last one "
                        "is labelled Final.")
    p.add_argument("--n-stream", type=int, default=CONVERGENCE["n_stream"])
    p.add_argument("--seed", type=int, default=CONVERGENCE["seed"])
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    keep = sorted(set(a.stages))
    columns = [("initial", "Initial")] + \
        [(k, "Final" if k == keep[-1] else f"Stage {k}") for k in keep]
    rows = []
    with tempfile.TemporaryDirectory(prefix="fig4_") as tmp:
        for tract in a.tracts:
            second = a.subject2 or a.subject
            print(f"{tract}: {a.subject} native, {second} MNI", flush=True)
            rng = np.random.RandomState(a.seed)
            bundles = []
            for subject, space in ((a.subject, "org_bundles"),
                                   (second, "rec_bundles")):
                path = bundle_file(a.data_root, a.group, subject, space,
                                   tract)
                if path is None:
                    raise SystemExit(f"No {tract} in {space} for {subject}")
                bundles.append(load_bundle(path, n_stream=a.n_stream,
                                           n_point=CONVERGENCE["n_point"],
                                           rng=rng))
            pairs = stages(*bundles, a.n_iter, keep, CONVERGENCE["x0"])
            dist = {k: mean_min_distance(*pair) for k, pair in pairs.items()}
            print("  distance (mm): " + ", ".join(
                f"{k}: {d:.2f}" for k, d in dist.items()), flush=True)
            view = VIEW.get(tract, "left")
            rows.append((tract, view, render_tract(pairs, view, tmp, tract),
                         dist))
        compose(rows, columns,
                os.path.join(a.out, "Figure_4_hslr_convergence.pdf"))


if __name__ == "__main__":
    main()
