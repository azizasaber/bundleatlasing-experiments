"""Turn the results into the paper's PPMI tables and figure.

    python 04_tables_figures.py --registration results/registration \
        --validation results/validation --out results/paper

Writes, from whichever inputs are given:
    tab_reg_ppmi.tex         BMD and Jaccard after SLR and HSLR
    tab_reg_vol_ppmi.tex     mean pair volume and registration time
    vol_change_ppmi.pdf      signed bundle-volume change per pair
    tab_ppmi_atlas_<cohort>.tex   atlas closeness, one per scored cohort
and a ``.csv`` next to every table with the same numbers.
"""

import argparse
import glob
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ba_experiments.measures import HIGHER_IS_BETTER  # noqa: E402
from ba_experiments.paper import DISPLAY_NAME, METHOD_LABEL  # noqa: E402

METHOD_COLOR = {"slr": "#d1495b", "hslr": "#2a7de1", "bundlewarp": "#3a9e5f"}
ATLAS_MEASURES = [("ba", "Bundle adjacency"), ("bmd", "BMD (mm$^2$)"),
                  ("jaccard", "Jaccard"), ("overreach", "Overreach")]
ATLAS_ORDER = ["best_pop", "HCP-842", "HCP-1065", "BA-HCP", "BA-PPMI-HC",
               "BA-PPMI-PD"]
ATLAS_HEADER = {"best_pop": "Most repr."}


def tex_name(tract):
    return DISPLAY_NAME.get(tract, tract).replace("_", r"\_")


def pm(mean, std, decimals):
    return f"{mean:.{decimals}f}$\\pm${std:.{decimals}f}"


def write_table(path, caption, label, header, rows, colspec):
    lines = [r"\begin{table}[!htbp]", r"\centering",
             rf"\caption{{{caption}}}", rf"\label{{{label}}}", r"\scriptsize",
             rf"\begin{{tabular}}{{{colspec}}}", r"\toprule", *header,
             r"\midrule", *rows, r"\bottomrule", r"\end{tabular}",
             r"\end{table}", ""]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print("wrote", path)


# ------------------------------------------------------------------ registration
def load_registration(folder):
    frames = []
    for csv in sorted(glob.glob(os.path.join(folder, "pair_reg_*.csv"))):
        df = pd.read_csv(csv)
        df["tract"] = os.path.basename(csv)[len("pair_reg_"):-len(".csv")]
        frames.append(df)
    if not frames:
        raise SystemExit(f"No pair_reg_*.csv in {folder}")
    df = pd.concat(frames, ignore_index=True)
    df["vol"] = (df.vol1 + df.vol2) / 2
    df["volr"] = (df.vol1r + df.vol2r) / 2
    df["vol_change"] = 100 * (df.volr - df.vol) / df.vol
    return df


def registration_tables(df, out, base="slr", new="hslr"):
    tracts = list(dict.fromkeys(df.tract))
    numeric = df.select_dtypes("number").columns
    stats = df.groupby(["tract", "method"])[list(numeric)].agg(["mean", "std"])

    def get(tract, method, col):
        return stats.loc[(tract, method), (col, "mean")], \
            stats.loc[(tract, method), (col, "std")]

    def delta(tract, col):
        b, n = get(tract, base, col)[0], get(tract, new, col)[0]
        return 100 * (n - b) / b

    rows, records = [], []
    for t in tracts:
        cells = []
        for col, dec in (("bmd", 1), ("jaccard", 3)):
            cells += [pm(*get(t, base, col), dec), pm(*get(t, new, col), dec),
                      f"{delta(t, col):.1f}"]
            records.append({"tract": t, "measure": col,
                            base: get(t, base, col)[0],
                            new: get(t, new, col)[0],
                            "delta_pct": delta(t, col)})
        rows.append(f"{tex_name(t)} & " + " & ".join(cells) + r" \\")
    B, N = METHOD_LABEL[base], METHOD_LABEL[new]
    write_table(
        os.path.join(out, "tab_reg_ppmi.tex"),
        "Pairwise registration performance on PPMI. Values are mean "
        r"$\pm$ standard deviation over subject pairs.", "tab:reg_sup_ppmi",
        [r"\multirow{2}{*}{Bundle} & \multicolumn{3}{c}{BMD (mm$^2$)} & "
         r"\multicolumn{3}{c}{Jaccard} \\",
         r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
         rf"& {B} & {N} & $\Delta$ (\%) & {B} & {N} & $\Delta$ (\%) \\"],
        rows, "lcccccc")
    pd.DataFrame(records).to_csv(os.path.join(out, "tab_reg_ppmi.csv"),
                                 index=False)

    rows, records = [], []
    for t in tracts:
        native = df[(df.tract == t) & (df.method == base)].vol / 1000
        vb = df[(df.tract == t) & (df.method == base)].volr / 1000
        vn = df[(df.tract == t) & (df.method == new)].volr / 1000
        tb, tn = get(t, base, "time"), get(t, new, "time")
        cells = [pm(native.mean(), native.std(), 2), pm(vb.mean(), vb.std(), 2),
                 pm(vn.mean(), vn.std(), 2), pm(*tb, 1), pm(*tn, 1),
                 f"{100 * (tn[0] - tb[0]) / tb[0]:.1f}"]
        rows.append(f"{tex_name(t)} & " + " & ".join(cells) + r" \\")
        records.append({"tract": t, "native_cm3": native.mean(),
                        f"{base}_cm3": vb.mean(), f"{new}_cm3": vn.mean(),
                        f"{base}_s": tb[0], f"{new}_s": tn[0]})
    write_table(
        os.path.join(out, "tab_reg_vol_ppmi.tex"),
        "Mean volume of each registered pair of bundles and registration "
        r"time on PPMI. Values are mean $\pm$ standard deviation.",
        "tab:reg_vol_sup_ppmi",
        [r"\multirow{2}{*}{Bundle} & \multicolumn{3}{c}{Mean volume "
         r"(cm$^{3}$)} & \multicolumn{3}{c}{Computation time (s)} \\",
         r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
         rf"& Native & {B} & {N} & {B} & {N} & $\Delta$ (\%) \\"],
        rows, "lcccccc")
    pd.DataFrame(records).to_csv(os.path.join(out, "tab_reg_vol_ppmi.csv"),
                                 index=False)


def volume_change_figure(df, out, methods):
    tracts = list(dict.fromkeys(df.tract))
    width = 0.8 / len(methods)
    rng = np.random.RandomState(0)
    fig, ax = plt.subplots(figsize=(14, 5.2))
    for k, method in enumerate(methods):
        data, pos = [], []
        for i, t in enumerate(tracts):
            v = df[(df.tract == t) & (df.method == method)].vol_change.dropna()
            if len(v) >= 2:
                data.append(v.values)
                pos.append(i + (k - (len(methods) - 1) / 2) * width)
        if not data:
            continue
        color = METHOD_COLOR.get(method, "#888")
        parts = ax.violinplot(data, positions=pos, widths=width * 0.95,
                              showextrema=False)
        for body in parts["bodies"]:
            body.set(facecolor=color, alpha=0.45, edgecolor="black",
                     linewidth=0.4)
        for x, v in zip(pos, data):
            dots = v if len(v) <= 30 else rng.choice(v, 30, replace=False)
            ax.scatter(x + (rng.rand(len(dots)) - 0.5) * width * 0.45, dots,
                       s=3, color=color, alpha=0.4, zorder=2)
        ax.boxplot(data, positions=pos, widths=width * 0.22, showfliers=False,
                   patch_artist=True,
                   medianprops=dict(color="black", linewidth=1.2),
                   boxprops=dict(facecolor=color, edgecolor="black"))
    ax.axhline(0, color="gray", ls="--", lw=1)
    ax.set_xticks(range(len(tracts)))
    ax.set_xticklabels([DISPLAY_NAME.get(t, t) for t in tracts], rotation=45,
                       ha="right")
    ax.set_ylabel("Bundle volume change (%)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(handles=[plt.Line2D([], [], marker="s", ls="none", markersize=10,
                                  markerfacecolor=METHOD_COLOR.get(m, "#888"),
                                  markeredgecolor="black",
                                  label=METHOD_LABEL[m]) for m in methods],
              frameon=False)
    path = os.path.join(out, "vol_change_ppmi.pdf")
    fig.savefig(path, bbox_inches="tight")
    print("wrote", path)


# ------------------------------------------------------------------- atlases
def atlas_table(folder, cohort, out):
    columns, rows = None, []
    for measure, pretty in ATLAS_MEASURES:
        path = os.path.join(folder, f"summary_{measure}.csv")
        if not os.path.exists(path):
            continue
        df = pd.read_csv(path).set_index("Bundle")
        if columns is None:
            columns = [c for c in ATLAS_ORDER if c in df.columns] + \
                      [c for c in df.columns if c not in ATLAS_ORDER]
        arrow = r"$\uparrow$" if HIGHER_IS_BETTER[measure] else r"$\downarrow$"
        rows.append(r"\midrule")
        rows.append(rf"\multicolumn{{{len(columns) + 1}}}{{l}}"
                    rf"{{\textit{{{pretty} {arrow}}}}} \\")
        for tract, row in df.iterrows():
            means = {c: float(row[c].split("+-")[0]) for c in columns
                     if c != "best_pop" and isinstance(row[c], str)}
            best = None
            if means:
                pick = max if HIGHER_IS_BETTER[measure] else min
                best = pick(means, key=means.get)
            cells = []
            for c in columns:
                raw = row[c]
                if not isinstance(raw, str):
                    cells.append("--")
                    continue
                body = raw.replace("+-", r"\,$\pm$\,")
                cells.append(rf"\textbf{{{body}}}" if c == best else body)
            rows.append(rf"\quad {tex_name(tract)} & " + " & ".join(cells)
                        + r" \\")
    if columns is None:
        return
    rows = rows[1:]  # write_table already opens with a \midrule
    header = ["Bundle & " + " & ".join(ATLAS_HEADER.get(c, c) for c in columns)
              + r" \\"]
    who = {"control": "healthy controls", "patient": "Parkinson's patients"}
    write_table(
        os.path.join(out, f"tab_ppmi_atlas_{cohort}.tex"),
        f"Atlas closeness to the PPMI {who.get(cohort, cohort)}: each atlas is "
        r"scored against every subject's bundle (mean $\pm$ standard "
        r"deviation). \emph{Most repr.} is the most representative single "
        "subject. The best atlas per row is in bold.",
        f"tab:ppmi_atlas_{cohort}", header, rows, "l" + "c" * len(columns))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--registration", help="Output folder of 01_registration.py")
    p.add_argument("--validation", help="Output folder of 03_validate_atlases.py")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    if a.registration:
        df = load_registration(a.registration)
        methods = [m for m in ("slr", "hslr", "bundlewarp")
                   if m in set(df.method)]
        if {"slr", "hslr"} <= set(methods):
            registration_tables(df, a.out)
        volume_change_figure(df, a.out, methods)
    if a.validation:
        for cohort in sorted(os.listdir(a.validation)):
            folder = os.path.join(a.validation, cohort)
            if os.path.isdir(folder):
                atlas_table(folder, cohort, a.out)


if __name__ == "__main__":
    main()
