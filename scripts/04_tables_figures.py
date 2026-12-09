"""Turn the results of steps 1 and 3 into the paper's PPMI tables and figure.

    python 04_tables_figures.py --registration results/registration \
        --validation results/validation --out results/paper

Writes, from whichever inputs are given, with the paper's numbering:

from --registration (01_registration.py)
    Figure_10_volume_change.pdf          bundle volume change, SLR and HSLR
    Table_A4_registration_volume_time.tex  mean pair volume and run time
    Table_A5_registration_accuracy.tex   BMD and Jaccard after SLR and HSLR
    Table_A22_registration_time.tex      run time of SLR and HSLR (the
                                         paper reports it for HCP; this is
                                         the PPMI counterpart)
from --validation (03_validate_atlases.py, cohorts control and patient)
    Table_1_atlas_closeness_control.tex  BMD and Jaccard, healthy controls
    Table_2_atlas_closeness_patient.tex  BMD and Jaccard, Parkinson's patients
    Table_A2_atlas_closeness_control_full.tex   all four measures
    Table_A3_atlas_closeness_patient_full.tex   all four measures

The atlas tables always have the paper's four columns (Most repr., HCP-842,
HCP-1065, BA-PPMI-HC); a column that was not computed is shown as '--'.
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
from ba_experiments.paper import (DISPLAY_NAME, METHOD_COLOR,  # noqa: E402
                                  METHOD_LABEL, REGISTRATION_TRACTS)

ATLAS_COLUMNS = [("best_pop", "Most repr."), ("HCP-842", "HCP-842"),
                 ("HCP-1065", "HCP-1065"),
                 ("BA-PPMI-HC", r"\textbf{BA-PPMI-HC}")]
MEASURE_TITLE = {"ba": "Bundle adjacency", "bmd": "BMD (mm$^2$)",
                 "jaccard": "Jaccard", "overreach": "Overreach"}

# File name, label, measures, opening, font size and caption, as in the paper.
ATLAS_TABLES = {
    ("control", "compact"): (
        "Table_1_atlas_closeness_control.tex", "tab:ppmi_atlas_control",
        ["bmd", "jaccard"], r"\begin{table}[!t]", r"\footnotesize",
        "Atlas closeness to the PPMI control cohort (BMD and Jaccard; six "
        "tracts; BA built from these 32 controls). Mean\\,$\\pm$\\,s.d.; best "
        "atlas per row in bold. Bundle adjacency and overreach, and full "
        "details, in Appendix Table~\\ref{tab:ppmi_atlas_control_full}."),
    ("patient", "compact"): (
        "Table_2_atlas_closeness_patient.tex", "tab:ppmi_atlas_patient",
        ["bmd", "jaccard"], r"\begin{table}[!t]", r"\footnotesize",
        "Atlas closeness to the held-out PPMI Parkinson's cohort (BMD and "
        "Jaccard; six tracts; patients contributed no bundles to the BA "
        "atlas). Mean\\,$\\pm$\\,s.d.; best atlas per row in bold. Bundle "
        "adjacency and overreach, and full details, in Appendix "
        "Table~\\ref{tab:ppmi_atlas_patient_full}."),
    ("control", "full"): (
        "Table_A2_atlas_closeness_control_full.tex",
        "tab:ppmi_atlas_control_full", ["ba", "bmd", "jaccard", "overreach"],
        r"\begin{table}[t]", r"\small",
        "Atlas closeness to the PPMI control population for the six reported "
        "tracts. Each atlas is scored against every bundle of the 32 healthy "
        "controls, from whom the BA atlas was built. Values are presented as "
        "mean $\\pm$ standard deviation over those subjects. \\emph{Most "
        "repr.} is the most representative individual bundle of that group, "
        "scored against its remaining subjects. The arrow beside each metric "
        "indicates preference; the best atlas per row is shown in bold. A "
        "dash `--' indicates an absent bundle."),
    ("patient", "full"): (
        "Table_A3_atlas_closeness_patient_full.tex",
        "tab:ppmi_atlas_patient_full", ["ba", "bmd", "jaccard", "overreach"],
        r"\begin{table}[t]", r"\small",
        "Atlas closeness to the PPMI Parkinson's population for the six "
        "reported tracts. The BA atlas was constructed from the 32 healthy "
        "controls alone; the 32 patients contributed no bundles to its "
        "construction and are evaluated here as a held-out clinical cohort. "
        "Values are presented as mean $\\pm$ standard deviation over those "
        "subjects. \\emph{Most repr.} is the most representative individual "
        "bundle of that group, scored against its remaining subjects. The "
        "arrow beside each metric indicates preference; the best atlas per "
        "row is shown in bold. A dash `--' indicates an absent bundle."),
}


def tex_name(tract):
    return DISPLAY_NAME.get(tract, tract).replace("_", r"\_")


def save_tex(path, lines):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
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


def tract_order(df):
    present = list(dict.fromkeys(df.tract))
    return [t for t in REGISTRATION_TRACTS if t in present] + \
        [t for t in present if t not in REGISTRATION_TRACTS]


def mean_std(df, tract, method, col):
    v = df[(df.tract == tract) & (df.method == method)][col]
    return v.mean(), v.std(ddof=0)  # population s.d., as in the paper


def table_a4(df, out):
    """Mean pair volume after SLR and HSLR, and their run time."""
    rows = []
    for t in tract_order(df):
        native = df[(df.tract == t) & (df.method == "slr")].vol / 1000
        vs = df[(df.tract == t) & (df.method == "slr")].volr / 1000
        vh = df[(df.tract == t) & (df.method == "hslr")].volr / 1000
        ts, th = mean_std(df, t, "slr", "time"), mean_std(df, t, "hslr", "time")
        cells = [f"{v.mean():.2f}$\\pm${v.std(ddof=0):.2f}" for v in (native, vs, vh)]
        cells += [f"{m:.1f}$\\pm${s:.1f}" for m, s in (ts, th)]
        cells.append(f"{100 * (th[0] - ts[0]) / ts[0]:.1f}")
        rows.append(f"{tex_name(t)} & " + " & ".join(cells) + r" \\")
    save_tex(os.path.join(out, "Table_A4_registration_volume_time.tex"), [
        r"\begin{table}[!htbp]", r"\centering",
        r"\caption{Additional registration accuracy results (PPMI). First "
        r"three columns show the average volume of each pair of bundles and "
        r"highlight the shrinkage effect of SLR. Last three columns report "
        r"the increased computation time of HSLR.",
        r"Values are presented as mean $\pm$ standard deviation.}",
        r"\label{tab:reg_vol_sup_ppmi}", r"\scriptsize",
        r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{lcccccc}",
        r"\toprule",
        r"\multirow{2}{*}{Bundle} & \multicolumn{3}{c}{Mean volume "
        r"(cm$^{3}$)} & \multicolumn{3}{c}{Computation time (s)} \\",
        r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
        r"& Native & SLR & HSLR & SLR & HSLR & $\Delta$ (\%) \\",
        r"\midrule", *rows, r"\bottomrule", r"\end{tabular}%", "}",
        r"\end{table}"])


def table_a5(df, out):
    """BMD and Jaccard of the registered pairs, SLR and HSLR."""
    rows = []
    for t in tract_order(df):
        cells = []
        for col, dec in (("bmd", 1), ("jaccard", 3)):
            s, h = mean_std(df, t, "slr", col), mean_std(df, t, "hslr", col)
            cells += [f"{s[0]:.{dec}f}$\\pm${s[1]:.{dec}f}",
                      f"{h[0]:.{dec}f}$\\pm${h[1]:.{dec}f}",
                      f"{100 * (h[0] - s[0]) / s[0]:.1f}"]
        rows.append(f"{tex_name(t)} & " + " & ".join(cells) + r" \\")
    save_tex(os.path.join(out, "Table_A5_registration_accuracy.tex"), [
        r"\begin{table}[!htbp]", r"\centering",
        r"\caption{Pairwise registration performance results on PPMI for "
        r"nine representative tracts.",
        r"Values are presented as mean $\pm$ standard deviation.}",
        r"\label{tab:reg_sup_ppmi}", r"\scriptsize",
        r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{lcccccc}",
        r"\toprule",
        r"\multirow{2}{*}{Bundle} & \multicolumn{3}{c}{BMD (mm$^2$)} & "
        r"\multicolumn{3}{c}{Jaccard} \\",
        r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
        r"& SLR & HSLR & $\Delta$ (\%) & SLR & HSLR & $\Delta$ (\%) \\",
        r"\midrule", *rows, r"\bottomrule", r"\end{tabular}%", "}",
        r"\end{table}"])


def table_a22(df, out):
    """Run time of SLR and HSLR (the paper's Table A.22 layout)."""
    rows = []
    for t in tract_order(df):
        s, h = (mean_std(df, t, m, "time") for m in ("slr", "hslr"))
        cells = [f"{m:.2f} $\\pm$ {sd:.2f}" for m, sd in (s, h)]
        cells.append(f"{100 * (s[0] - h[0]) / s[0]:.1f}")
        rows.append(f"{tex_name(t)} & " + " & ".join(cells) + r" \\")
    save_tex(os.path.join(out, "Table_A22_registration_time.tex"), [
        r"\begin{table}[!htbp]", r"\centering",
        r"\caption{Pairwise registration runtime (s) on PPMI. Values are mean "
        r"$\pm$ standard deviation across subject pairs within each bundle; "
        r"lower is faster. The final column gives the relative runtime "
        r"difference of HSLR versus SLR (negative values indicate that HSLR is "
        r"slower, as expected for the unbiased two-sided formulation).}",
        r"\label{tab:registration_time}", r"\scriptsize",
        r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{lccc}",
        r"\toprule",
        r"Bundle & SLR & HSLR & HSLR vs SLR (\%) \\",
        r"\midrule", *rows, r"\bottomrule", r"\end{tabular}%", "}",
        r"\end{table}"])


def figure_10(df, out, methods=("slr", "hslr")):
    """Violin per (tract, method) with jittered points and an inner box, as
    drawn for the paper."""
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.size"] = 12
    tracts = tract_order(df)
    width = 0.8 / len(methods)
    rng = np.random.RandomState(0)
    fig, ax = plt.subplots(figsize=(14, 5.2))
    for j, method in enumerate(methods):
        color = METHOD_COLOR[method]
        data, pos = [], []
        for i, t in enumerate(tracts):
            v = df[(df.tract == t) & (df.method == method)].vol_change.dropna()
            if len(v) >= 2:
                data.append(v.values)
                pos.append(i + (j - (len(methods) - 1) / 2.0) * width)
        if not data:
            continue
        parts = ax.violinplot(data, positions=pos, widths=width * 0.95,
                              showmedians=False, showextrema=False)
        for body in parts["bodies"]:
            body.set_facecolor(color)
            body.set_alpha(0.45)
            body.set_edgecolor("black")
            body.set_linewidth(0.4)
        for x0, vals in zip(pos, data):
            dots = vals if len(vals) <= 30 else rng.choice(vals, 30,
                                                           replace=False)
            jitter = (rng.rand(len(dots)) - 0.5) * width * 0.45
            ax.scatter(x0 + jitter, dots, s=3, color=color, alpha=0.40,
                       edgecolors="none", zorder=2)
        bp = ax.boxplot(data, positions=pos, widths=width * 0.22,
                        showfliers=False, patch_artist=True,
                        medianprops=dict(color="black", linewidth=1.2),
                        boxprops=dict(facecolor=color, edgecolor="black",
                                      linewidth=0.8, alpha=0.95),
                        whiskerprops=dict(color="black", linewidth=0.8),
                        capprops=dict(color="black", linewidth=0.8))
        for group in ("boxes", "medians", "whiskers", "caps"):
            for artist in bp[group]:
                artist.set_zorder(3)
    ax.axhline(0, color="gray", lw=1.0, ls="--", zorder=0)
    ax.set_xticks(range(len(tracts)))
    ax.set_xticklabels([DISPLAY_NAME.get(t, t) for t in tracts], rotation=45,
                       ha="right")
    ax.set_xlim(-0.6, len(tracts) - 0.4)
    ax.grid(axis="y", alpha=0.3)
    ax.set_ylabel("Bundle volume change (%)", fontsize=14)
    ax.set_xlabel("Tract", fontsize=14)
    ax.legend(handles=[plt.Line2D([0], [0], marker="s", linestyle="none",
                                  markersize=10, markerfacecolor=METHOD_COLOR[m],
                                  markeredgecolor="black", alpha=0.85,
                                  label=METHOD_LABEL[m]) for m in methods],
              fontsize=14, frameon=False)
    path = os.path.join(out, "Figure_10_volume_change.pdf")
    fig.savefig(path, bbox_inches="tight", pad_inches=0.1, dpi=300)
    plt.close(fig)
    print("wrote", path)


# ------------------------------------------------------------------- atlases
def atlas_table(folder, cohort, kind, out):
    fname, label, measure_list, begin, size, caption = \
        ATLAS_TABLES[(cohort, kind)]
    n_col = len(ATLAS_COLUMNS) + 1
    rows = []
    for measure in measure_list:
        path = os.path.join(folder, f"summary_{measure}.csv")
        if not os.path.exists(path):
            print(f"  {path} missing; {fname} not written")
            return
        df = pd.read_csv(path).set_index("Bundle")
        arrow = r"$\uparrow$" if HIGHER_IS_BETTER[measure] else r"$\downarrow$"
        rows += [r"\midrule",
                 rf"\multicolumn{{{n_col}}}{{l}}{{\textit{{"
                 rf"{MEASURE_TITLE[measure]} {arrow}}}}} \\"]
        for tract, row in df.iterrows():
            values = {c: row.get(c) for c, _ in ATLAS_COLUMNS}
            values = {c: v for c, v in values.items() if isinstance(v, str)}
            # the most representative subject is a reference, not a
            # competing atlas, so it is never the one in bold
            means = {c: float(v.split("+-")[0]) for c, v in values.items()
                     if c != "best_pop"}
            pick = max if HIGHER_IS_BETTER[measure] else min
            best = pick(means, key=means.get) if means else None
            cells = []
            for c, _ in ATLAS_COLUMNS:
                if c not in values:
                    cells.append("--")
                    continue
                body = values[c].replace("+-", r"\,$\pm$\,")
                cells.append(rf"\textbf{{{body}}}" if c == best else body)
            rows.append(rf"\quad {tex_name(tract)} & " + " & ".join(cells)
                        + r" \\")
    save_tex(os.path.join(out, fname), [
        begin, r"\centering", size, rf"\caption{{{caption}}}",
        rf"\label{{{label}}}", r"\begin{tabular}{l" + "c" * (n_col - 1) + "}",
        r"\toprule",
        "Bundle & " + " & ".join(h for _, h in ATLAS_COLUMNS) + r" \\",
        *rows, r"\bottomrule", r"\end{tabular}", r"\end{table}"])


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
        methods = set(df.method)
        if {"slr", "hslr"} <= methods:
            figure_10(df, a.out)
            table_a4(df, a.out)
            table_a5(df, a.out)
            table_a22(df, a.out)
    if a.validation:
        for cohort in ("control", "patient"):
            folder = os.path.join(a.validation, cohort)
            if os.path.isdir(folder):
                for kind in ("compact", "full"):
                    atlas_table(folder, cohort, kind, a.out)


if __name__ == "__main__":
    main()
