# Two versions of the tracking-vs-ΔDay summary figure
# (summary_key_scores_*_mouse_level_*, made by plot_tracking_vs_delta_days.py),
# with a shaded band instead of error bars, to choose one for the paper:
#
#   mean:   per-mouse value (median over the mouse's session pairs in a bin, as
#           now) -> mean +/- SEM across mice. Statistics as in the current
#           figure: stars = paired t-test across mice per bin (Holm); titles =
#           test_model_by_days() (per-mouse mean difference and OLS slopes,
#           one-sample t-test across mice). Identical numbers to the current
#           figure, only drawn differently.
#
#   median: same per-mouse values -> median across mice, band = bootstrap SE of
#           that median (resampling mice; --median-band iqr/ci95 for the
#           interquartile range or a 95% bootstrap CI instead). Statistics,
#           rank-based throughout:
#             stars  = Wilcoxon signed-rank test across mice per bin (Holm);
#             Model  = per mouse the median of the session-pair differences
#                      DUM - UM;
#             Model x Days / Days = per mouse the Theil-Sen slope of the
#                      difference / the two models' average against
#                      Days = log(1 + |ΔDay|), fitted on the mouse's per-|ΔDay|
#                      medians (Theil-Sen on all session pairs is O(n^2) and a
#                      mouse has up to ~27k);
#             each then a Wilcoxon signed-rank test across mice against 0.
#           Note: with n mice the smallest possible two-sided exact Wilcoxon p is
#           2 / 2^n, so a bin with <= 5 mice can never reach p < 0.05.
#
# The shading is drawn as opaque, pre-blended colours (no alpha anywhere), with
# the overlap of the two bands drawn as its own polygon in the mixed colour, so
# the .svg has no transparency for Illustrator/Inkscape/PDF export to mangle;
# on a white background it looks the same as alpha = BAND_ALPHA.
#
# Input: the session-pair CSVs plot_tracking_vs_delta_days.py writes
# (session_pairs_ptrack_<n>.csv, session_pairs_auc_<n>.csv), so this takes
# seconds and does not reread the MatchTables.
#
# Usage:
#   python plot_tracking_summary_variants.py [--report-dir DIR] [--out DIR]
#          [--median-band se|iqr|ci95]
# Output (default <report-dir>/shaded_mean_vs_median):
#   summary_key_scores_<n>_mouse_level_<stat>_shaded.png/.svg
#   curves_<n>_<stat>.csv        plotted centre/band per panel, model and bin
#   bin_pvals_<n>_<stat>.csv     per-bin Holm-corrected p-values (stars)
#   model_by_days_stats_<n>_<stat>.csv

import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from scipy.stats import theilslopes, wilcoxon

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

import paper_style
import plot_auc_summary as auc_summary_mod
import plot_auc_vs_delta_days as dvd
import plot_tracking_vs_delta_days as tracking

MODEL_A, MODEL_B = tracking.MODEL_A, tracking.MODEL_B
NAMES = ("free_n", "fixed_n")
STATS = ("mean", "median")
BAND_ALPHA = 0.25  # how strongly the band is tinted (look of alpha on white)
N_BOOT = 10000
BOOT_SEED = 0
SUBSAMPLE = 40  # points per bin step for the band polygons


# ── per-mouse values ──────────────────────────────────────────────────────────


def per_mouse_values(rows, value_col, score=None, paired=False):
    """
    One row per (mouse, model, bin): median over the mouse's session pairs
    (dvd.WITHIN_MOUSE_AGG), as in the current figure. paired=True keeps only
    mice with both models in a bin, as compute_auc_per_unit() does for AUCs.
    """
    df = rows if score is None else rows[rows["score"] == score]
    df = df[df["model"].isin([MODEL_A, MODEL_B])]
    per_mouse = dvd._per_unit_values(df, ["model", "bin"], value_col, level="mouse").dropna(subset=[value_col])
    if paired:
        wide = per_mouse.pivot_table(index=["mouse", "bin"], columns="model", values=value_col).dropna()
        per_mouse = wide[[MODEL_A, MODEL_B]].stack().rename(value_col).reset_index()
    return per_mouse


# ── curves (centre and band across mice) ─────────────────────────────────────


def _bootstrap_medians(values, rng):
    idx = rng.integers(0, len(values), size=(N_BOOT, len(values)))
    return np.median(values[idx], axis=1)


def curves(per_mouse, value_col, stat, median_band="se", min_mice=dvd.MIN_MICE_PER_BIN):
    """Per (model, bin): centre, lo, hi, n_mice. Bins with fewer than min_mice mice are dropped."""
    rng = np.random.default_rng(BOOT_SEED)
    out = []
    for (model, b), g in per_mouse.groupby(["model", "bin"]):
        v = g[value_col].to_numpy(float)
        n = len(v)
        if n < min_mice:
            continue
        row = {"model": model, "bin": b, "n_mice": n}
        if stat == "mean":
            centre, se = v.mean(), v.std(ddof=1) / np.sqrt(n)
            row.update(centre=centre, lo=centre - se, hi=centre + se, band="SEM")
        else:
            centre = np.median(v)
            q25, q75 = np.percentile(v, [25, 75])
            boot = _bootstrap_medians(v, rng)
            se = boot.std(ddof=1)
            if median_band == "iqr":
                lo, hi = q25, q75
            elif median_band == "ci95":
                lo, hi = np.percentile(boot, [2.5, 97.5])
            else:
                lo, hi = centre - se, centre + se
            row.update(centre=centre, lo=lo, hi=hi, band={"se": "bootstrap SE", "iqr": "IQR", "ci95": "95% bootstrap CI"}[median_band],
                       boot_se=se, q25=q25, q75=q75)
        out.append(row)
    return pd.DataFrame(out)


# ── statistics ───────────────────────────────────────────────────────────────


def _wilcoxon_p(diff):
    """Two-sided Wilcoxon signed-rank p of diff against 0 (1.0 when every difference is 0)."""
    diff = np.asarray(diff, float)
    diff = diff[np.isfinite(diff)]
    if len(diff) < 2:
        return np.nan
    if np.allclose(diff, 0):
        return 1.0
    return float(wilcoxon(diff).pvalue)


def per_bin_pvals(per_mouse_paired, value_col, stat):
    """{bin: Holm-corrected p} of DUM vs UM across mice: paired t-test (mean) or Wilcoxon signed-rank (median)."""
    if stat == "mean":
        # exactly what the current figure uses
        return None
    raw = {}
    for b, g in per_mouse_paired.groupby("bin"):
        wide = g.pivot(index="mouse", columns="model", values=value_col).dropna()
        if MODEL_A in wide and MODEL_B in wide and len(wide) >= 2:
            p = _wilcoxon_p(wide[MODEL_A] - wide[MODEL_B])
            if np.isfinite(p):
                raw[b] = p
    return auc_summary_mod._holm_correct(raw)


def model_by_days_median(rows, value_col, score=None):
    """
    Rank-based counterpart of dvd.test_model_by_days(): per mouse
      Model        = median of the session-pair differences DUM - UM,
      Model x Days = Theil-Sen slope of the difference vs Days,
      Days         = Theil-Sen slope of the models' average vs Days,
    with Days = log(1 + |ΔDay|) and the slopes fitted on the mouse's medians
    per |ΔDay|; then a Wilcoxon signed-rank test across mice against 0.
    Returns {term: {estimate (median over mice), p, n_mice_tested, ...}}.
    """
    sub = rows if score is None else rows[rows["score"] == score]
    sub = sub[sub["model"].isin([MODEL_A, MODEL_B])].dropna(subset=[value_col])
    wide = sub.pivot_table(index=["mouse", "dataset", "RecSes 1", "RecSes 2", "delta_days"],
                           columns="model", values=value_col)
    if MODEL_A not in wide or MODEL_B not in wide:
        return None
    data = wide[[MODEL_A, MODEL_B]].dropna().reset_index()
    if data["mouse"].nunique() < 3:
        return None
    data["abs_days"] = data["delta_days"].abs()
    data["diff"] = data[MODEL_A] - data[MODEL_B]
    data["average"] = (data[MODEL_A] + data[MODEL_B]) / 2

    per_mouse = []
    for mouse, g in data.groupby("mouse"):
        by_day = g.groupby("abs_days")[["diff", "average"]].median()
        if len(by_day) >= 2:
            days = np.log1p(by_day.index.to_numpy(float))
            diff_slope = theilslopes(by_day["diff"].to_numpy(), days)[0]
            average_slope = theilslopes(by_day["average"].to_numpy(), days)[0]
        else:
            diff_slope = average_slope = np.nan
        per_mouse.append({"mouse": mouse, "Model": g["diff"].median(), "Model x Days": diff_slope, "Days": average_slope})
    per_mouse = pd.DataFrame(per_mouse)

    stats = {}
    equal = np.allclose(data["diff"], 0)
    for name in ("Model", "Days", "Model x Days"):
        if equal and name != "Days":
            continue
        v = per_mouse[name].dropna().to_numpy()
        if len(v) < 3:
            continue
        stats[name] = {"estimate": float(np.median(v)), "p": _wilcoxon_p(v), "n_mice_tested": len(v),
                       "n_mice_positive": int((v > 0).sum()), "n_mice": data["mouse"].nunique(),
                       "n_locations": data["dataset"].nunique(), "n_rows": len(data)}
    return stats


# ── drawing ──────────────────────────────────────────────────────────────────


def _tint(color, alpha=BAND_ALPHA):
    """The opaque colour that `color` at `alpha` gives on white."""
    return tuple(1 - alpha * (1 - c) for c in to_rgb(color))


def _band_on_grid(x, lo, hi, grid):
    """lo/hi linearly interpolated on grid between consecutive bins, NaN where a bin is missing."""
    lo_g, hi_g = np.full(len(grid), np.nan), np.full(len(grid), np.nan)
    order = np.argsort(x)
    x, lo, hi = np.asarray(x)[order], np.asarray(lo)[order], np.asarray(hi)[order]
    for i in range(len(x)):
        on = np.isclose(grid, x[i])
        lo_g[on], hi_g[on] = lo[i], hi[i]
        if i + 1 < len(x) and x[i + 1] - x[i] == 1:  # neighbouring bins: interpolate between them
            seg = (grid > x[i]) & (grid < x[i + 1])
            lo_g[seg] = np.interp(grid[seg], x[i:i + 2], lo[i:i + 2])
            hi_g[seg] = np.interp(grid[seg], x[i:i + 2], hi[i:i + 2])
    return lo_g, hi_g


def draw_bands(ax, bands, grid):
    """
    bands: [(colour, lo_g, hi_g)] for two models. Each band opaque in its tint,
    and where they overlap a third polygon in the product of the two tints
    (what two transparent layers would give), all without alpha.
    """
    for color, lo, hi in bands:
        ok = np.isfinite(lo) & np.isfinite(hi)
        ax.fill_between(grid, np.where(ok, lo, np.nan), np.where(ok, hi, np.nan), facecolor=_tint(color),
                        edgecolor="none", linewidth=0, zorder=1)
    if len(bands) == 2:
        (c1, lo1, hi1), (c2, lo2, hi2) = bands
        lo, hi = np.fmax(lo1, lo2), np.fmin(hi1, hi2)
        both = np.isfinite(lo1) & np.isfinite(lo2) & np.isfinite(hi1) & np.isfinite(hi2)
        lo, hi = np.where(both, lo, np.nan), np.where(both, hi, np.nan)
        mixed = tuple(a * b for a, b in zip(_tint(c1), _tint(c2)))
        ax.fill_between(grid, lo, hi, where=both & (hi > lo), interpolate=True, facecolor=mixed,
                        edgecolor="none", linewidth=0, zorder=1.5)


def plot_panel(ax, curve_df, x_pos, colour_for_model, bin_pvals, title, stats, grid):
    bands = []
    for model in (MODEL_A, MODEL_B):
        s = curve_df[curve_df["model"] == model].copy()
        if s.empty:
            continue
        s["x"] = s["bin"].map(x_pos)
        s = s.sort_values("x")
        label, color = dvd._paper_model_style(model, colour_for_model)
        bands.append((color, *_band_on_grid(s["x"].to_numpy(), s["lo"].to_numpy(), s["hi"].to_numpy(), grid)))
        ax.plot(s["x"], s["centre"], color=color, label=label, marker="o", markersize=2, linewidth=0.8, zorder=3)
    draw_bands(ax, bands, grid)
    y_at_bin = curve_df.groupby("bin")["hi"].max().to_dict()
    dvd._annotate_bin_stars(ax, x_pos, bin_pvals, y_at_bin, fontsize=paper_style.FONT_SIZE)
    ax.margins(y=0.2)
    ax.set_title(dvd._model_by_days_title(title, stats))


def plot_figure(panels, colour_for_model, out_path):
    """panels: [(title, ylabel, curve_df, bin_pvals, stats)], P(track) first."""
    bins_present = dvd._bin_order(set().union(*(set(p[2]["bin"]) for p in panels)))
    x_pos = {b: i for i, b in enumerate(bins_present)}
    grid = np.round(np.arange(0, len(bins_present) - 1 + 1e-9, 1 / SUBSAMPLE), 6)
    panel_w_mm = max(35, 2.2 * len(bins_present))
    with matplotlib.rc_context():
        paper_style.apply()
        fig, axes = plt.subplots(1, len(panels), sharex=True,
                                 figsize=paper_style.mm_figsize(panel_w_mm * len(panels), 50))
        axes = np.atleast_1d(axes)
        for ax, (title, ylabel, curve_df, bin_pvals, stats) in zip(axes, panels):
            plot_panel(ax, curve_df, x_pos, colour_for_model, bin_pvals, title, stats, grid)
            if ylabel:
                ax.set_ylabel(ylabel)
        axes[0].legend(loc="best")
        auc_axes = axes[1:]
        if len(auc_axes):
            lims = np.array([ax.get_ylim() for ax in auc_axes])
            for ax in auc_axes:
                ax.set_ylim(lims[:, 0].min(), lims[:, 1].max())
        for ax in axes:
            ax.set_xticks(range(len(bins_present)))
            ax.set_xticklabels(bins_present, rotation=90, fontsize=paper_style.FONT_SIZE - 2)
        fig.supxlabel("ΔDay (RecSes 2 − RecSes 1)", fontsize=paper_style.FONT_SIZE)
        fig.tight_layout()
        dvd.savefig_with_svg(fig, out_path, dpi=300)
        plt.close(fig)


# ── main ─────────────────────────────────────────────────────────────────────


def make_variant(rate, auc, name, stat, colour_for_model, out_dir, median_band):
    rate_records, auc_records = rate.to_dict("records"), auc.to_dict("records")
    scores = [s for s in dvd.KEY_SCORES_FOR_DIFF_SUMMARY if s in set(auc["score"])]
    panel_specs = [("P(track)", "P(track)", rate, "rate", None, False)] + [
        (dvd.KEY_SCORE_TITLES.get(s, s), "AUC" if i == 0 else None, auc, "auc", s, True) for i, s in enumerate(scores)
    ]
    panels, curve_rows, pval_rows, stat_rows = [], [], [], []
    for title, ylabel, rows, value_col, score, paired in panel_specs:
        per_mouse = per_mouse_values(rows, value_col, score=score, paired=paired)
        curve_df = curves(per_mouse, value_col, stat, median_band)
        if stat == "mean":
            records = rate_records if score is None else auc_records
            bin_pvals = dvd.test_per_bin_model_effect(records, value_col, MODEL_A, MODEL_B, score=score, level="mouse")
            stats = dvd.test_model_by_days(records, value_col, MODEL_A, MODEL_B, score=score)
        else:
            bin_pvals = per_bin_pvals(per_mouse_values(rows, value_col, score=score, paired=True), value_col, stat)
            stats = model_by_days_median(rows, value_col, score=score)
        panels.append((title, ylabel, curve_df, bin_pvals, stats))
        curve_rows.append(curve_df.assign(panel=title))
        pval_rows += [{"panel": title, "bin": b, "p_holm": p} for b, p in (bin_pvals or {}).items()]
        stat_rows += [{"panel": title, "term": t, **v} for t, v in (stats or {}).items()]

    tag = f"{name}_{stat}"
    pd.concat(curve_rows).to_csv(os.path.join(out_dir, f"curves_{tag}.csv"), index=False)
    pd.DataFrame(pval_rows).to_csv(os.path.join(out_dir, f"bin_pvals_{tag}.csv"), index=False)
    pd.DataFrame(stat_rows).to_csv(os.path.join(out_dir, f"model_by_days_stats_{tag}.csv"), index=False)
    out_path = os.path.join(out_dir, f"summary_key_scores_{name}_mouse_level_{stat}_shaded.png")
    plot_figure(panels, colour_for_model, out_path)
    print(f"  {out_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-dir", default=tracking.OUTPUT_DIR)
    parser.add_argument("--out", default=None, help="default: <report-dir>/shaded_mean_vs_median")
    parser.add_argument("--median-band", choices=("se", "iqr", "ci95"), default="se")
    args = parser.parse_args()
    out_dir = args.out or os.path.join(args.report_dir, "shaded_mean_vs_median")
    os.makedirs(out_dir, exist_ok=True)

    colour_for_model = dvd.build_family_colours([MODEL_A, MODEL_B])
    for name in NAMES:
        rate = pd.read_csv(os.path.join(args.report_dir, f"session_pairs_ptrack_{name}.csv"))
        auc = pd.read_csv(os.path.join(args.report_dir, f"session_pairs_auc_{name}.csv"))
        print(f"{name}: {len(rate)} P(track) rows, {len(auc)} AUC rows")
        for stat in STATS:
            make_variant(rate, auc, name, stat, colour_for_model, out_dir, args.median_band)


if __name__ == "__main__":
    main()
