# Inspect where two matching pipelines disagree, for one pair of sessions of
# one recording location: an overview figure plus an interactive browser of
# the disagreeing unit pairs (waveforms, DNN input snippets, ISI histograms,
# drift-corrected depths, functional scores).
#
# Written to find out why DeepUnitMatch finds almost no matches between
# AL032/19011111882/2 sessions 3 and 4 while DUM_pairCandidates / DUM_legacy
# find many; works for any two models in one sql.py group database.
#
# Data (read only):
#   - the session pair's rows of matchtables_<group>.db (group = the first
#     pipeline_config.MODEL_GROUPS entry holding both models), plus the number
#     of matches per session pair of the whole location (one aggregate query);
#     both cached in --cache, as each needs a full scan of the table (~1 min);
#   - <model>/ClusInfo.pickle, UMparam.pickle, WaveformInfo.npz (drift-
#     corrected centroids) of both models;
#   - raw waveforms (qMetrics/RawWaveforms), channel positions and spike
#     times of the merged sessions (UMparam KS_dirs), and model A's DNN input
#     snippets (tmp_waveforms/processed_waveforms).
#
# Categories (forward direction RecSes s1 -> s2; the reverse row is shown too):
#   onlyA / onlyB = matched by one model only, both, neither.
#   --match-def uid uses UID equality ("UID 1" == "UID 2") instead of Matches.
#
# Usage:
#   python inspect_match_disagreements.py --mouse AL032 --probe 19011111882 --loc 2 \
#       --sessions 3 4 --models DeepUnitMatch DUM_pairCandidates
#   --no-gui            only write the overview (+ CSV of the disagreeing pairs)
#   --export N          also save the first N pairs of each disagreement category as PNG
#
# Browser keys: right/left = next/previous pair, up/down = next/previous
# category, s = save the current pair as PNG.

import argparse
import os
import pickle
import sqlite3
import sys

import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.dirname(_HERE))

import pipeline_config as cfg

CATEGORIES = ("onlyA", "onlyB", "both")
CAT_COLOURS = {"both": "#7B3294", "onlyA": "#E41A1C", "onlyB": "#1F5FBF", "neither": "#BBBBBB",
               "same unit\n(within session)": "#333333"}
SHARED_COLS = ["ID1", "ID2", "RecSes1", "RecSes2", "ISI_correlations", "FR_diff", "ISI_CV_diff",
               "ISI_KL_divergence", "ISI_wasserstein_distance"]
# per-model score columns to show, first name present wins (DUM_legacy names differ)
MODEL_SCORES = {
    "P(match)": ["UM Probabilities"],
    "DNN similarity": ["similarity", "DNNSim"],
    "centroid score": ["centroid_dist"],
    "distance (um)": ["distance"],
    "total score": ["TotalScore"],
    "refpop corr": ["refpop_correlations"],
    "natim corr": ["natim_correlations"],
}
SAMPLE_RATE = 30000.0
DEPTH = 2  # avg_centroid dimension holding depth
WAVE_RADIUS_UM = 60  # channels around the peak channel drawn in the probe layout


# ── data ─────────────────────────────────────────────────────────────────────


def group_for(models):
    for group, members in cfg.MODEL_GROUPS.items():
        if all(m in members for m in models):
            return group, members
    raise SystemExit(f"No MODEL_GROUPS entry contains both {models}; pass --group.")


def connect_ro(path):
    path = path.replace("\\", "/")
    uri = "file:" + ("////" + path.lstrip("/") if path.startswith("//") else path) + "?mode=ro&immutable=1"
    return sqlite3.connect(uri, uri=True)


def model_columns(all_cols, model, group_models):
    """{base name: column} of one model's columns (suffix _<model>)."""
    out = {}
    for c in all_cols:
        if c.endswith("_" + model):
            base = c[: -len(model) - 1]
            # skip a longer model name ending in the same suffix
            if not any(c.endswith("_" + g) and len(g) > len(model) for g in group_models):
                out[base] = c
    return out


def load_rows(db, table, sessions, models, group_models, cache_dir):
    s1, s2 = sessions
    cache = os.path.join(cache_dir, f"{table}_s{s1}-{s2}_{'_vs_'.join(models)}.parquet")
    if os.path.isfile(cache):
        return pd.read_parquet(cache)
    con = connect_ro(db)
    all_cols = [r[1] for r in con.execute(f"PRAGMA table_info({table})")]
    if not all_cols:
        raise SystemExit(f"Table {table} not found in {db}")
    cols = [c for c in SHARED_COLS if c in all_cols]
    for m in models:
        mc = model_columns(all_cols, m, group_models)
        if not mc:
            raise SystemExit(f"No columns for model {m} in {table}")
        cols += list(mc.values())
    print(f"Reading sessions {s1} & {s2} from {table} (full table scan, ~1 min) ...")
    q = (f"select {', '.join(chr(34) + c + chr(34) for c in cols)} from {table} "
         f"where RecSes1 in ({s1},{s2}) and RecSes2 in ({s1},{s2})")
    df = pd.read_sql(q, con)
    con.close()
    for c in ("ID1", "ID2", "RecSes1", "RecSes2"):
        df[c] = df[c].astype(int)
    df.to_parquet(cache)
    return df


def load_location_counts(db, table, models, group_models, cache_dir, match_def):
    cache = os.path.join(cache_dir, f"{table}_counts_{match_def}_{'_vs_'.join(models)}.csv")
    if os.path.isfile(cache):
        return pd.read_csv(cache)
    con = connect_ro(db)
    all_cols = [r[1] for r in con.execute(f"PRAGMA table_info({table})")]
    terms = []
    for i, m in enumerate(models):
        mc = model_columns(all_cols, m, group_models)
        if match_def == "uid":
            terms.append(f'sum("{mc["UID 1"]}" = "{mc["UID 2"]}") as m{i}')
        else:
            terms.append(f'sum("{mc["Matches"]}") as m{i}')
    print(f"Counting matches per session pair of the whole location (full table scan, ~1 min) ...")
    df = pd.read_sql(f"select RecSes1, RecSes2, {', '.join(terms)} from {table} "
                     f"where RecSes1 != RecSes2 group by RecSes1, RecSes2", con)
    con.close()
    df = df.rename(columns={f"m{i}": m for i, m in enumerate(models)})
    df.to_csv(cache, index=False)
    return df


class ModelInfo:
    """ClusInfo / UMparam / drift-corrected centroids of one model's output folder."""

    def __init__(self, model_dir):
        self.dir = model_dir
        clus = pickle.load(open(os.path.join(model_dir, "ClusInfo.pickle"), "rb"))
        self.good_units = [np.asarray(g).ravel().astype(int) for g in clus["good_units"]]
        self.session_switch = np.asarray(clus["session_switch"]).astype(int)
        self.session_id = np.asarray(clus["session_id"]).astype(int)
        self.param = pickle.load(open(os.path.join(model_dir, "UMparam.pickle"), "rb"))
        wf = np.load(os.path.join(model_dir, "WaveformInfo.npz"))
        self.centroid = wf["avg_centroid"].mean(axis=2)  # (3, n_units), halves averaged
        self._lut = [{u: i for i, u in enumerate(g)} for g in self.good_units]

    def gidx(self, recses, unit_id):
        s = recses - 1
        i = self._lut[s].get(int(unit_id))
        return None if i is None else self.session_switch[s] + i

    def depth(self, recses, unit_id):
        i = self.gidx(recses, unit_id)
        return np.nan if i is None else self.centroid[DEPTH, i]

    def session_depth_mean(self):
        return np.array([self.centroid[DEPTH, self.session_id == s].mean() for s in range(self.session_id.max() + 1)])


class SessionData:
    """Raw waveforms, channel positions, uncorrected centroids and spike times of the merged sessions (cached)."""

    def __init__(self, ks_dirs, snippet_dir, param):
        self.ks_dirs = ks_dirs
        self.snippet_dir = snippet_dir
        self.param = param
        self._wave, self._chan, self._spikes = {}, {}, {}
        self._pipeline_chan, self._raw_centroid = {}, {}

    def raw_centroid(self, recses, unit_id):
        """
        Centroid (3,) before drift correction, computed as the pipeline does
        (ov.extract_parameters on the raw waveform; matches the saved
        centroids of the first session, which drift correction never moves).
        """
        key = (recses, unit_id)
        if key not in self._raw_centroid:
            import copy

            import UnitMatchPy.overlord as ov
            import UnitMatchPy.utils as util

            w = self.waveform(recses, unit_id)
            if w is None:
                self._raw_centroid[key] = np.full(3, np.nan)
                return self._raw_centroid[key]
            if recses not in self._pipeline_chan:
                self._pipeline_chan[recses] = util.paths_from_KS([self.ks_dir(recses)])[2]
            p = copy.deepcopy(self.param)
            p["n_units"] = 2  # the unit twice: avoids single-unit squeeze edge cases
            ids = np.array([unit_id, unit_id])
            clus = {"session_id": np.zeros(2, int), "good_units": [ids.reshape(-1, 1)],
                    "original_ids": ids, "session_switch": np.array([0, 2])}
            props = ov.extract_parameters(np.stack([w, w]), self._pipeline_chan[recses], clus, p)
            self._raw_centroid[key] = props["avg_centroid"][:, 0, :].mean(axis=1)
        return self._raw_centroid[key]

    def ks_dir(self, recses):
        return self.ks_dirs[recses - 1]

    def channels(self, recses):
        if recses not in self._chan:
            self._chan[recses] = np.load(os.path.join(self.ks_dir(recses), "channel_positions.npy"))
        return self._chan[recses]

    def waveform(self, recses, unit_id):
        key = (recses, unit_id)
        if key not in self._wave:
            p = os.path.join(self.ks_dir(recses), "qMetrics", "RawWaveforms", f"Unit{unit_id}_RawSpikes.npy")
            self._wave[key] = np.load(p) if os.path.isfile(p) else None  # (time, channels, halves)
        return self._wave[key]

    def snippet(self, recses, unit_id):
        import h5py

        p = os.path.join(self.snippet_dir, str(recses - 1), f"Unit{unit_id}_RawSpikes.npy")
        if not os.path.isfile(p):
            return None
        with h5py.File(p, "r") as f:
            return f["waveform"][()]  # (60, 30, halves)

    def spike_times(self, recses, unit_id):
        if recses not in self._spikes:
            d = self.ks_dir(recses)
            t = np.load(os.path.join(d, "spike_times.npy")).ravel()
            c = np.load(os.path.join(d, "spike_clusters.npy")).ravel()
            order = np.argsort(c, kind="stable")
            c, t = c[order], t[order]
            ids, starts = np.unique(c, return_index=True)
            self._spikes[recses] = (ids, starts, np.append(starts[1:], len(c)), t)
        ids, starts, ends, t = self._spikes[recses]
        k = np.searchsorted(ids, unit_id)
        if k >= len(ids) or ids[k] != unit_id:
            return np.array([])
        return np.sort(t[starts[k]:ends[k]]) / SAMPLE_RATE


def model_col(df, model, names):
    for n in names:
        c = f"{n}_{model}"
        if c in df.columns:
            return c
    return None


def add_categories(df, models, sessions, match_def):
    """Forward rows (s1 -> s2) with per-model match flags, category and the reverse-direction columns."""
    s1, s2 = sessions
    A, B = models

    def matched(d, m):
        if match_def == "uid":
            return (d[f"UID 1_{m}"] == d[f"UID 2_{m}"]).astype(int)
        return d[f"Matches_{m}"].fillna(0).astype(int)

    fwd = df[(df.RecSes1 == s1) & (df.RecSes2 == s2)].copy()
    rev = df[(df.RecSes1 == s2) & (df.RecSes2 == s1)].copy()
    for d in (fwd, rev):
        d["match_A"], d["match_B"] = matched(d, A), matched(d, B)
    rev = rev.rename(columns={"ID1": "ID2", "ID2": "ID1"})
    keep = ["ID1", "ID2", "match_A", "match_B"] + [c for c in rev.columns if c.startswith(("UM Probabilities_",))]
    fwd = fwd.merge(rev[keep], on=["ID1", "ID2"], how="left", suffixes=("", "_rev"))
    fwd["cat"] = np.select(
        [(fwd.match_A == 1) & (fwd.match_B == 1), fwd.match_A == 1, fwd.match_B == 1],
        ["both", "onlyA", "onlyB"], "neither")
    return fwd


def add_depths(pairs, info_a, info_b, sessions):
    s1, s2 = sessions
    for tag, info in (("A", info_a), ("B", info_b)):
        d1 = pairs.ID1.map(lambda u: info.depth(s1, u))
        d2 = pairs.ID2.map(lambda u: info.depth(s2, u))
        pairs[f"depth1_{tag}"], pairs[f"depth2_{tag}"] = d1, d2
        pairs[f"dz_{tag}"] = d2 - d1
    return pairs


# ── overview ─────────────────────────────────────────────────────────────────


def _count_matrix(counts, model, n):
    m = np.full((n, n), np.nan)
    for _, r in counts.iterrows():
        m[int(r.RecSes1) - 1, int(r.RecSes2) - 1] = r[model]
    return m


def plot_overview(pairs, within_same, counts, info_a, info_b, models, sessions, title, out_path):
    import matplotlib.pyplot as plt

    A, B = models
    s1, s2 = sessions
    n_sess = len(info_a.good_units)
    fig, axes = plt.subplots(3, 3, figsize=(16, 13))
    fig.suptitle(title, fontsize=12)

    # 1. matches per session pair (whole location), A, B and A - B
    ma, mb = _count_matrix(counts, A, n_sess), _count_matrix(counts, B, n_sess)
    vmax = np.nanpercentile(np.r_[ma[np.isfinite(ma)], mb[np.isfinite(mb)]], 99)
    for ax, m, name in ((axes[0, 0], ma, A), (axes[0, 1], mb, B)):
        im = ax.imshow(m, cmap="viridis", vmin=0, vmax=vmax, origin="upper",
                       extent=(0.5, n_sess + 0.5, n_sess + 0.5, 0.5))
        ax.plot([s2, s1], [s1, s2], "o", mfc="none", mec="red", ms=9)
        ax.set_title(f"{name}: matches per session pair")
        ax.set_xlabel("RecSes 2")
        ax.set_ylabel("RecSes 1")
        fig.colorbar(im, ax=ax, shrink=0.8)

    # 2. depth correction of B relative to A per session (chained drift steps show as jumps)
    ax = axes[0, 2]
    offset = info_b.session_depth_mean() - info_a.session_depth_mean()
    ax.plot(np.arange(1, len(offset) + 1), offset, "o-", color="k")
    for s in sessions:
        ax.axvline(s, color="red", lw=0.6, ls=":")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xlabel("RecSes")
    ax.set_ylabel(f"mean depth {B} − {A} (µm)")
    ax.set_title("Drift correction: B relative to A, per session\n(a jump = the two disagree on that drift step)")

    shown = [c for c in ("both", "onlyA", "onlyB") if (pairs.cat == c).any()]
    neither = pairs[pairs.cat == "neither"]
    neither = neither.sample(min(len(neither), 3000), random_state=0)

    # 3. DNN similarity vs ISI correlation
    ax = axes[1, 0]
    sim = model_col(pairs, A, MODEL_SCORES["DNN similarity"])
    if sim:
        ax.scatter(neither[sim], neither.ISI_correlations, s=3, c=CAT_COLOURS["neither"], label="neither", rasterized=True)
        for c in shown:
            p = pairs[pairs.cat == c]
            ax.scatter(p[sim], p.ISI_correlations, s=10, c=CAT_COLOURS[c], label=f"{c} (n={len(p)})")
        ax.set_xlabel(f"DNN similarity ({A})")
        ax.set_ylabel("ISI correlation")
        ax.legend(fontsize=8, loc="lower right")
        ax.set_title(f"Session {s1} → {s2} pairs")

    # 4/5. depth difference after each model's drift correction
    bins = np.linspace(-200, 200, 81)
    for ax, tag, name in ((axes[1, 1], "A", A), (axes[1, 2], "B", B)):
        for c in shown:
            v = pairs.loc[pairs.cat == c, f"dz_{tag}"].dropna()
            ax.hist(np.clip(v, bins[0], bins[-1]), bins=bins, color=CAT_COLOURS[c], alpha=0.6,
                    label=f"{c}: median {np.median(v):.0f} µm" if len(v) else c)
        ax.axvline(0, color="k", lw=0.6)
        ax.axvspan(-info_a.param.get("max_dist", 100), info_a.param.get("max_dist", 100), color="grey", alpha=0.08)
        ax.set_xlabel(f"depth unit 2 − unit 1 after {name}'s drift correction (µm)")
        ax.set_ylabel("pairs")
        ax.legend(fontsize=8)
        ax.set_title(f"{name}: depth offset of the matched pairs\n(true matches should sit at 0)")

    # 6-9. functional scores per category, with references. Scores that depend on
    # the model (the reference population is built from that model's own matches)
    # are shown for each model from its own column: left box A, right (hatched) box B.
    def per_model(names):
        cols = [(model_col(pairs, m, names), tag) for m, tag in ((A, "A"), (B, "B"))]
        return [(c, tag) for c, tag in cols if c]

    func = [([("ISI_correlations", None)], "ISI correlation"),
            (per_model(MODEL_SCORES["refpop corr"]), "ref. pop. correlation, each model's own"),
            (per_model(MODEL_SCORES["natim corr"]), "nat. image correlation, each model's own"),
            ([("FR_diff", None)], "firing-rate difference")]
    func = [([(c, t) for c, t in cols if c in pairs.columns and pairs[c].notna().any()], label)
            for cols, label in func]
    func = [(cols, label) for cols, label in func if cols][:3]
    group_names = ["same unit\n(within session)"] + list(shown) + ["neither"]
    for ax, (cols, label) in zip(axes[2], func):
        width = 0.6 / len(cols)
        ticks, ticklabels = [], []
        for g, name in enumerate(group_names):
            for k, (col, tag) in enumerate(cols):
                if name == "neither":
                    v = neither[col]
                elif name.startswith("same unit"):
                    v = within_same.get(col, pd.Series(dtype=float))
                else:
                    v = pairs.loc[pairs.cat == name, col]
                d = v.dropna().to_numpy()
                if not len(d):
                    continue
                x = g + 1 + (k - (len(cols) - 1) / 2) * width
                bp = ax.boxplot([d], positions=[x], widths=width * 0.9, showfliers=False, patch_artist=True)
                bp["boxes"][0].set_facecolor(CAT_COLOURS.get(name, "white"))
                bp["boxes"][0].set_alpha(0.6)
                if tag == "B":
                    bp["boxes"][0].set_hatch("///")
                pts = d if len(d) <= 400 else np.random.default_rng(0).choice(d, 400, replace=False)
                ax.scatter(x + np.random.default_rng(g * 10 + k).uniform(-width / 4, width / 4, len(pts)), pts,
                           s=3, c="k", alpha=0.4, rasterized=True)
            n = int(neither.shape[0]) if name == "neither" else (
                len(within_same) if name.startswith("same unit") else int((pairs.cat == name).sum()))
            ticks.append(g + 1)
            ticklabels.append(f"{name}\n(n={n})")
        ax.set_xticks(ticks)
        ax.set_xticklabels(ticklabels)
        ax.set_xlim(0.4, len(group_names) + 0.6)
        if len(cols) > 1:
            label += "\nleft = A, right (hatched) = B"
        ax.set_title(label)
        ax.tick_params(axis="x", labelsize=8)
    for ax in axes[2][len(func):]:
        ax.axis("off")

    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)
    print(f"Overview: {out_path}")


# ── one pair ─────────────────────────────────────────────────────────────────


def _peak_channel(w):
    mean = np.nanmean(w, axis=2)
    return int(np.argmax(np.ptp(mean, axis=0)))


class PairContext:
    """Everything draw_pair needs besides the row."""

    def __init__(self, sd, info_a, info_b, models, sessions):
        self.sd, self.info_a, self.info_b = sd, info_a, info_b
        self.models, self.sessions = models, sessions

    def shift(self, info, recses, unit_id):
        """(3,) shift a model's drift correction applied to this unit (corrected - uncorrected centroid)."""
        i = info.gidx(recses, unit_id)
        if i is None:
            return np.full(3, np.nan)
        return info.centroid[:, i] - self.sd.raw_centroid(recses, unit_id)


def _resample_onto(w, pos, targets, delta):
    """
    w (time, channels) sampled at pos (channels, 2: x, depth); returns it at
    targets (k, 2) after shifting the unit by delta (dx, ddepth), i.e. read at
    targets - delta: linear interpolation along depth within the nearest
    electrode column. NaN where that falls off the probe.
    """
    out = np.full((w.shape[0], len(targets)), np.nan)
    cols = np.unique(pos[:, 0])
    for k, (x, y) in enumerate(np.asarray(targets) - np.asarray(delta)):
        col = cols[np.argmin(np.abs(cols - x))]
        if abs(col - x) > 20:
            continue
        chans = np.flatnonzero(pos[:, 0] == col)
        chans = chans[np.argsort(pos[chans, 1])]
        ys = pos[chans, 1]
        if y < ys[0] or y > ys[-1]:
            continue
        j = min(np.searchsorted(ys, y), len(ys) - 1)
        if ys[j] == y or j == 0:
            out[:, k] = w[:, chans[j]]
        else:
            f = (y - ys[j - 1]) / (ys[j] - ys[j - 1])
            out[:, k] = (1 - f) * w[:, chans[j - 1]] + f * w[:, chans[j]]
    return out


def _draw_layout(ax, w1, w2, pos1, pos2, delta, title):
    """Unit 1 (black) at its channels, unit 2 (red) moved by delta (dx, ddepth) onto unit 1's channel grid."""
    m1, m2 = np.nanmean(w1, 2), np.nanmean(w2, 2)
    pk1, pk2 = _peak_channel(w1), _peak_channel(w2)
    peak2 = pos2[pk2] + delta
    near = np.flatnonzero((np.hypot(*(pos1 - pos1[pk1]).T) <= WAVE_RADIUS_UM)
                          | (np.hypot(*(pos1 - peak2).T) <= WAVE_RADIUS_UM))
    w2_moved = _resample_onto(m2, pos2, pos1[near], delta)
    amp = max(np.ptp(m1), np.ptp(m2))
    t = np.linspace(0, 12, m1.shape[0])  # µm of x per waveform
    for k, ch in enumerate(near):
        x0, y0 = pos1[ch]
        ax.plot(x0 + t, y0 + m1[:, ch] / amp * 18, color="k", lw=0.7)
        if np.isfinite(w2_moved[:, k]).all():
            ax.plot(x0 + t, y0 + w2_moved[:, k] / amp * 18, color="#E41A1C", lw=0.7)
    ax.plot(*pos1[pk1], "k^", ms=5)
    ax.plot(*peak2, "v", color="#E41A1C", ms=5)
    ax.set_title(title, fontsize=8)
    ax.set_xlabel("x (µm)")


def draw_pair(fig, axes, row, ctx, cat_label):
    """Fill the pair panels: probe layouts after A's and B's drift correction, peak channel, DNN snippets, ISI, depths, scores."""
    A, B = ctx.models
    s1, s2 = ctx.sessions
    sd = ctx.sd
    u1, u2 = int(row.ID1), int(row.ID2)
    for ax in axes.values():
        ax.clear()

    w1, w2 = sd.waveform(s1, u1), sd.waveform(s2, u2)
    pos1, pos2 = sd.channels(s1), sd.channels(s2)
    raw1, raw2 = sd.raw_centroid(s1, u1), sd.raw_centroid(s2, u2)
    if w1 is not None and w2 is not None:
        for key, tag, info, name in (("layoutA", "A", ctx.info_a, A), ("layoutB", "B", ctx.info_b, B)):
            # unit 2 relative to unit 1 after this model's correction: its shift minus unit 1's
            delta3 = ctx.shift(info, s2, u2) - ctx.shift(info, s1, u1)
            delta = np.nan_to_num(delta3[1:])  # (dx, ddepth)
            _draw_layout(axes[key], w1, w2, pos1, pos2, delta,
                         f"after {tag} = {name}'s drift correction\n"
                         f"black {s1}/{u1}, red {s2}/{u2} moved {delta[1]:+.0f} µm"
                         f" (centroids {row[f'dz_{tag}']:+.0f} µm apart)")
        axes["layoutA"].set_ylabel("depth (µm, session %d frame)" % s1)
        lims = np.array([axes[k].get_ylim() for k in ("layoutA", "layoutB")])
        for k in ("layoutA", "layoutB"):
            axes[k].set_ylim(lims[:, 0].min(), lims[:, 1].max())

        ax = axes["peak"]
        tt = np.arange(w1.shape[0]) / SAMPLE_RATE * 1000
        for w, colr, name in ((w1, "k", f"{s1}/{u1}"), (w2, "#E41A1C", f"{s2}/{u2}")):
            ch = _peak_channel(w)
            for h, ls in ((0, "-"), (1, "--")):
                ax.plot(tt, w[:, ch, h], color=colr, ls=ls, lw=0.8, label=f"{name} half {h + 1}")
        ax.set_xlabel("time (ms)")
        ax.set_title("each unit at its own peak channel (both CV halves)", fontsize=8)
        ax.legend(fontsize=6)
    else:
        ax = axes["layoutA"]
        ax.text(0.5, 0.5, "raw waveform file missing", ha="center", transform=ax.transAxes)

    for key, s, u in (("snip1", s1, u1), ("snip2", s2, u2)):
        ax = axes[key]
        sn = sd.snippet(s, u)
        if sn is not None:
            img = np.nanmean(sn, axis=2).T  # channels x time
            lim = np.nanmax(np.abs(img)) or 1
            ax.imshow(img, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
            ax.set_title(f"DNN input {s}/{u}", fontsize=8)
            ax.set_xlabel("time sample", fontsize=7)
            ax.set_ylabel("channel (sorted)", fontsize=7)
        else:
            ax.text(0.5, 0.5, "no snippet", ha="center", transform=ax.transAxes)
        ax.tick_params(labelsize=6)

    ax = axes["isi"]
    bins = np.logspace(np.log10(0.5), np.log10(2000), 60)
    for s, u, colr in ((s1, u1, "k"), (s2, u2, "#E41A1C")):
        st = sd.spike_times(s, u)
        if len(st) > 1:
            isi = np.diff(st) * 1000
            dur = st[-1] - st[0]
            ax.hist(isi, bins=bins, histtype="step", density=True, color=colr,
                    label=f"{s}/{u}: {len(st)} spikes, {len(st) / max(dur, 1e-9):.1f} Hz")
    ax.set_xscale("log")
    ax.set_xlabel("ISI (ms)")
    ax.set_title("ISI distributions", fontsize=8)
    ax.legend(fontsize=6)

    ax = axes["depth"]
    depths = [("uncorrected", raw1[DEPTH], raw2[DEPTH])]
    depths += [(f"after {tag}", row[f"depth1_{tag}"], row[f"depth2_{tag}"]) for tag in ("A", "B")]
    for x, (_, d1, d2) in enumerate(depths):
        ax.plot([x - 0.1, x + 0.1], [d1, d2], "o-", color="k")
        ax.text(x + 0.15, (d1 + d2) / 2, f"Δ {d2 - d1:+.0f} µm", fontsize=8, va="center")
    ax.set_xticks(range(len(depths)))
    ax.set_xticklabels([n for n, _, _ in depths], fontsize=7)
    ax.set_xlim(-0.5, len(depths) - 0.2)
    ax.set_ylabel("centroid depth (µm)")
    ax.set_title("unit 1 (left dot) → unit 2 (right dot)", fontsize=8)

    ax = axes["table"]
    ax.axis("off")
    lines = [f"{cat_label}", f"RecSes {s1} unit {u1} -> RecSes {s2} unit {u2}",
             f"A = {A}", f"B = {B}", ""]
    lines.append(f"{'':18s}{'A':>8s}{'B':>8s}")
    lines.append(f"{'match fwd/rev':18s}{f'{int(row.match_A)}/{row.match_A_rev:.0f}':>8s}"
                 f"{f'{int(row.match_B)}/{row.match_B_rev:.0f}':>8s}")
    for label, names in MODEL_SCORES.items():
        ca, cb = model_col(row.to_frame().T, A, names), model_col(row.to_frame().T, B, names)
        if ca or cb:
            va = f"{row[ca]:.3f}" if ca and pd.notna(row[ca]) else "-"
            vb = f"{row[cb]:.3f}" if cb and pd.notna(row[cb]) else "-"
            lines.append(f"{label:18s}{va:>8s}{vb:>8s}")
    pa, pb = f"UM Probabilities_{A}_rev", f"UM Probabilities_{B}_rev"
    if pa in row.index:
        lines.append(f"{'P(match) reverse':18s}{row[pa]:>8.3f}{row[pb]:>8.3f}")
    lines.append(f"{'depth Δ (um)':18s}{row.dz_A:>8.0f}{row.dz_B:>8.0f}")
    lines.append(f"{'  uncorrected':18s}{raw2[DEPTH] - raw1[DEPTH]:>8.0f}")
    lines.append("")
    for c in ("ISI_correlations", "FR_diff", "ISI_CV_diff"):
        if c in row.index and pd.notna(row[c]):
            lines.append(f"{c:18s}{row[c]:>8.3f}")
    ax.text(0, 1, "\n".join(lines), family="monospace", fontsize=8, va="top", transform=ax.transAxes)


def make_pair_axes(fig, left=0.0):
    gs = fig.add_gridspec(2, 5, left=left + 0.04, right=0.98, top=0.92, bottom=0.07, wspace=0.4, hspace=0.35)
    return {
        "layoutA": fig.add_subplot(gs[:, 0]),
        "layoutB": fig.add_subplot(gs[:, 1]),
        "peak": fig.add_subplot(gs[0, 2]),
        "snip1": fig.add_subplot(gs[0, 3]),
        "snip2": fig.add_subplot(gs[0, 4]),
        "isi": fig.add_subplot(gs[1, 2]),
        "depth": fig.add_subplot(gs[1, 3]),
        "table": fig.add_subplot(gs[1, 4]),
    }


def export_pairs(pairs, ctx, out_dir, n):
    import matplotlib.pyplot as plt

    sessions = ctx.sessions
    for cat in CATEGORIES:
        sub = pairs[pairs.cat == cat].head(n)
        if sub.empty:
            continue
        d = os.path.join(out_dir, "pairs", cat)
        os.makedirs(d, exist_ok=True)
        for i, (_, row) in enumerate(sub.iterrows()):
            fig = plt.figure(figsize=(21, 9))
            axes = make_pair_axes(fig)
            label = f"{cat} {i + 1}/{(pairs.cat == cat).sum()}"
            draw_pair(fig, axes, row, ctx, label)
            fig.suptitle(label)
            fig.savefig(os.path.join(d, f"{i + 1:03d}_s{sessions[0]}u{int(row.ID1)}_s{sessions[1]}u{int(row.ID2)}.png"), dpi=110)
            plt.close(fig)
        print(f"Exported {len(sub)} {cat} pairs to {d}")


# ── browser ──────────────────────────────────────────────────────────────────


def run_browser(pairs, ctx, out_dir):
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button, RadioButtons

    A, B = ctx.models
    sessions = ctx.sessions
    cats = [c for c in CATEGORIES if (pairs.cat == c).any()]
    if not cats:
        print("No pairs matched by either model; nothing to browse.")
        return
    by_cat = {c: pairs[pairs.cat == c].reset_index(drop=True) for c in cats}
    state = {"cat": cats[0], "i": 0}

    fig = plt.figure(figsize=(21, 9.5))
    axes = make_pair_axes(fig, left=0.09)
    radio_ax = fig.add_axes([0.005, 0.6, 0.085, 0.2])
    radio = RadioButtons(radio_ax, [f"{c} ({len(by_cat[c])})" for c in cats])
    prev_b = Button(fig.add_axes([0.005, 0.5, 0.04, 0.05]), "◀ prev")
    next_b = Button(fig.add_axes([0.05, 0.5, 0.04, 0.05]), "next ▶")
    save_b = Button(fig.add_axes([0.005, 0.43, 0.085, 0.05]), "save PNG")
    fig.text(0.005, 0.36, f"A = {A}\nB = {B}\n\n←/→ pair\n↑/↓ category\ns save", fontsize=8, va="top")

    def show():
        sub = by_cat[state["cat"]]
        state["i"] %= len(sub)
        label = f"{state['cat']}  pair {state['i'] + 1}/{len(sub)}"
        draw_pair(fig, axes, sub.iloc[state["i"]], ctx, label)
        fig.suptitle(f"{label}   (A = {A}, B = {B})")
        fig.canvas.draw_idle()

    def on_radio(label):
        state["cat"], state["i"] = label.split(" ")[0], 0
        show()

    def step(k):
        state["i"] += k
        show()

    def save(_=None):
        sub = by_cat[state["cat"]]
        row = sub.iloc[state["i"]]
        d = os.path.join(out_dir, "pairs", state["cat"])
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, f"s{sessions[0]}u{int(row.ID1)}_s{sessions[1]}u{int(row.ID2)}.png")
        fig.savefig(p, dpi=110)
        print(f"Saved {p}")

    def on_key(event):
        if event.key == "right":
            step(1)
        elif event.key == "left":
            step(-1)
        elif event.key in ("up", "down"):
            j = (cats.index(state["cat"]) + (1 if event.key == "down" else -1)) % len(cats)
            radio.set_active(j)  # calls on_radio
        elif event.key == "s":
            save()

    radio.on_clicked(on_radio)
    prev_b.on_clicked(lambda _: step(-1))
    next_b.on_clicked(lambda _: step(1))
    save_b.on_clicked(save)
    fig.canvas.mpl_connect("key_press_event", on_key)
    show()
    plt.show()


# ── main ─────────────────────────────────────────────────────────────────────


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mouse", required=True)
    ap.add_argument("--probe", required=True)
    ap.add_argument("--loc", required=True)
    ap.add_argument("--sessions", type=int, nargs=2, required=True, metavar=("S1", "S2"), help="RecSes numbers")
    ap.add_argument("--models", nargs=2, default=["DeepUnitMatch", "DUM_pairCandidates"], metavar=("A", "B"))
    ap.add_argument("--group", default=None, help="sql.py group database (default: first holding both models)")
    ap.add_argument("--match-def", choices=("matches", "uid"), default="matches")
    ap.add_argument("--cache", default=os.path.join(os.path.expanduser("~"), "um_inspect_cache"))
    ap.add_argument("--out", default=None, help="default: <cache>/<mouse>_<probe>_<loc>_s<S1>-<S2>")
    ap.add_argument("--no-gui", action="store_true")
    ap.add_argument("--export", type=int, default=0, metavar="N")
    args = ap.parse_args()

    if args.no_gui:
        import matplotlib

        matplotlib.use("Agg")

    models, sessions = args.models, tuple(args.sessions)
    if args.group:
        group, group_models = args.group, cfg.MODEL_GROUPS.get(args.group, models)
    else:
        group, group_models = group_for(models)
    db = cfg.database_path(group)
    table = f"{args.mouse}_{args.probe}_{args.loc}"
    os.makedirs(args.cache, exist_ok=True)
    out_dir = args.out or os.path.join(args.cache, f"{table}_s{sessions[0]}-{sessions[1]}_{models[0]}_vs_{models[1]}")
    os.makedirs(out_dir, exist_ok=True)

    loc_dir = os.path.join(cfg.ANALYSIS_OUTPUT, args.mouse, args.probe, args.loc)
    info_a, info_b = ModelInfo(os.path.join(loc_dir, models[0])), ModelInfo(os.path.join(loc_dir, models[1]))
    sd = SessionData(info_a.param["KS_dirs"],
                     os.path.join(loc_dir, models[0], "tmp_waveforms", "processed_waveforms"),
                     info_a.param)
    ctx = PairContext(sd, info_a, info_b, models, sessions)

    rows = load_rows(db, table, sessions, models, group_models, args.cache)
    counts = load_location_counts(db, table, models, group_models, args.cache, args.match_def)
    pairs = add_categories(rows, models, sessions, args.match_def)
    pairs = add_depths(pairs, info_a, info_b, sessions)
    prob_b = f"UM Probabilities_{models[1]}"
    pairs = pairs.sort_values(["cat", prob_b], ascending=[True, False])
    same = rows[(rows.RecSes1 == rows.RecSes2) & (rows.ID1 == rows.ID2)]

    print(pairs.cat.value_counts().to_string())
    diff = pairs[pairs.cat != "neither"]
    diff.to_csv(os.path.join(out_dir, "matched_pairs.csv"), index=False)
    title = (f"{table}, RecSes {sessions[0]} → {sessions[1]}: A = {models[0]}, B = {models[1]} "
             f"(group {group}, match = {args.match_def})")
    plot_overview(pairs, same, counts, info_a, info_b, models, sessions, title,
                  os.path.join(out_dir, "overview.png"))
    if args.export:
        export_pairs(pairs, ctx, out_dir, args.export)
    if not args.no_gui:
        run_browser(pairs, ctx, out_dir)


if __name__ == "__main__":
    main()
