# Batch wrapper: runs DeepUnitMatch and UMPy on the *merged* dataset produced by
# generate_merged_dataset.py.
#
# generate_merged_dataset.py builds a fully self-contained merged tree: for every
# original (pre-merge) DeepUnitMatch output folder
#    DUM_NONMERGED_DATAPATH/<X>/DeepUnitMatch
# (one UMparam.pickle-holding folder per probe/depth group) it mirrors *every*
# entry in that group's KS_dirs list — not just the ones that had good units in
# the original comparison — into
#    BASE_INPUT/<X>/DeepUnitMatch/<0, 1, 2, ...>/
# each numbered subfolder getting that original session's KS-style files
# (spike_times.npy, channel_positions.npy, cluster_info.tsv, and a
# cluster_bc_unitType.tsv that generate_merged_dataset.py always *derives* from
# that group's UnitMatch.mat GoodID rather than copying the session's own raw
# bombcell output — see write_synthetic_bc_unit_type_tsv() there for why) plus
# the merged RawSpikes waveforms (qMetrics/RawWaveforms) and a merged
# spike_clusters.npy (units merged within a session are folded together and the
# losing unit's RawSpikes file is deleted).
#
# We therefore treat each BASE_INPUT/<X>/DeepUnitMatch folder as a complete,
# self-contained KS-style dataset in its own right: every numbered subfolder is
# a session, and good units for that session come straight from its
# cluster_bc_unitType.tsv as generated above. This script itself never consults
# UnitMatch.mat/UMparam.pickle directly — that happened once, upstream, at
# generation time.
# A unit whose TSV row still says GOOD but whose RawSpikes file is gone (it lost
# a within-session merge) is simply skipped when loading waveforms.
#
# Results are mirrored to BASE_OUTPUT (pipeline_config.ANALYSIS_OUTPUT)
# with the same subfolder structure, split into DeepUnitMatch/ and UMPy/ subfolders.
# Waveforms are loaded once per group and shared between both pipelines.

import os
import sys
import copy
import datetime
import json
import tempfile
import traceback
import numpy as np
import matplotlib

matplotlib.use("Agg")  # non-interactive backend for batch runs
import matplotlib.pyplot as plt

# ── project paths ───────────────────────────────────────────────────────────
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.dirname(_HERE))
sys.path.insert(0, os.path.join(_HERE, "DeepUnitMatch"))

import argparse

import batch_lock
import pipeline_config as cfg
import pipeline_log as plog
import UnitMatchPy.default_params as default_params
import UnitMatchPy.utils as util
import UnitMatchPy.overlord as ov
import UnitMatchPy.bayes_functions as bf
import UnitMatchPy.assign_unique_id as aid
import UnitMatchPy.save_utils as su
import UnitMatchPy.metric_functions as mf
from DeepUnitMatch.utils import param_fun
from DeepUnitMatch.testing import test
from DeepUnitMatch.utils import helpers

try:
    from convert_python_batch_output_to_matlab import convert_python_output_to_matlab
except Exception:
    convert_python_output_to_matlab = None

# ── user settings ────────────────────────────────────────────────────────────
# Paths come from pipeline_config.py (step 4: merged data -> analysis output).
# Every other merged-data runner (extramodels, baselines, maxdist sweep,
# nodrift, spatialonly, scoreswap, EMD, DANT, xval) takes its roots from here.
BASE_INPUT = cfg.MERGED_DATA
BASE_OUTPUT = cfg.ANALYSIS_OUTPUT

DEVICE = "cuda" if test.torch.cuda.is_available() else "cpu"
print(f"Device: {DEVICE}")
THRESH = 0.5
# Sentinel-based skip check: a group is treated as done when its
# MatchingOverview.png exists AND (REDO_FROM_DATE is None, or the file is at
# least that new). Set REDO_FROM_DATE to the date a fix landed (e.g. the DUM
# adaptive-prior/threshold fix) so only output computed before that date gets
# redone -- results a concurrent/earlier run already redid since then are
# correctly recognised as up to date instead of being reprocessed forever.
# Set to None to fall back to plain "skip if present". Set to a far-future
# date for the old unconditional REDO=True behaviour.
REDO_FROM_DATE = cfg.REDO_FROM_DATE
WRITE_MATLAB_COMPAT = False


# ── good-unit helpers ─────────────────────────────────────────────────────────


def build_good_units_from_labels(unit_label_paths):
    """
    Determine good units per session directly from each session's own unit-label
    TSV (as copied into the merged tree by generate_merged_dataset.py), using the
    same GOOD / NON-SOMA GOOD (bombcell) or 'good' (cluster_group.tsv) criteria as
    util.load_good_waveforms.

    Returns a list (one entry per session) of (N, 1) float arrays of cluster IDs.
    """
    good_units = []
    for path in unit_label_paths:
        labels = util.load_tsv(path)
        if os.path.basename(path) == "cluster_bc_unitType.tsv":
            idx = np.isin(labels[:, 1], ["GOOD", "NON-SOMA GOOD"])
        else:
            idx = labels[:, 1] == "good"
        ids = labels[idx, 0].astype(float)
        good_units.append(ids.reshape(-1, 1))
    return good_units


# ── merged-group discovery ───────────────────────────────────────────────────


def find_merged_groups():
    """
    Find merged-data groups: every 'DeepUnitMatch' folder under BASE_INPUT whose
    immediate children are numbered session folders (0, 1, 2, ...), as written by
    generate_merged_dataset.py. Each such folder is treated as a complete,
    self-contained KS-style dataset.

    Returns a list of merged_dir paths.
    """
    groups = []
    for root, dirs, _ in os.walk(BASE_INPUT):
        if os.path.basename(root) == "DeepUnitMatch" and any(d.isdigit() for d in dirs):
            groups.append(root)
    return groups


def load_waveforms_for_good_units(wave_paths, good_units_per_session, param):
    """
    Directly loads RawSpikes waveforms for the specified good units, bypassing
    the TSV-based unit-label files used by util.load_good_waveforms.

    Units with no RawSpikes file (e.g. merged away by generate_merged_dataset.py,
    which deletes the losing unit's waveform file after folding it into the
    surviving unit) are silently skipped rather than assumed present — the
    surviving unit keeps its original ID with the merged waveform.

    Sessions without any loadable unit are dropped, so session numbers
    (session_id, RecSes) count loaded sessions only. param["KS_dirs"] is
    reduced to the loaded sessions in that same order, so KS_dirs[session] is
    always the folder of that session (the functional scores, unique-ID
    assignment and DANT index it that way); the full list is kept as
    param["KS_dirs_all"], and param["session_index"][session] is the
    session's position in it (= its folder number in the merged tree).

    Returns the same tuple as util.load_good_waveforms.
    """
    n_sessions = len(wave_paths)
    waveforms = []
    actual_good_units = []
    successful_sessions = []

    for sess_idx in range(n_sessions):
        wave_path = wave_paths[sess_idx]
        g_units = good_units_per_session[sess_idx].flatten()

        if len(g_units) == 0:
            print(f"  Session {sess_idx}: no good units, skipping.")
            continue

        try:
            buf = None
            kept_ids = []
            kept_idx = []
            for j, uid in enumerate(g_units):
                p = os.path.join(wave_path, f"Unit{int(uid)}_RawSpikes.npy")
                if os.path.exists(p):
                    w = np.load(p)
                    if buf is None:
                        buf = np.zeros((len(g_units), *w.shape), dtype=w.dtype)
                    buf[j] = w
                    kept_ids.append(uid)
                    kept_idx.append(j)
                else:
                    print(f"  Note: {p} missing (unit likely merged away), skipping.")

            if not kept_ids:
                print(f"  Session {sess_idx}: no waveform files found, skipping.")
                continue

            buf = buf[kept_idx]
            waveforms.append(buf)
            actual_good_units.append(np.array(kept_ids, dtype=float).reshape(-1, 1))
            successful_sessions.append(sess_idx)

        except Exception as e:
            print(f"  Error loading session {sess_idx}: {e}")
        finally:
            try:
                del buf
            except NameError:
                pass

    if not waveforms:
        raise RuntimeError("No sessions loaded successfully.")

    if len(successful_sessions) < n_sessions:
        failed = [i for i in range(n_sessions) if i not in successful_sessions]
        print(
            f"  Warning: skipped {len(failed)} session(s) with no loadable waveforms: {failed}"
        )

    ks_dirs_all = list(param["KS_dirs"])
    param["KS_dirs_all"] = ks_dirs_all
    param["session_index"] = list(successful_sessions)
    param["KS_dirs"] = [ks_dirs_all[i] for i in successful_sessions]

    waveform = np.concatenate(waveforms, axis=0)
    n_units_per_session = np.array([w.shape[0] for w in waveforms], dtype=int)

    param["n_units"], session_id, session_switch, param["n_sessions"] = (
        util.get_session_data(n_units_per_session)
    )
    within_session = util.get_within_session(session_id, param)

    param["n_channels"] = waveform.shape[2]
    param["n_units_per_session"] = [len(g) for g in actual_good_units]

    actual_width = waveform.shape[1]
    param["spike_width"] = actual_width
    param["peak_loc"] = int(np.floor(actual_width / 2))
    param["waveidx"] = np.arange(
        param["peak_loc"] - 8, param["peak_loc"] + 15, dtype=int
    )

    return (
        waveform,
        session_id,
        session_switch,
        within_session,
        actual_good_units,
        param,
    )


# ── path helpers ─────────────────────────────────────────────────────────────


def get_save_dir(merged_dir):
    """Return the DeepUnitMatch output directory for a given merged-data group dir."""
    subfolder = os.path.relpath(os.path.dirname(merged_dir), BASE_INPUT)
    return os.path.join(BASE_OUTPUT, subfolder, "DeepUnitMatch")


def get_umpy_save_dir(merged_dir):
    """Return the UMPy output directory for a given merged-data group dir."""
    subfolder = os.path.relpath(os.path.dirname(merged_dir), BASE_INPUT)
    return os.path.join(BASE_OUTPUT, subfolder, "UMPy")


# ── run logging + unique-ID match sets ───────────────────────────────────────

LOG_STAGE = "onmerged"
SENTINEL = "MatchingOverview.png"


def group_key(merged_dir):
    """'mouse/probe/location' of a merged-data group (the key used in logs and reports)."""
    return os.path.relpath(os.path.dirname(merged_dir), BASE_INPUT).replace(os.sep, "/")


def _logged_matching_run(default_label, label_index):
    """Log every matching run (see pipeline_log.logged_run); success = SENTINEL written in save_dir.
    label_index = position of the label among the arguments after (sess, save_dir)."""

    def label_of(args, kwargs):
        rest = args[2:]
        return kwargs.get("label", rest[label_index] if len(rest) > label_index else default_label)

    # Step 1 (run_deepunitmatch_batch.py) reuses these run functions on the
    # non-merged data and sets sess["log_stage"] / sess["group"] itself.
    return plog.logged_run(
        lambda args, kwargs: args[0].get("log_stage", LOG_STAGE),
        group_of=lambda args, kwargs: args[0].get("group") or group_key(args[0]["merged_dir"]),
        condition_of=label_of,
        output_of=lambda args, kwargs: os.path.join(args[1], SENTINEL),
    )


# Unique-ID match sets written next to every run: matches defined by
# UnitMatch's unique-ID assignment (assign_unique_id) instead of the
# P > threshold matches. "<run>_AssignUniqueID" uses the intermediate IDs
# ("UID 1"/"UID 2" in MatchTable.csv), "<run>_AssignUniqueID_Conservative"
# the conservative ones. Each holds an AUC_summary.json (+ overview figure);
# plot_auc_vs_delta_days.py reads the match table of the source run.
UID_VARIANTS = {"AssignUniqueID": 1, "AssignUniqueID_Conservative": 2}  # suffix -> index in UIDs


def save_uid_match_summaries(save_dir, label, UIDs, session_id, functional_scores):
    """Write the <save_dir>_<variant> folders for one finished run."""
    session_id = np.asarray(session_id)
    across_session = session_id[:, None] != session_id[None, :]
    for suffix, uid_index in UID_VARIANTS.items():
        uid = np.asarray(UIDs[uid_index]).ravel()
        final_matches = (uid[:, None] == uid[None, :]) & across_session
        n_matches = int(np.sum(final_matches)) // 2
        out_dir = f"{save_dir}_{suffix}"
        os.makedirs(out_dir, exist_ok=True)
        su.save_auc_summary(
            out_dir,
            test.auc_summary_from_functional_scores(functional_scores, final_matches, session_id),
        )
        fig, ax = plt.subplots(figsize=(5, 5))
        im = ax.imshow(final_matches, cmap="viridis", aspect="auto")
        ax.set_title(f"{label} + {suffix} matches (n={n_matches})")
        ax.set_xlabel("Unit")
        ax.set_ylabel("Unit")
        fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, SENTINEL), dpi=150)
        plt.close(fig)
        print(f"  {label}_{suffix}: {n_matches} matches -> {out_dir}")


def results_exist(merged_dir):
    """Return True when the DeepUnitMatch sentinel output file is present and fresh (see REDO_FROM_DATE)."""
    sentinel = os.path.join(get_save_dir(merged_dir), "MatchingOverview.png")
    return batch_lock.sentinel_is_fresh(sentinel, REDO_FROM_DATE)


def ensure_matlab_compatible_output(save_dir):
    """Create UnitMatch.mat in save_dir from Python outputs when explicitly requested."""
    if not WRITE_MATLAB_COMPAT:
        return None

    out_path = os.path.join(save_dir, "UnitMatch.mat")
    if os.path.exists(out_path):
        return out_path

    if convert_python_output_to_matlab is None:
        print(
            "  WARNING: MATLAB-compatible conversion requested but the converter is unavailable."
        )
        return None

    required = [
        os.path.join(save_dir, "UMparam.pickle"),
        os.path.join(save_dir, "ClusInfo.pickle"),
        os.path.join(save_dir, "MatchProb.npy"),
        os.path.join(save_dir, "MatchTable.csv"),
        os.path.join(save_dir, "WaveformInfo.npz"),
    ]
    if not all(os.path.exists(p) for p in required):
        return None

    try:
        return convert_python_output_to_matlab(save_dir, output_mat_path=out_path)
    except Exception as e:
        print(f"  WARNING: could not create MATLAB-compatible output: {e}")
        return None


def umpy_results_exist(merged_dir):
    """Return True when the UMPy sentinel output file is present and fresh (see REDO_FROM_DATE)."""
    sentinel = os.path.join(get_umpy_save_dir(merged_dir), "MatchingOverview.png")
    return batch_lock.sentinel_is_fresh(sentinel, REDO_FROM_DATE)


def get_group_lock_path(merged_dir):
    """
    Lock file marking 'a run is currently processing this group' (DeepUnitMatch
    + UMPy together), so multiple machines pointed at the same BASE_INPUT/
    BASE_OUTPUT can split work across groups without double-processing one.
    See batch_lock.py. Named distinctly from the extramodels script's lock so
    the two scripts can run on the same group concurrently without blocking
    each other.
    """
    subfolder = os.path.relpath(os.path.dirname(merged_dir), BASE_INPUT)
    return os.path.join(BASE_OUTPUT, subfolder, ".processing.lock")


# ── shared session loader ─────────────────────────────────────────────────────


def _prep_failed(merged_dir, message, status="failed", tb=None):
    """Print + log why a group could not be prepared; returns None for the caller to return."""
    print(f"  {'SKIPPING' if status == 'skipped' else 'ERROR'}: {message}")
    plog.log_event(LOG_STAGE, group_key(merged_dir), "prepare_session", status, message, tb)
    return None


def _prepare_session(merged_dir):
    """Load a merged-data group (see _prepare_session_impl); every failure is logged and gives None."""
    try:
        return _prepare_session_impl(merged_dir)
    except Exception as e:
        return _prep_failed(merged_dir, f"{type(e).__name__}: {e}", tb=traceback.format_exc())


def _prepare_session_impl(merged_dir):
    """
    Load and validate everything shared by both pipelines:
      merged KS dirs → params → probe check → merged waveforms.

    merged_dir is treated as a complete, self-contained KS-style dataset: every
    numbered subfolder (0, 1, 2, ...) is a session, discovered directly on disk
    (see module docstring for why we don't consult the pre-merge UnitMatch.mat /
    UMparam.pickle). Good units per session come from that session's own
    cluster_bc_unitType.tsv; a unit whose TSV row still says GOOD but lost a
    within-session merge (RawSpikes file gone) is dropped by
    load_waveforms_for_good_units.

    Returns a dict with all session data, or None on failure.
    Both run functions receive this dict and work on an independent copy of param
    so that mutations in one pipeline do not affect the other.
    """
    session_names = sorted(
        (
            d
            for d in os.listdir(merged_dir)
            if d.isdigit() and os.path.isdir(os.path.join(merged_dir, d))
        ),
        key=int,
    )
    if not session_names:
        return _prep_failed(merged_dir, f"no numbered session folders found under {merged_dir}")

    ks_dirs = [os.path.join(merged_dir, d) for d in session_names]
    print(f"  {len(ks_dirs)} session(s): {session_names}")

    try:
        wave_paths, unit_label_paths, channel_pos = util.paths_from_KS(ks_dirs)
    except Exception as e:
        traceback.print_exc()
        return _prep_failed(merged_dir, f"paths_from_KS: {type(e).__name__}: {e}", tb=traceback.format_exc())

    good_units_per_session = build_good_units_from_labels(unit_label_paths)
    for i, d in enumerate(ks_dirs):
        print(f"    [{i}] {d}  ({len(good_units_per_session[i])} good units)")

    param = {"KS_dirs": ks_dirs}
    param = default_params.get_default_param(param=param)
    param = util.get_probe_geometry(channel_pos[0], param)

    # ── probe compatibility check ────────────────────────────────────────────
    # channel_pos entries are (nChan, 2) or (nChan, 3); when 3-col the first
    # column is a shank/depth offset so x is column index 1, otherwise 0.
    cp = channel_pos[0]
    x_col = cp[:, 1] if cp.shape[1] == 3 else cp[:, 0]
    actual_n_xchannelpos = int(len(np.unique(x_col)))
    unique_x = np.unique(x_col)
    x_gaps = np.diff(np.sort(unique_x))
    n_shanks = int(np.sum(x_gaps > 50)) + 1
    if actual_n_xchannelpos != param["n_xchannelpos"] * n_shanks:
        return _prep_failed(
            merged_dir,
            f"probe has {actual_n_xchannelpos} x-column position(s) across "
            f"{n_shanks} shank(s), expected a multiple of {param['n_xchannelpos']} "
            f"({param['n_xchannelpos'] * n_shanks}). "
            f"Set param['n_xchannelpos'] = {actual_n_xchannelpos // n_shanks} to process this probe type.",
            status="skipped",
        )

    print("Loading merged waveforms …")
    try:
        waveform, session_id, session_switch, within_session, good_units, param = (
            load_waveforms_for_good_units(wave_paths, good_units_per_session, param)
        )
    except Exception as e:
        traceback.print_exc()
        return _prep_failed(merged_dir, f"loading waveforms: {type(e).__name__}: {e}", tb=traceback.format_exc())

    # one entry per loaded session, like KS_dirs (UMPy indexes channel_pos[session_id])
    channel_pos = [channel_pos[i] for i in param["session_index"]]
    param["good_units"] = good_units
    print(
        f"  {waveform.shape[0]} units across {param['n_sessions']} session(s) after merging"
    )

    sess = {
        "merged_dir": merged_dir,
        "channel_pos": channel_pos,
        "waveform": waveform,
        "session_id": session_id,
        "session_switch": session_switch,
        "within_session": within_session,
        "good_units": good_units,
        "param": param,
    }
    return restrict_to_snippet_units(sess)


def restrict_to_snippet_units(sess):
    """
    Keep only units both methods can use, so DeepUnitMatch and UMPy are always
    run and evaluated on exactly the same units:

    1. units whose waveform contains any NaN/Inf are removed. In the October
       2026 step-1 run these were whole sessions whose second-half waveform was
       entirely NaN (e.g. CB018 location 1, one session of 25 units); UMPy's
       parameter extraction fails on them, and get_snippets would silently
       replace the missing half with a copy of the first half.
    2. units the DNN preprocessing (param_fun.get_snippets) rejects are
       removed: units whose channel neighbourhood can't be laid out as the
       expected columns per shank (units near the probe's top/bottom edge are
       padded, not skipped). In the previous run no unit was skipped.

    Sessions left without units are dropped (see keep_units). Counts are
    printed and logged per location. The snippets are written to a local
    temporary folder and discarded.
    """
    waveform = sess["waveform"]
    unit_ids = np.concatenate(sess["good_units"]).ravel()
    session_id = np.asarray(sess["session_id"])

    finite = np.isfinite(waveform).all(axis=tuple(range(1, waveform.ndim)))
    finite_idx = np.flatnonzero(finite)
    notes = []
    if not finite.all():
        per_session = {
            int(sess["param"]["session_index"][s]): int(n)
            for s, n in zip(*np.unique(session_id[~finite], return_counts=True))
        }
        notes.append(f"{int((~finite).sum())} unit(s) with non-finite waveform values removed "
                     f"(session folder: n units) {per_session}")
    if len(finite_idx) == 0:
        raise RuntimeError("every unit has non-finite waveform values")

    param = copy.deepcopy(sess["param"])
    with tempfile.TemporaryDirectory() as tmp:
        _, _, kept = param_fun.get_snippets(
            waveform[finite_idx], sess["channel_pos"], session_id[finite_idx], save_path=tmp, unit_ids=unit_ids[finite_idx], param=param,
        )
    kept_idx = finite_idx[np.asarray(kept, dtype=int)]
    n_rejected = len(finite_idx) - len(kept_idx)
    sess["n_units_dropped_by_snippets"] = int(n_rejected)
    if n_rejected:
        notes.append(f"{n_rejected} unit(s) rejected by get_snippets removed: "
                     f"{np.setdiff1d(unit_ids[finite_idx], unit_ids[kept_idx]).tolist()}")

    if len(kept_idx) < len(waveform):
        n_sessions_before = sess["param"]["n_sessions"]
        keep_units(sess, kept_idx)
        if sess["param"]["n_sessions"] < n_sessions_before:
            notes.append(f"{n_sessions_before - sess['param']['n_sessions']} session(s) left without units, dropped")
    if sess["param"]["n_sessions"] < 2:
        notes.append(f"single session ({len(sess['waveform'])} units): no across-session pairs")

    if notes:
        message = "; ".join(notes)
        print(f"  WARNING: {message} (for every method)")
        plog.log_event(
            sess.get("log_stage", LOG_STAGE),
            sess.get("group") or group_key(sess["merged_dir"]),
            "prepare_session", "done", message,
        )
    return sess


def keep_units(sess, kept_idx):
    """
    Restrict a loaded session dict to the units kept_idx (indices into the
    current unit order), in place. Sessions left without units are removed
    altogether -- from session_id/session_switch numbering, good_units,
    channel_pos, param["KS_dirs"] and param["session_index"] -- exactly as the
    loader drops sessions without loadable units, so every per-session list
    stays aligned with session_id.
    """
    kept_idx = np.sort(np.asarray(kept_idx, dtype=int))
    param = sess["param"]
    old_session_id = np.asarray(sess["session_id"])
    old_switch = np.asarray(sess["session_switch"])
    kept_sessions = np.unique(old_session_id[kept_idx])

    good_units = []
    for s in kept_sessions:
        start, end = int(old_switch[s]), int(old_switch[s + 1])
        in_session = kept_idx[(kept_idx >= start) & (kept_idx < end)] - start
        good_units.append(sess["good_units"][s][in_session])

    n_units_per_session = np.array([len(g) for g in good_units], dtype=int)
    param["n_units"], session_id, session_switch, param["n_sessions"] = (
        util.get_session_data(n_units_per_session)
    )
    within_session = util.get_within_session(session_id, param)
    param["good_units"] = good_units
    param["n_units_per_session"] = n_units_per_session.tolist()
    param["KS_dirs"] = [param["KS_dirs"][s] for s in kept_sessions]
    param["session_index"] = [param["session_index"][s] for s in kept_sessions]
    sess.update(
        waveform=sess["waveform"][kept_idx],
        session_id=session_id,
        session_switch=session_switch,
        within_session=within_session,
        good_units=good_units,
        channel_pos=[sess["channel_pos"][s] for s in kept_sessions],
        param=param,
    )
    return sess


# ── DeepUnitMatch pipeline ────────────────────────────────────────────────────


# DeepUnitMatch runs through exactly the same matching pipeline as UMPy
# (run_umpy_core: per-session-pair score alignment before drift correction,
# drift correction, one Naive Bayes fitted over the whole dataset with its
# prior, match threshold, unique-ID assignment); only the scores differ.
# UMPy uses its six engineered metrics; DeepUnitMatch uses the DNN similarity
# plus UMPy's centroid distance. In the total score (thresholds, candidate
# pairs, drift correction) the similarity is weighted 5:1 against the
# distance, i.e. the same ratio as UMPy's five waveform metrics to its one
# centroid distance; the Naive Bayes uses the two scores as its predictors.
DUM_SCORES = ["similarity", "centroid_dist"]
# UMPy's six scores (ov.extract_metric_scores): five waveform metrics + the centroid distance
UMPY_SCORES = ["amp_score", "spatial_decay_score", "centroid_overlord_score", "centroid_dist",
               "waveform_score", "trajectory_score"]
DUM_SCORE_WEIGHTS = {"similarity": 5, "centroid_dist": 1}
# Output folder of the previous, DeepUnitMatch-specific pipeline
# (run_deep_unit_match_core: per-session-pair thresholds and Naive Bayes),
# kept as one extra condition to check what unifying the pipelines changes.
LEGACY_SUBFOLDER = "DUM_legacy"


def dnn_similarity_score(sim_matrix):
    """
    DNN cosine similarity [-1, 1] -> [0, 1] score, (sim + 1) / 2.

    Every UMPy score lives in [0, 1]: the Naive Bayes kernels are histograms
    over [0, 1] (bayes_functions.get_parameter_kernels) and predictions snap
    each value to the nearest bin. Raw negative similarities would be left out
    of the kernels but scored as 0. The mapping is monotonic, so no
    information is lost.
    """
    return (np.asarray(sim_matrix, dtype=float) + 1) / 2


def run_dum_core(sess, save_dir, model, label="DeepUnitMatch", niter=2, score_weights=None,
                 candidates="location", bayes="location", prior="candidates", final_rule="oneDirection",
                 drift_to_use=None, drift_within_max_dist=False):
    """DeepUnitMatch through the shared UMPy pipeline (see DUM_SCORES above).
    score_weights / candidates / bayes / drift_to_use: pipeline variants (see run_umpy_core)."""
    return run_umpy_core(
        sess,
        save_dir,
        label=label,
        to_use=DUM_SCORES,
        model=model,
        niter=niter,
        score_weights=score_weights or DUM_SCORE_WEIGHTS,
        candidates=candidates,
        bayes=bayes,
        prior=prior,
        final_rule=final_rule,
        drift_to_use=drift_to_use,
        drift_within_max_dist=drift_within_max_dist,
    )


def load_dum_model(path=None):
    """
    The DeepUnitMatch model of the step-4 runs on the merged data: by default
    the main paper model (cfg.PAPER_MODEL_PATH, trained by
    train_paper_models.py --jobs paper). Fails loudly when it isn't there,
    rather than silently falling back to another model.
    """
    path = path or cfg.PAPER_MODEL_PATH
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"{path} not found: train the paper model first "
            "(python train_paper_models.py --jobs paper --stage train --only DUM_paper)"
        )
    print(f"Loading DeepUnitMatch model {path} …")
    return test.load_trained_model(device=DEVICE, read_path=path)


def run_deep_unit_match(sess, model=None):
    """Run DeepUnitMatch (the paper model unless given) for one pre-loaded session."""
    merged_dir = sess["merged_dir"]
    save_dir = get_save_dir(merged_dir)

    if model is None:
        model = load_dum_model()

    run_dum_core(sess, save_dir, model, label="DeepUnitMatch")


def get_legacy_save_dir(merged_dir):
    return os.path.join(os.path.dirname(get_save_dir(merged_dir)), LEGACY_SUBFOLDER)


def legacy_results_exist(merged_dir):
    sentinel = os.path.join(get_legacy_save_dir(merged_dir), "MatchingOverview.png")
    return batch_lock.sentinel_is_fresh(sentinel, REDO_FROM_DATE)


def run_deep_unit_match_legacy(sess, model=None):
    """Previous DeepUnitMatch-specific pipeline (run_deep_unit_match_core), saved to DUM_legacy/."""
    if model is None:
        model = load_dum_model()
    run_deep_unit_match_core(
        sess, get_legacy_save_dir(sess["merged_dir"]), model, label=LEGACY_SUBFOLDER
    )


@_logged_matching_run(default_label="DeepUnitMatch", label_index=1)
def run_deep_unit_match_core(
    sess,
    save_dir,
    model,
    label="DeepUnitMatch",
    spatial_only=False,
    total_score_for_threshold=False,
    use_umpy_totalscore=False,
    apply_drift_correction=True,
):
    """
    Run the full DeepUnitMatch pipeline for one pre-loaded session, given an
    already-loaded model and an explicit output directory.

    Factored out of run_deep_unit_match() so alternative trained models (see
    run_deepunitmatch_batch_onMerged_extramodels.py) can reuse the exact same
    inference/matching/saving logic against a different checkpoint and save_dir.

    spatial_only : bool, optional
        When True, the DNN is never loaded/run (model may be None): sim_matrix
        is instead a constant all-ones array, so every downstream step (the
        drift-correction pre-pass, best-match selection, the final Bayes step)
        runs completely unmodified with a uniformly uninformative 'similarity'
        input, leaving centroid distance as the only real signal. With
        sim_matrix constant, test.get_threshold (called inside the pre-pass'
        test.get_matches to set the Prob > threshold cutoff) has no
        well-defined on/off-diagonal KDE intersection, so it special-cases
        constant input to return threshold=0 -- every pair then passes that
        check, leaving get_matches' spatial (position-based) filter as the
        only thing selecting drift-correction candidates. See
        run_deepunitmatch_batch_onMerged_spatialonly.py.
    total_score_for_threshold : bool, optional
        When True, the per-pair adaptive-prior estimate (mf.get_threshold /
        n_expected_matches) is computed from a combined total_score -- the
        normalised sum of scores_to_incl, via mf.get_total_score, exactly the
        way UMPy builds its own total_score -- instead of from sim_mat alone.
        Needed whenever sim_mat carries no real information (spatial_only):
        counting how many pairs exceed a threshold on a *constant* sim_mat is
        ill-posed (every pair is either above or below it, there's no
        meaningful split), which otherwise drives the Bayes prior to an
        extreme (every pair forced to probability 0 or 1, regardless of
        centroid distance). Folding centroid_dist into total_score fixes this
        because the constant term drops out under total_score's min-max
        normalisation, leaving a threshold estimate driven by centroid_dist
        alone -- centroid_dist is real, so the split is meaningful again.
        Default False leaves sim_mat driving the estimate, matching the
        non-ablated pipeline's original behaviour exactly.
    use_umpy_totalscore : bool, optional
        When True, the DNN is never loaded/run (model may be None): sim_matrix
        is instead UMPy's own TotalScore, computed by running
        ov.extract_metric_scores on this same session's extracted waveform
        properties (deep-copied, so it can't share mutable state with this
        function's own extracted_wave_properties/param). Every downstream
        step then runs exactly as normal with that real, non-constant score
        in place of the DNN's -- no need for the spatial_only/
        total_score_for_threshold special-casing, since UMPy's TotalScore
        varies naturally across pairs. Used by
        run_deepunitmatch_batch_onMerged_scoreswap.py to test whether
        DUM/UMPy performance differences come from the underlying score or
        from the two pipelines' other architectural differences.
    apply_drift_correction : bool, optional
        When False, mf.drift_n_sessions is never called: avg_centroid/
        avg_waveform_per_tp stay exactly as extract_parameters produced them,
        so centroid_dist and every downstream step use uncorrected waveforms.
        The pre-pass itself still runs unconditionally -- it also builds
        pair_matches_cache, which the final per-session-pair Bayes loop reuses
        as its supervised match/non-match labels regardless of drift
        correction, so skipping it isn't an option. Default True matches the
        non-ablated pipeline's original behaviour exactly. See
        run_deepunitmatch_batch_onMerged_nodrift.py.
    """
    merged_dir = sess["merged_dir"]
    print(f"\n--- {label}: {merged_dir}")

    tmp_path = os.path.join(save_dir, "tmp_waveforms")
    print(f"Save dir : {save_dir}")
    os.makedirs(save_dir, exist_ok=True)
    os.makedirs(tmp_path, exist_ok=True)

    # work on independent copies so UMPy (running after) sees clean state
    param = copy.deepcopy(sess["param"])
    waveform = sess["waveform"]
    session_id = sess["session_id"]
    session_switch = sess["session_switch"]
    good_units = sess["good_units"]
    channel_pos = sess["channel_pos"]
    within_session = sess["within_session"]

    # ── preprocess with DeepUnitMatch (get_snippets → HDF5) ─────────────────
    print("Preprocessing waveforms (get_snippets) …")
    unit_ids = np.concatenate(param["good_units"]).squeeze()
    try:
        _, _, kept_idx = param_fun.get_snippets(
            waveform,
            channel_pos,
            session_id,
            save_path=tmp_path,
            unit_ids=unit_ids,
            param=param,
        )
    except Exception as e:
        print(f"  ERROR in get_snippets: {e}")
        traceback.print_exc()
        return

    # re-sync arrays if any units were rejected by get_snippets
    if len(kept_idx) < len(waveform):
        waveform, session_id, session_switch, within_session, good_units, param = (
            util.filter_units_by_index(
                waveform, session_id, session_switch, good_units, kept_idx, param
            )
        )

    data_dir = os.path.join(tmp_path, "processed_waveforms")

    # ── Naive Bayes matching ─────────────────────────────────────────────────
    print("Running Naive Bayes matching …")
    clus_info = {
        "good_units": param["good_units"],
        "session_switch": session_switch,
        "session_id": session_id,
        "original_ids": np.concatenate(param["good_units"]),
    }
    extracted_wave_properties = ov.extract_parameters(
        waveform, channel_pos, clus_info, param
    )
    sessions = np.unique(session_id)

    # ── similarity score ─────────────────────────────────────────────────────
    if spatial_only:
        # No DNN: a constant all-ones matrix carries no information, so every
        # downstream step below runs exactly as it does normally.
        sim_matrix = np.ones((len(waveform), len(waveform)))
    elif use_umpy_totalscore:
        print("Computing UMPy TotalScore (in place of DNN similarity) …")
        sim_matrix, _, _, _ = ov.extract_metric_scores(
            copy.deepcopy(extracted_wave_properties),
            session_switch,
            within_session,
            copy.deepcopy(param),
            niter=2,
        )
    else:
        print("Running DeepUnitMatch inference …")
        try:
            sim_matrix = test.inference(model, data_dir)
        except Exception as e:
            print(f"  ERROR in inference: {e}")
            traceback.print_exc()
            return

    # ── pre-pass: collect labels for all session pairs → shared drift correction ──
    # Build a global labels matrix from pairwise matches across every pair, then
    # call mf.drift_n_sessions — the same function UMPy uses — so both pipelines
    # share a single, consistent drift-correction mechanism.
    n_total = waveform.shape[0]
    labels_full = np.eye(n_total)
    pair_matches_cache = {}

    print("  Pre-pass: collecting labels for drift correction ...")
    for r1 in sessions:
        for r2 in sessions:
            if r1 >= r2:
                continue
            mask = np.isin(session_id, [r1, r2])
            sim_mat = sim_matrix[mask][:, mask]
            indices = np.where(mask)[0]
            n = int(np.sum(mask))

            df = helpers.create_dataframe(
                [param["good_units"][r1], param["good_units"][r2]],
                sim_mat,
                session_list=[r1, r2],
            )
            matches = test.get_matches(
                df, sim_mat, session_id[indices], data_dir, dist_thresh=param["max_dist"]
            )
            pair_matches_cache[(r1, r2)] = matches

            subsessionid = np.array(
                [r1] * len(param["good_units"][r1])
                + [r2] * len(param["good_units"][r2])
            )
            labels_pair = np.eye(n)
            for (recses1, recses2), group in matches.groupby(by=["RecSes1", "RecSes2"]):
                asmatrix = (
                    group["match"]
                    .values.reshape(
                        len(param["good_units"][recses1]),
                        len(param["good_units"][recses2]),
                    )
                    .astype(int)
                )
                labels_pair[
                    np.ix_(subsessionid == recses1, subsessionid == recses2)
                ] = asmatrix
            labels_full[np.ix_(indices, indices)] = labels_pair

    # Apply drift correction on full arrays — identical mechanism to UMPy.
    # sim_matrix serves as total_score so get_good_matches can de-duplicate pairs.
    avg_centroid = extracted_wave_properties["avg_centroid"].copy()
    avg_waveform_per_tp = extracted_wave_properties["avg_waveform_per_tp"].copy()
    if apply_drift_correction:
        _, avg_centroid, avg_waveform_per_tp = mf.drift_n_sessions(
            labels_full.astype(bool),
            session_switch,
            avg_centroid,
            avg_waveform_per_tp,
            sim_matrix,
            param,
        )

    # ── Bayes loop: use drift-corrected arrays ────────────────────────────────
    probs = np.zeros(sim_matrix.shape)
    distance_matrix = np.zeros(sim_matrix.shape)

    for r1 in sessions:
        for r2 in sessions:
            if r1 >= r2:
                continue

            mask = np.isin(session_id, [r1, r2])
            sim_mat = sim_matrix[mask][:, mask]
            n = int(np.sum(mask))
            indices = np.where(mask)[0]

            matches = pair_matches_cache[(r1, r2)]

            labels = np.eye(n)
            subsessionid = np.array(
                [r1] * len(param["good_units"][r1])
                + [r2] * len(param["good_units"][r2])
            )
            for (recses1, recses2), group in matches.groupby(by=["RecSes1", "RecSes2"]):
                asmatrix = (
                    group["match"]
                    .values.reshape(
                        len(param["good_units"][recses1]),
                        len(param["good_units"][recses2]),
                    )
                    .astype(int)
                )
                labels[np.ix_(subsessionid == recses1, subsessionid == recses2)] = (
                    asmatrix
                )

            # use drift-corrected waveform (masked to this session pair)
            avg_waveform_per_tp_pair = avg_waveform_per_tp[:, mask, :, :]
            avg_waveform_per_tp_flip = mf.flip_dim(avg_waveform_per_tp_pair, param, n)
            euclid_dist = mf.get_Euclidean_dist(avg_waveform_per_tp_flip, param, n)
            centroid_dist, _ = mf.centroid_metrics(euclid_dist, param)

            scores_to_incl = {"similarity": sim_mat, "distance": centroid_dist}
            n_units = int(np.sqrt(len(matches)))

            # Adaptive match-count prior, mirroring UMPy's post-drift-correction
            # n_expected_matches estimate (overlord.extract_metric_scores,
            # is_first_pass=False) instead of a fixed "2 expected matches per
            # unit" heuristic. raw_dist is the same peak-timepoint,
            # min-over-flips physical distance (um) that centroid_metrics()
            # above rescales into centroid_dist -- reused here unscaled.
            waveidx_arr = np.asarray(param["waveidx"])
            peak_idx = int(np.flatnonzero(waveidx_arr == param["peak_loc"])[0])
            raw_dist = np.nanmin(euclid_dist[:, peak_idx, :, :], axis=1)
            within_session_pair = within_session[np.ix_(mask, mask)]
            include_these_pairs_idx = raw_dist < param["max_dist"]
            param_pair = dict(param, n_units=n_units)
            if total_score_for_threshold:
                threshold_score, _ = mf.get_total_score(scores_to_incl, param_pair)
            else:
                threshold_score = sim_mat
            thrs_opt = mf.get_threshold(
                threshold_score, within_session_pair, raw_dist, param_pair, is_first_pass=False
            )
            n_expected_matches = int(
                np.sum((threshold_score > thrs_opt) & include_these_pairs_idx)
            )
            n_candidate_pairs = max(int(np.sum(include_these_pairs_idx)), 1)
            prior_match = 1 - (n_expected_matches / n_candidate_pairs)
            priors = np.array([prior_match, 1 - prior_match])

            parameter_kernels = bf.get_parameter_kernels(
                scores_to_incl, labels, np.unique(labels), param
            )
            predictors = np.stack(list(scores_to_incl.values()), axis=2)
            probability = bf.apply_naive_bayes(
                parameter_kernels, priors, predictors, param, np.unique(labels)
            )
            prob_matrix = probability[:, 1].reshape(n_units, n_units)

            probs[np.ix_(mask, mask)] = prob_matrix
            distance_matrix[np.ix_(mask, mask)] = centroid_dist

    # ── final matches ────────────────────────────────────────────────────────
    match_threshold = param.get("match_threshold", THRESH)
    final_matches = test.directional_filter_matrix(probs, session_id, match_threshold)
    n_matches = int(np.sum(final_matches)) // 2
    print(f"  {n_matches} matches found (threshold={match_threshold})")

    # ── assign unique IDs ────────────────────────────────────────────────────
    UIDs = aid.assign_unique_id(probs, param, clus_info)

    # ── performance metrics (AUC against functional scores) ──────────────────
    functional_scores = {}
    try:
        isicorr = test.ISI_correlations(param)
        auc_isi = test.AUC(final_matches, isicorr, session_id)
        print(f"AUC (ISI correlations):            {auc_isi:.3f}")
        functional_scores["ISI_correlations"] = isicorr

        isikl = test.ISI_KL_divergence(param)
        auc_isikl = test.AUC(final_matches, -isikl, session_id)
        print(f"AUC (ISI KL divergence):           {auc_isikl:.3f}")
        functional_scores["ISI_KL_divergence"] = isikl

        isiwass = test.ISI_wasserstein_distance(param)
        auc_isiwass = test.AUC(final_matches, -isiwass, session_id)
        print(f"AUC (ISI Wasserstein distance):    {auc_isiwass:.3f}")
        functional_scores["ISI_wasserstein_distance"] = isiwass

        refpopcorr = test.refpop_correlations(param, matches=final_matches)
        auc_refpop = test.AUC(final_matches, refpopcorr, session_id)
        print(f"AUC (ref. pop. correlation):       {auc_refpop:.3f}")
        functional_scores["refpop_correlations"] = refpopcorr

        frdiff = test.FR_diff(param)
        auc_fr = test.AUC(final_matches, -frdiff, session_id)
        print(f"AUC (firing rate difference):      {auc_fr:.3f}")
        functional_scores["FR_diff"] = frdiff

        cvdiff = test.ISI_CV_diff(param)
        auc_cv = test.AUC(final_matches, -cvdiff, session_id)
        print(f"AUC (ISI CV difference):           {auc_cv:.3f}")
        functional_scores["ISI_CV_diff"] = cvdiff

        try:
            natimcorr = test.natim_correlations(param, merged_architecture=True)
            auc_natim = test.AUC(final_matches, natimcorr, session_id)
            print(f"AUC (nat. image correlations):     {auc_natim:.3f}")
            functional_scores["natim_correlations"] = natimcorr
        except Exception:
            pass  # natim data may not be available for every session
    except Exception as e:
        print(f"  WARNING: functional score computation failed: {e}")
        functional_scores = {}

    # ── save ─────────────────────────────────────────────────────────────────
    su.save_to_output(
        save_dir,
        {"distance": distance_matrix, "DNNSim": sim_matrix},
        np.argwhere(final_matches),
        probs,
        extracted_wave_properties["avg_centroid"],
        extracted_wave_properties["avg_waveform"],
        extracted_wave_properties["avg_waveform_per_tp"],
        extracted_wave_properties["max_site"],
        distance_matrix,
        final_matches,
        clus_info,
        param,
        UIDs=UIDs,
        matches_curated=None,
        save_match_table=True,
        functional_scores=functional_scores if functional_scores else None,
    )
    ensure_matlab_compatible_output(save_dir)
    su.save_auc_summary(
        save_dir, test.auc_summary_from_functional_scores(functional_scores, final_matches, session_id)
    )
    # before MatchingOverview.png (the completion sentinel), so a crash here re-runs the group
    save_uid_match_summaries(save_dir, label, UIDs, session_id, functional_scores)

    # ── save diagnostic figures ───────────────────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    if spatial_only:
        panel0_title = "Similarity matrix (constant, spatial-only)"
    elif use_umpy_totalscore:
        panel0_title = "Similarity matrix (UMPy TotalScore)"
    else:
        panel0_title = "Similarity matrix"
    im = axes[0].imshow(sim_matrix, cmap="viridis", aspect="auto")
    axes[0].set_title(panel0_title)
    axes[0].set_xlabel("Unit")
    axes[0].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[0])

    im = axes[1].imshow(probs, cmap="viridis", aspect="auto")
    axes[1].set_title("Match probability")
    axes[1].set_xlabel("Unit")
    axes[1].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[1])

    im = axes[2].imshow(final_matches, cmap="viridis", aspect="auto")
    axes[2].set_title(f"Final matches (n={n_matches})")
    axes[2].set_xlabel("Unit")
    axes[2].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[2])

    fig.tight_layout()
    fig.savefig(os.path.join(save_dir, "MatchingOverview.png"), dpi=150)
    plt.close(fig)

    if functional_scores:
        score_meta = {
            "ISI_correlations": ("ISI correlations", "viridis", None),
            "ISI_KL_divergence": ("ISI KL divergence", "magma", None),
            "ISI_wasserstein_distance": ("ISI Wasserstein distance", "magma", None),
            "refpop_correlations": ("Ref. pop. correlations", "viridis", None),
            "FR_diff": ("Firing rate difference", "magma", None),
            "ISI_CV_diff": ("ISI CV difference", "magma", None),
            "natim_correlations": ("Nat. image correlations", "viridis", None),
        }
        keys = [k for k in score_meta if k in functional_scores]
        fig, axes = plt.subplots(1, len(keys), figsize=(5 * len(keys), 5))
        if len(keys) == 1:
            axes = [axes]
        for ax, key in zip(axes, keys):
            title, cmap, _ = score_meta[key]
            im = ax.imshow(functional_scores[key], cmap=cmap, aspect="auto")
            ax.set_title(title)
            ax.set_xlabel("Unit")
            ax.set_ylabel("Unit")
            fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(os.path.join(save_dir, "FunctionalScores.png"), dpi=150)
        plt.close(fig)

    print(f"  Results saved to: {save_dir}")


# ── UMPy pipeline ─────────────────────────────────────────────────────────────


def run_umpy(sess):
    """Run the full UMPy pipeline for one pre-loaded session.

    Unlike DeepUnitMatch, the Naive Bayes here uses the extracted waveform
    metric scores (amplitude, spatial decay, waveform similarity, etc.) rather
    than a neural-net similarity score.
    """
    merged_dir = sess["merged_dir"]
    save_dir = get_umpy_save_dir(merged_dir)
    run_umpy_core(sess, save_dir, label="UMPy")


def pair_candidate_pairs(similarity, session_id, param, data_dir):
    """
    Candidate pairs selected per pair of sessions, as in the DUM_legacy
    pipeline (run_deep_unit_match_core's pre-pass), as a boolean
    (n_units, n_units) matrix: per session pair, pairs whose similarity
    score exceeds that pair's same/different-unit crossing (test.get_threshold) in both
    directions, within max_dist after a per-pair drift estimate, and mutual
    best (test.get_matches); plus every unit with itself. Used for the
    pipeline-variant conditions (run_deepunitmatch_batch_onMerged_pipelines.py).
    """
    n_total = len(session_id)
    labels = np.eye(n_total, dtype=bool)
    sessions = np.unique(session_id)
    for r1 in sessions:
        for r2 in sessions:
            if r1 >= r2:
                continue
            mask = np.isin(session_id, [r1, r2])
            indices = np.flatnonzero(mask)
            sim = similarity[np.ix_(indices, indices)]
            df = helpers.create_dataframe(
                [param["good_units"][r1], param["good_units"][r2]], sim, session_list=[r1, r2]
            )
            matches = test.get_matches(df, sim, session_id[indices], data_dir, dist_thresh=param["max_dist"])
            sub_session = session_id[indices]
            for (s1, s2), group in matches.groupby(by=["RecSes1", "RecSes2"]):
                block = group["match"].values.reshape(
                    len(param["good_units"][s1]), len(param["good_units"][s2])
                ).astype(bool)
                rows, cols = indices[sub_session == s1], indices[sub_session == s2]
                labels[np.ix_(rows, cols)] |= block
    return labels


def legacy_pair_prior(score, within_session, avg_waveform_per_tp, param):
    """
    Prior probability of a match for one block of units (a pair of
    sessions), as the DUM_legacy pipeline computes it: the fraction of unit
    pairs within max_dist whose selection score exceeds the block's
    same/different-unit crossing (mf.get_threshold), with physical distances
    from the (drift-corrected) waveforms of this block only.
    """
    n = score.shape[0]
    flipped = mf.flip_dim(avg_waveform_per_tp, param, n)
    euclid_dist = mf.get_Euclidean_dist(flipped, param, n)
    peak_idx = int(np.flatnonzero(np.asarray(param["waveidx"]) == param["peak_loc"])[0])
    raw_dist = np.nanmin(euclid_dist[:, peak_idx, :, :], axis=1)  # um, min over flips
    include = raw_dist < param["max_dist"]
    param_block = dict(param, n_units=n)
    thrs = mf.get_threshold(score, within_session, raw_dist, param_block, is_first_pass=False)
    n_expected = int(np.sum((score > thrs) & include))
    return 1 - n_expected / max(int(np.sum(include)), 1)


def naive_bayes_per_session_pair(scores_to_include, predictors, candidate_pairs, session_id, param,
                                 legacy_prior=None):
    """
    Match probabilities with a Naive Bayes (kernels and prior) fitted
    separately for every pair of sessions, as in the DUM_legacy pipeline,
    instead of once for the whole location. The prior of a session pair is
    the fraction of its unit pairs that are candidate pairs (as run_umpy_core
    computes it for the whole location), or, with legacy_prior = {"score",
    "within_session", "avg_waveform_per_tp"} (location-wide arrays), the
    DUM_legacy pipeline's prior (legacy_pair_prior).
    """
    n_units = param["n_units"]
    probability = np.zeros((n_units, n_units))
    sessions = np.unique(session_id)
    for r1 in sessions:
        for r2 in sessions:
            if r1 > r2:
                continue
            idx = np.flatnonzero(np.isin(session_id, [r1, r2]))
            block = np.ix_(idx, idx)
            labels = candidate_pairs[block].astype(int)
            cond = np.unique(labels)
            if len(cond) < 2:  # no candidate (or only candidates): nothing to learn from
                probability[block] = labels
                continue
            if legacy_prior is None:
                prior_match = 1 - labels.sum() / labels.size
            else:
                prior_match = legacy_pair_prior(
                    legacy_prior["score"][block], legacy_prior["within_session"][block],
                    legacy_prior["avg_waveform_per_tp"][:, idx, :, :], param,
                )
            kernels = bf.get_parameter_kernels(
                {k: v[block] for k, v in scores_to_include.items()}, labels, cond, param, add_one=1
            )
            p = bf.apply_naive_bayes(kernels, np.array([prior_match, 1 - prior_match]), predictors[block], param, cond)
            probability[block] = p[:, 1].reshape(len(idx), len(idx))
    return probability


@_logged_matching_run(default_label="UMPy", label_index=0)
def run_umpy_core(sess, save_dir, label="UMPy", to_use=None, model=None, niter=2, score_weights=None,
                  candidates="location", bayes="location", prior="candidates", final_rule="oneDirection",
                  drift_to_use=None, drift_within_max_dist=False):
    """
    Run the full UMPy pipeline for one pre-loaded session, given an explicit
    output directory.

    Factored out of run_umpy() so alternative parameter sweeps (see
    run_deepunitmatch_batch_onMerged_maxdist_sweep.py) can reuse the exact same
    extraction/matching/saving logic against a modified param dict (e.g. a
    different max_dist) and a different save_dir -- mirrors how
    run_deep_unit_match_core was factored out of run_deep_unit_match() for the
    extramodels script.

    to_use : list, optional
        Passed straight through to ov.extract_metric_scores -- restricts which
        metric scores feed total_score/candidate_pairs/drift-correction/Bayes
        (default None uses every metric). See
        run_deepunitmatch_batch_onMerged_spatialonly.py, which passes
        to_use=["centroid_dist"] for a spatial-only ablation.
    model : optional
        An already-loaded DeepUnitMatch model. When given, this function first
        runs the exact same preprocessing as run_deep_unit_match_core
        (get_snippets, kept_idx re-sync, test.inference) to compute a DNN
        similarity score, which is folded into ov.extract_metric_scores as an
        extra 'similarity' entry (combine with to_use=["similarity"] to make
        it the sole driver of UMPy's own total_score/candidate_pairs/drift-
        correction/Bayes predictors, in place of UMPy's own metrics). Used by
        run_deepunitmatch_batch_onMerged_scoreswap.py to test UMPy's own
        pipeline machinery driven by the DNN's score instead of its own
        metrics.
    niter : int, optional
        Passed straight through to ov.extract_metric_scores -- niter=1 means
        no drift correction is applied at all (candidate_pairs/total_score/
        scores_to_include are computed once from the raw, uncorrected
        waveforms); niter=2 (default) does one pass of drift correction,
        matching the non-ablated pipeline's original behaviour exactly. See
        run_deepunitmatch_batch_onMerged_nodrift.py.
    score_weights : dict, optional
        {score name: weight} for the total score (thresholds, candidate pairs,
        drift correction); default None = every score weighted 1, as in UMPy.
        The Naive Bayes predictors are not weighted. See run_dum_core.
    candidates : "location" (default) or "pair"
        How candidate pairs (drift correction, Naive Bayes labels and prior)
        are chosen: "location" = one total-score crossing for the location,
        after per-session-pair alignment (ov.extract_metric_scores); "pair" =
        a threshold per pair of sessions, as in the DUM_legacy pipeline
        (pair_candidate_pairs), on the DNN similarity for DeepUnitMatch and on
        UMPy's waveform-metric total score (without the centroid distance)
        for UMPy.
    bayes : "location" (default) or "pair"
        One Naive Bayes + prior for the whole location, or one per pair of
        sessions (naive_bayes_per_session_pair), as in the DUM_legacy pipeline.
    prior : "candidates" (default) or "pairThreshold"
        Prior of the per-pair Naive Bayes (bayes="pair"): the fraction of
        candidate pairs, or, as in the DUM_legacy pipeline, the fraction of
        pairs within max_dist whose selection score exceeds the pair's
        same/different-unit crossing (legacy_pair_prior; needs
        candidates="pair").
    final_rule : "oneDirection" (default) or "bothDirections"
        A pair is a match if its probability > match_threshold, or, as in the
        DUM_legacy pipeline, only across sessions and if both directions are
        (test.directional_filter_matrix).
    drift_to_use : list, optional
        Scores that select the drift-correction candidates in the first pass
        (ov.extract_metric_scores), e.g. ["similarity"]: the drift is then
        estimated from the DNN similarity alone, without the centroid
        distance; the final pass still uses to_use. Default None = to_use.
        Only with candidates="location".
    drift_within_max_dist : bool, optional
        Drift-correction candidates must also lie within max_dist of each
        other before correction (ov.extract_metric_scores). Default False.
    (candidates/bayes/prior/final_rule/drift_to_use are for the pipeline-variant conditions,
    run_deepunitmatch_batch_onMerged_pipelines.py; the defaults are the
    unified pipeline of DeepUnitMatch/ and UMPy/.)

    Also used for the non-merged data (run_deepunitmatch_batch.py): such
    sessions carry "mat_path" instead of "merged_dir" and
    merged_architecture=False (where the natural-image trial files are).
    """
    merged_dir = sess.get("merged_dir") or sess.get("mat_path")
    print(f"\n--- {label}: {merged_dir}")

    print(f"Save dir : {save_dir}")
    os.makedirs(save_dir, exist_ok=True)

    # work on independent copies so param mutations don't bleed between pipelines
    param = copy.deepcopy(sess["param"])
    waveform = sess["waveform"]
    session_id = sess["session_id"]
    session_switch = sess["session_switch"]
    within_session = sess["within_session"]
    channel_pos = sess["channel_pos"]
    good_units = sess["good_units"]

    extra_scores = None
    if model is not None:
        tmp_path = os.path.join(save_dir, "tmp_waveforms")
        os.makedirs(tmp_path, exist_ok=True)
        print("Preprocessing waveforms (get_snippets) …")
        unit_ids = np.concatenate(param["good_units"]).squeeze()
        try:
            _, _, kept_idx = param_fun.get_snippets(
                waveform,
                channel_pos,
                session_id,
                save_path=tmp_path,
                unit_ids=unit_ids,
                param=param,
            )
        except Exception as e:
            print(f"  ERROR in get_snippets: {e}")
            traceback.print_exc()
            return

        # re-sync arrays if any units were rejected by get_snippets
        if len(kept_idx) < len(waveform):
            waveform, session_id, session_switch, within_session, good_units, param = (
                util.filter_units_by_index(
                    waveform, session_id, session_switch, good_units, kept_idx, param
                )
            )

        print("Running DeepUnitMatch inference …")
        data_dir = os.path.join(tmp_path, "processed_waveforms")
        try:
            sim_matrix = test.inference(model, data_dir)
        except Exception as e:
            print(f"  ERROR in inference: {e}")
            traceback.print_exc()
            return
        extra_scores = {"similarity": dnn_similarity_score(sim_matrix)}

    if candidates not in ("location", "pair") or bayes not in ("location", "pair"):
        raise ValueError(f"unknown candidates={candidates!r} / bayes={bayes!r}")
    if prior not in ("candidates", "pairThreshold") or final_rule not in ("oneDirection", "bothDirections"):
        raise ValueError(f"unknown prior={prior!r} / final_rule={final_rule!r}")
    if prior == "pairThreshold" and (candidates != "pair" or bayes != "pair"):
        raise ValueError('prior="pairThreshold" needs candidates="pair" and bayes="pair"')
    if (drift_to_use is not None or drift_within_max_dist) and candidates != "location":
        raise ValueError('drift_to_use / drift_within_max_dist need candidates="location"')
    if candidates == "pair" and model is None:
        # UMPy with the per-pair selection: its spatial filter reads the unit
        # positions from the DNN snippets, as for DeepUnitMatch (same positions)
        tmp_path = os.path.join(save_dir, "tmp_waveforms")
        os.makedirs(tmp_path, exist_ok=True)
        param_fun.get_snippets(waveform, channel_pos, session_id, save_path=tmp_path,
                               unit_ids=np.concatenate(param["good_units"]).squeeze(), param=param)
        data_dir = os.path.join(tmp_path, "processed_waveforms")

    if score_weights is not None:
        param["score_weights"] = dict(score_weights)

    clus_info = {
        "good_units": param["good_units"],
        "session_switch": session_switch,
        "session_id": session_id,
        "original_ids": np.concatenate(param["good_units"]),
    }

    # ── extract waveform properties ──────────────────────────────────────────
    print("Extracting waveform properties …")
    extracted_wave_properties = ov.extract_parameters(
        waveform, channel_pos, clus_info, param
    )

    if candidates == "pair":
        # per-pair selection (DUM_legacy pipeline): candidate pairs from the method's similarity
        # score per session pair; they drive the drift correction (if any) and,
        # below, the Naive Bayes labels and prior. The scores are then computed
        # once from the drift-corrected waveforms (niter=1: no further correction).
        if model is not None:
            pair_score = sim_matrix  # raw DNN similarity, as in the DUM_legacy pipeline
        else:
            # UMPy's counterpart of the DNN similarity: its total score over its
            # waveform metrics, i.e. without the centroid distance (as the DNN
            # similarity), before drift correction
            umpy_scores = [s for s in (to_use or UMPY_SCORES) if s != "centroid_dist"]
            pair_score, _, _, _ = ov.extract_metric_scores(
                copy.deepcopy(extracted_wave_properties), session_switch, within_session,
                copy.deepcopy(param), niter=1, to_use=umpy_scores,
            )
        pair_candidates = pair_candidate_pairs(pair_score, session_id, param, data_dir)
        if niter > 1:
            _, extracted_wave_properties["avg_centroid"], extracted_wave_properties["avg_waveform_per_tp"] = (
                mf.drift_n_sessions(
                    pair_candidates, session_switch,
                    extracted_wave_properties["avg_centroid"].copy(),
                    extracted_wave_properties["avg_waveform_per_tp"].copy(),
                    pair_score, param,
                )
            )
        score_niter = 1
    else:
        score_niter = niter

    # ── extract metric scores (these go directly into Naive Bayes) ───────────
    print("Extracting metric scores …")
    try:
        total_score, candidate_pairs, scores_to_include, predictors = (
            ov.extract_metric_scores(
                extracted_wave_properties,
                session_switch,
                within_session,
                param,
                niter=score_niter,
                to_use=to_use,
                extra_scores=extra_scores,
                drift_to_use=drift_to_use,
                drift_within_max_dist=drift_within_max_dist,
            )
        )
    except Exception as e:
        print(f"  ERROR in extract_metric_scores: {e}")
        traceback.print_exc()
        return
    if candidates == "pair":
        candidate_pairs = pair_candidates
        param["n_expected_matches"] = int(candidate_pairs.sum())
    # how many candidate pairs the selection gives (compare stringency between
    # pipeline variants); own file, as every number in AUC_summary.json is
    # read as a score
    across = session_id[:, None] != session_id[None, :]
    n_candidates = int(np.sum(np.triu(candidate_pairs.astype(bool) & across, 1)))
    with open(os.path.join(save_dir, "candidate_pairs.json"), "w") as f:
        json.dump({"candidates": candidates, "bayes": bayes, "prior": prior, "final_rule": final_rule,
                   "drift_to_use": drift_to_use,
                   "drift_within_max_dist": drift_within_max_dist,
                   "n_candidate_pairs_across_sessions": n_candidates,
                   "n_expected_matches": int(param["n_expected_matches"])}, f, indent=1)
    print(f"  {n_candidates} across-session candidate pairs ({candidates} selection)")

    # ── Naive Bayes matching ─────────────────────────────────────────────────
    print(f"Running Naive Bayes matching ({bayes}) …")
    if bayes == "pair":
        legacy_prior = None
        if prior == "pairThreshold":
            legacy_prior = {"score": pair_score, "within_session": within_session,
                            "avg_waveform_per_tp": extracted_wave_properties["avg_waveform_per_tp"]}
        output_prob_matrix = naive_bayes_per_session_pair(
            scores_to_include, predictors, candidate_pairs, session_id, param, legacy_prior=legacy_prior
        )
    else:
        prior_match = 1 - (param["n_expected_matches"] / param["n_units"] ** 2)
        priors = np.array([prior_match, 1 - prior_match])
        labels = candidate_pairs.astype(int)
        cond = np.unique(labels)
        parameter_kernels = bf.get_parameter_kernels(
            scores_to_include, labels, cond, param, add_one=1
        )
        probability = bf.apply_naive_bayes(
            parameter_kernels, priors, predictors, param, cond
        )
        output_prob_matrix = probability[:, 1].reshape(param["n_units"], param["n_units"])

    match_threshold = param.get("match_threshold", THRESH)
    output_threshold = np.zeros_like(output_prob_matrix)
    if final_rule == "bothDirections":  # across sessions, both directions above threshold
        output_threshold[test.directional_filter_matrix(output_prob_matrix, session_id, match_threshold)] = 1
    else:
        output_threshold[output_prob_matrix > match_threshold] = 1
    matches = np.argwhere(output_threshold == 1)
    n_matches = len(matches) // 2
    print(f"  {n_matches} matches found (threshold={match_threshold})")

    # ── assign unique IDs ────────────────────────────────────────────────────
    UIDs = aid.assign_unique_id(output_prob_matrix, param, clus_info)

    # ── performance metrics (AUC against functional scores) ──────────────────
    functional_scores = {}
    final_matches_bool = output_threshold.astype(bool)
    try:
        isicorr = test.ISI_correlations(param)
        auc_isi = test.AUC(final_matches_bool, isicorr, session_id)
        print(f"AUC (ISI correlations):            {auc_isi:.3f}")
        functional_scores["ISI_correlations"] = isicorr

        isikl = test.ISI_KL_divergence(param)
        auc_isikl = test.AUC(final_matches_bool, -isikl, session_id)
        print(f"AUC (ISI KL divergence):           {auc_isikl:.3f}")
        functional_scores["ISI_KL_divergence"] = isikl

        isiwass = test.ISI_wasserstein_distance(param)
        auc_isiwass = test.AUC(final_matches_bool, -isiwass, session_id)
        print(f"AUC (ISI Wasserstein distance):    {auc_isiwass:.3f}")
        functional_scores["ISI_wasserstein_distance"] = isiwass

        refpopcorr = test.refpop_correlations(param, matches=final_matches_bool)
        auc_refpop = test.AUC(final_matches_bool, refpopcorr, session_id)
        print(f"AUC (ref. pop. correlation):       {auc_refpop:.3f}")
        functional_scores["refpop_correlations"] = refpopcorr

        frdiff = test.FR_diff(param)
        auc_fr = test.AUC(final_matches_bool, -frdiff, session_id)
        print(f"AUC (firing rate difference):      {auc_fr:.3f}")
        functional_scores["FR_diff"] = frdiff

        cvdiff = test.ISI_CV_diff(param)
        auc_cv = test.AUC(final_matches_bool, -cvdiff, session_id)
        print(f"AUC (ISI CV difference):           {auc_cv:.3f}")
        functional_scores["ISI_CV_diff"] = cvdiff

        try:
            natimcorr = test.natim_correlations(
                param, merged_architecture=sess.get("merged_architecture", True)
            )
            auc_natim = test.AUC(final_matches_bool, natimcorr, session_id)
            print(f"AUC (nat. image correlations):     {auc_natim:.3f}")
            functional_scores["natim_correlations"] = natimcorr
        except Exception:
            pass
    except Exception as e:
        print(f"  WARNING: functional score computation failed: {e}")
        functional_scores = {}

    # ── save ─────────────────────────────────────────────────────────────────
    avg_centroid = extracted_wave_properties["avg_centroid"]
    avg_waveform = extracted_wave_properties["avg_waveform"]
    avg_waveform_per_tp = extracted_wave_properties["avg_waveform_per_tp"]
    max_site = extracted_wave_properties["max_site"]

    su.save_to_output(
        save_dir,
        scores_to_include,
        matches,
        output_prob_matrix,
        avg_centroid,
        avg_waveform,
        avg_waveform_per_tp,
        max_site,
        total_score,
        output_threshold,
        clus_info,
        param,
        UIDs=UIDs,
        matches_curated=None,
        save_match_table=True,
        functional_scores=functional_scores if functional_scores else None,
    )
    ensure_matlab_compatible_output(save_dir)
    su.save_auc_summary(
        save_dir,
        test.auc_summary_from_functional_scores(functional_scores, final_matches_bool, session_id),
    )
    # before MatchingOverview.png (the completion sentinel), so a crash here re-runs the group
    save_uid_match_summaries(save_dir, label, UIDs, session_id, functional_scores)

    # ── save diagnostic figures ───────────────────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    im = axes[0].imshow(total_score, cmap="viridis", aspect="auto")
    axes[0].set_title("Total score")
    axes[0].set_xlabel("Unit")
    axes[0].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[0])

    im = axes[1].imshow(output_prob_matrix, cmap="viridis", aspect="auto")
    axes[1].set_title("Match probability")
    axes[1].set_xlabel("Unit")
    axes[1].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[1])

    im = axes[2].imshow(output_threshold, cmap="viridis", aspect="auto")
    axes[2].set_title(f"Final matches (n={n_matches})")
    axes[2].set_xlabel("Unit")
    axes[2].set_ylabel("Unit")
    fig.colorbar(im, ax=axes[2])

    fig.tight_layout()
    fig.savefig(os.path.join(save_dir, "MatchingOverview.png"), dpi=150)
    plt.close(fig)

    if functional_scores:
        score_meta = {
            "ISI_correlations": ("ISI correlations", "viridis", None),
            "ISI_KL_divergence": ("ISI KL divergence", "magma", None),
            "ISI_wasserstein_distance": ("ISI Wasserstein distance", "magma", None),
            "refpop_correlations": ("Ref. pop. correlations", "viridis", None),
            "FR_diff": ("Firing rate difference", "magma", None),
            "ISI_CV_diff": ("ISI CV difference", "magma", None),
            "natim_correlations": ("Nat. image correlations", "viridis", None),
        }
        keys = [k for k in score_meta if k in functional_scores]
        fig, axes = plt.subplots(1, len(keys), figsize=(5 * len(keys), 5))
        if len(keys) == 1:
            axes = [axes]
        for ax, key in zip(axes, keys):
            title, cmap, _ = score_meta[key]
            im = ax.imshow(functional_scores[key], cmap=cmap, aspect="auto")
            ax.set_title(title)
            ax.set_xlabel("Unit")
            ax.set_ylabel("Unit")
            fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(os.path.join(save_dir, "FunctionalScores.png"), dpi=150)
        plt.close(fig)

    print(f"  Results saved to: {save_dir}")


# ── entry point ───────────────────────────────────────────────────────────────


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run DeepUnitMatch and UMPy on the merged dataset."
    )
    parser.add_argument(
        "--write-matlab-compat",
        action="store_true",
        help="Also write a MATLAB-compatible UnitMatch.mat from the Python outputs.",
    )
    parser.add_argument(
        "--with-legacy",
        action="store_true",
        help=f"Also run the previous DeepUnitMatch-specific pipeline into {LEGACY_SUBFOLDER}/.",
    )
    parser.add_argument(
        "--model",
        default=None,
        help="DeepUnitMatch checkpoint (default: the paper model, pipeline_config.PAPER_MODEL_PATH).",
    )
    parser.add_argument(
        "--umpy-only",
        action="store_true",
        help="Only run UMPy (needs no DeepUnitMatch model, e.g. before the paper model is trained).",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    global WRITE_MATLAB_COMPAT
    WRITE_MATLAB_COMPAT = args.write_matlab_compat

    print(f"Scanning for merged-data groups under:\n  {BASE_INPUT}\n")

    groups = find_merged_groups()

    if not groups:
        print("No merged-data groups found.")
        return

    print(f"Found {len(groups)} group(s).\n")

    model = None if args.umpy_only else load_dum_model(args.model)

    for i, merged_dir in enumerate(groups):
        print(f"\n[{i + 1}/{len(groups)}] {merged_dir}")

        def todo():
            run_deep = not args.umpy_only and not results_exist(merged_dir)
            run_ump = not umpy_results_exist(merged_dir)
            run_legacy = args.with_legacy and not args.umpy_only and not legacy_results_exist(merged_dir)
            return run_deep, run_ump, run_legacy

        if not any(todo()):
            print("  Skipping (all requested results exist and are fresh).")
            continue

        lock_path = get_group_lock_path(merged_dir)
        with batch_lock.try_lock(lock_path) as acquired:
            if not acquired:
                print(f"  Skipping (already being processed by another run): {lock_path}")
                continue

            # re-check now that we hold the lock: another machine may have
            # finished this group while we were scanning/waiting for the lock
            run_deep, run_ump, run_legacy = todo()
            if not (run_deep or run_ump or run_legacy):
                print("  Skipping (completed by another run).")
                continue

            sess = _prepare_session(merged_dir)
            if sess is None:
                continue

            if run_deep:
                try:
                    run_deep_unit_match(sess, model=model)
                except Exception as e:
                    print(f"  DeepUnitMatch FAILED: {e}")
                    traceback.print_exc()
            elif not args.umpy_only:
                print(
                    f"  Skipping DeepUnitMatch (results exist and are fresh): {get_save_dir(merged_dir)}"
                )

            if run_legacy:
                try:
                    run_deep_unit_match_legacy(sess, model=model)
                except Exception as e:
                    print(f"  {LEGACY_SUBFOLDER} FAILED: {e}")
                    traceback.print_exc()

            if run_ump:
                try:
                    run_umpy(sess)
                except Exception as e:
                    print(f"  UMPy FAILED: {e}")
                    traceback.print_exc()
            else:
                print(
                    f"  Skipping UMPy (results exist and are fresh): {get_umpy_save_dir(merged_dir)}"
                )

    print("\nAll done.")


if __name__ == "__main__":
    main()
