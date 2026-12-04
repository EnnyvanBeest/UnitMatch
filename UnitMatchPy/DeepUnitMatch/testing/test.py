import os
import sys
from pathlib import Path

# Paper scripts also import this module as `testing.test` with only DeepUnitMatch/ on
# the path; make the DeepUnitMatch package itself importable in that case.
if not (__package__ or "").startswith("DeepUnitMatch"):
    sys.path.append(str(Path(__file__).resolve().parents[2]))

from DeepUnitMatch.utils.losses import clip_sim
from DeepUnitMatch.utils.npdataset import (
    NeuropixelsDataset_cortexlab,
    ValidationExperimentBatchSampler,
)
from DeepUnitMatch.utils.mymodel import SpatioTemporalCNN_V2
import numpy as np
import torch
from torch.utils.data import DataLoader
from tqdm import tqdm
import pandas as pd
from sklearn.neighbors import KernelDensity
from DeepUnitMatch.utils import helpers
from DeepUnitMatch.utils.helpers import *
from DeepUnitMatch.utils.helpers import read_pos

# DeepUnitMatch's matching settings. Matching runs through the UnitMatch
# pipeline (UnitMatchPy.overlord.extract_metric_scores + Naive Bayes) with two
# scores: the DNN similarity (dnn_similarity_score) and UnitMatch's centroid
# distance. In the total score (thresholds, candidate pairs, drift correction)
# the similarity is weighted 5:1 against the distance, the same ratio as
# UnitMatch's five waveform metrics to its one centroid distance. The Naive
# Bayes uses the two scores as its predictors, unweighted.
DUM_SCORES = ["similarity", "centroid_dist"]
DUM_SCORE_WEIGHTS = {"similarity": 5, "centroid_dist": 1}


def dnn_similarity_score(sim_matrix):
    """
    DNN cosine similarity [-1, 1] -> [0, 1] score, (sim + 1) / 2.

    Every UnitMatch score lives in [0, 1]: the Naive Bayes kernels are
    histograms over [0, 1] (bayes_functions.get_parameter_kernels) and
    predictions snap each value to the nearest bin. Raw negative similarities
    would be left out of the kernels but scored as 0. The mapping is monotonic,
    so no information is lost.
    """
    return (np.asarray(sim_matrix, dtype=float) + 1) / 2


def _parse_unitmatch_good_units(unit_label_paths):
    """
    Mirror UnitMatchPy.utils.load_good_waveforms() selection and ordering from TSVs.
    Returns list[list[int]] good unit IDs per session, preserving TSV row order.
    """
    if unit_label_paths is None:
        return None

    good_units = []
    is_bombcell = os.path.basename(unit_label_paths[0]) == "cluster_bc_unitType.tsv"

    for path in unit_label_paths:
        session_good = []
        with open(path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                try:
                    unit_id = int(parts[0])
                except ValueError:
                    # header row
                    continue
                label = str(parts[1]).strip().lower()
                if is_bombcell:
                    if label in {"good", "non-soma good"}:
                        session_good.append(unit_id)
                else:
                    if label == "good":
                        session_good.append(unit_id)
        good_units.append(session_good)

    return good_units


def load_trained_model(device="cpu", read_path=None, n_output=256):
    """
    Load an encoder checkpoint (fine-tuned or AE-only) for inference.

    Checkpoints from train_finetune.run_finetune carry a "config"; its
    n_output is used (overriding the argument), and models trained with
    channel geometry get model.uses_channel_pos = True so inference() feeds
    them each channel's position. Older checkpoints have no config: n_output
    as given, no geometry.
    """
    if read_path is None:
        current_dir = Path(__file__).parent.parent
        read_path = current_dir / "utils" / "model"

    print(f"Loading model from {read_path}...")

    checkpoint = torch.load(read_path, map_location=device, weights_only=False)
    config = checkpoint.get("config") or {}
    n_output = config.get("n_output", n_output)

    if "n_output" in checkpoint and checkpoint["n_output"] != n_output:
        raise ValueError(
            f"Checkpoint {read_path} was trained with n_output={checkpoint['n_output']}, "
            f"but n_output={n_output} was requested."
        )

    model = SpatioTemporalCNN_V2(n_channel=30, n_time=60, n_output=n_output).to(device)
    model = model.double()
    model.uses_channel_pos = bool(config.get("with_geometry", False))

    if "clip_loss" in checkpoint:
        # Fine-tuned (clip-loss) checkpoint: checkpoint["model"] is the encoder alone.
        state = checkpoint["model"]
    else:
        # Autoencoder-only checkpoint: checkpoint["model"] holds encoder.*/decoder.*
        # keys for the full SpatioTemporalAutoEncoder_V2; checkpoint["encoder"] is
        # the encoder-only state dict we actually need here.
        state = checkpoint["encoder"]
    load_encoder_state(model, state, source=read_path)
    model.eval()
    # (Only the encoder is used for inference: similarity = cosine of its
    # outputs. The projection head and the loss' temperature are training-only.)
    return model


def load_encoder_state(model, state, source=""):
    """
    Load an encoder state dict, failing loudly on any mismatch -- except the
    ChannelPositionalBias ("pos_bias.*") parameters, which checkpoints saved
    before that submodule existed don't have. They stay at their initial
    values and are never used unless channel positions are passed to the
    model (inference doesn't). Previously strict=False was used for this,
    which would also have silently left *any* mis-named layer at random init.
    """
    missing, unexpected = model.load_state_dict(state, strict=False)
    missing = [k for k in missing if not k.startswith("pos_bias.")]
    if missing or unexpected:
        raise RuntimeError(
            f"Checkpoint {source} does not match the encoder: "
            f"missing {missing}, unexpected {unexpected}"
        )


def latest_checkpoint(ckpt_dir):
    """Path of the highest-epoch ckpt_epoch_<N> file in ckpt_dir (by epoch number, not name)."""
    ckpts = [f for f in os.listdir(ckpt_dir) if f.startswith("ckpt_epoch_")]
    if not ckpts:
        raise FileNotFoundError(f"No ckpt_epoch_* files found in {ckpt_dir}")
    ckpts.sort(key=lambda x: int(x.split("_")[-1]))
    return os.path.join(ckpt_dir, ckpts[-1])


def reorder_by_depth(matrix: np.ndarray, pos1: np.ndarray, pos2) -> np.ndarray:
    """
    Matrix should compare just one recording session against another.
    """

    depths1 = pos1[:, 1]
    depths2 = pos2[:, 1]

    if matrix.shape[0] == depths1.shape[0]:
        sort_indices = np.argsort(depths1)
        sorted_matrix = matrix[sort_indices]
    else:
        sort_indices = np.argsort(depths2)
        sorted_matrix = matrix[sort_indices]
    if matrix.shape[1] == depths1.shape[0]:
        sort_indices = np.argsort(depths1)
        sorted_matrix = sorted_matrix[:, sort_indices]
    else:
        sort_indices = np.argsort(depths2)
        sorted_matrix = sorted_matrix[:, sort_indices]

    return sorted_matrix


def inference(model, data_dir, unit_label_paths=None):

    # If you pass `unit_label_paths` (the same TSV paths used by UnitMatchPy.utils.load_good_waveforms),
    # this will build the dataset in the exact same per-session unit order.
    good_units = _parse_unitmatch_good_units(unit_label_paths)
    unit_order = good_units if good_units is not None else "unitmatch"
    test_dataset = NeuropixelsDataset_cortexlab(data_dir, unit_order=unit_order)
    # models trained with channel geometry get each channel's position too
    use_geometry = getattr(model, "uses_channel_pos", False)
    test_dataset.with_geometry = use_geometry
    test_sampler = ValidationExperimentBatchSampler(test_dataset, shuffle=False)
    test_loader = DataLoader(test_dataset, batch_sampler=test_sampler)

    device = next(model.parameters()).device

    # Encode each session once: first halves as rows, second halves as columns
    # (one batch = one session). Previously every session's second halves were
    # re-encoded for every session's first halves (n_sessions^2 passes).
    enc_first, enc_second = [], []
    with torch.no_grad():
        for batch in tqdm(test_loader):
            if use_geometry:
                first, second, _, pos_1, valid_1, pos_2, valid_2, _, _ = batch
                enc_first.append(model(first.to(device), pos_1.to(device), valid_1.to(device)))
                enc_second.append(model(second.to(device), pos_2.to(device), valid_2.to(device)))
            else:
                first, second = batch[0], batch[1]
                enc_first.append(model(first.to(device)))
                enc_second.append(model(second.to(device)))

    result = clip_sim(torch.cat(enc_first), torch.cat(enc_second))
    return result.detach().cpu().numpy()


def get_threshold(prob_matrix: np.ndarray, session_id, MAP=False):

    if np.all(prob_matrix == prob_matrix.flat[0]):
        # All similarity values are identical (e.g. a spatial-only ablation,
        # where prob_matrix is a constant placeholder with no DNN behind it).
        # The on/off-diagonal KDE intersection below is undefined here and
        # would otherwise land at the constant value itself, so every pair
        # fails the caller's Prob > threshold check. Return 0 instead so every
        # pair passes it, leaving get_matches' spatial filter as the only
        # thing deciding candidate pairs -- this keeps drift correction working
        # off spatial proximity alone rather than becoming a no-op.
        return 0.0

    n = len(session_id)
    within_session = (session_id[:, None] == session_id).astype(int)
    pmat = prob_matrix[within_session == True].reshape(-1, 1)
    labels = np.eye(n)[within_session == True].reshape(-1, 1)

    # On-diagonal means same neuron. Off-diagonal means different neurons.
    on_diag = pmat[labels == 1]
    off_diag = pmat[labels == 0]

    # Kernel density estimation (distributions are more useful than histograms)
    kde_on = KernelDensity(kernel="gaussian", bandwidth=0.01).fit(
        on_diag.reshape(-1, 1)
    )
    kde_off = KernelDensity(kernel="gaussian", bandwidth=0.01).fit(
        off_diag.reshape(-1, 1)
    )
    x = np.linspace(min(off_diag), max(on_diag), 1000).reshape(-1, 1)
    y_on = np.exp(kde_on.score_samples(x))
    y_off = np.exp(kde_off.score_samples(x))

    # Find the threshold where the distributions intersect
    if MAP:
        thresh = np.argwhere(np.diff(np.sign(y_off * (n - 1) - y_on)))
    else:
        thresh = np.argwhere(np.diff(np.sign(y_off - y_on)))
    if len(thresh) == 0:
        thresh = len(x) - 1
    elif len(thresh) > 1:
        thresh = thresh[-1]

    across = prob_matrix[within_session == False].reshape(-1, 1)
    diff = np.median(pmat) - np.median(across)

    return x[thresh].item() - diff


def directional_filter(matches: pd.DataFrame):
    if len(matches) == 0:
        return matches

    # Create a set of all match tuples for O(1) lookup
    keys = list(
        zip(matches["RecSes1"], matches["ID1"], matches["RecSes2"], matches["ID2"])
    )
    match_tuples = set(keys)

    # For each match, check if its reverse exists in the set
    # Keep only matches where the reverse direction also exists
    # (zip over columns rather than iterrows: ~50x faster on large tables)
    valid_mask = [(r2, i2, r1, i1) in match_tuples for r1, i1, r2, i2 in keys]

    return matches[valid_mask]


def directional_filter_matrix(sim_matrix, session_id, threshold):
    """
    Matrix version of directional_filter.
    Returns a boolean matrix where (i,j) is True only if both (i,j) and (j,i)
    exceed the threshold and belong to different sessions.
    """
    above_thresh = sim_matrix > threshold
    across_session = session_id[:, None] != session_id[None, :]
    candidates = above_thresh & across_session
    return candidates & candidates.T


def remove_conflicts(matches: pd.DataFrame, metric: str):

    # Find the best match for each neuron1 (RecSes1, ID1 combination)
    # For each group, get the index of the row with maximum metric value
    best_neuron1_indices = matches.groupby(["RecSes1", "ID1"])[metric].idxmax()

    # Find the best match for each neuron2 (RecSes2, ID2 combination)
    best_neuron2_indices = matches.groupby(["RecSes2", "ID2"])[metric].idxmax()

    # A match is valid only if it's the best match for BOTH neurons involved
    # Take intersection of the two sets of indices
    valid_indices = set(best_neuron1_indices) & set(best_neuron2_indices)

    # Count conflicts (total matches minus valid matches)
    num_conflicts = len(matches) - len(valid_indices)

    # Filter to keep only valid matches
    filtered_matches = matches.loc[list(valid_indices)]

    return filtered_matches, num_conflicts

def remove_conflicts2(matches: pd.DataFrame, metric: str):
    if matches.empty:
        return matches, 0

    matches = matches.copy()
    matches[metric] = pd.to_numeric(matches[metric], errors="coerce")

    max_for_neuron1 = matches.groupby(["RecSes1", "ID1"])[metric].transform("max")
    max_for_neuron2 = matches.groupby(["RecSes2", "ID2"])[metric].transform("max")

    valid_mask = (
        matches[metric].notna()
        & (matches[metric] == max_for_neuron1)
        & (matches[metric] == max_for_neuron2)
    )

    # Keep all rows, but zero out the ones that are not maximal for both neurons
    matches.loc[~valid_mask, metric] = 0

    num_conflicts = int((~valid_mask).sum())
    return matches, num_conflicts

def get_matches(df, sim_matrix, session_id, data_dir, dist_thresh):
    """
    Process the output probability matrix to get final set of matches across sessions.
    Output is the probability matrix of matches after thresholding and filtering and a boolean matrix indicating final matches.
    """

    sim_thresh = get_threshold(sim_matrix, session_id)

    matches = df.loc[df["Prob"] > sim_thresh].copy()

    matches = matches.loc[
        matches["RecSes1"] != matches["RecSes2"]
    ]  # only keep across-session matches
    matches = directional_filter(matches)

    # spatial filtering
    sessions = np.unique(session_id)
    positions = {}
    for session in sessions:
        session_path = os.path.join(data_dir, str(session))
        positions[session] = read_pos(session_path)
    corrections = get_corrections(matches, positions)
    matches_with_dist = vectorised_drift_corrected_dist(corrections, positions, matches)
    matches = matches_with_dist.loc[matches_with_dist["dist"] < dist_thresh]

    matches = matches[[c for c in df.columns]]
    matches, confs = remove_conflicts(matches, "Prob")

    matches.insert(len(matches.columns), "match", True)
    df.insert(len(df.columns), "match", False)
    df.loc[matches.index, "match"] = True
    df.loc[(df["RecSes1"] == df["RecSes2"]) & (df["ID1"] == df["ID2"]), "match"] = True
    return df


def vectorised_drift_corrected_dist(
    corrections, positions, matches: pd.DataFrame, nocorr=False
):
    """
    Vectorised drift-corrected distance computation.
    Returns matches dataframe with extra column for drift-corrected distance.
    """

    sessions = list(positions.keys())

    # Extract the x, y positions
    idx = matches.index
    coords1 = pd.concat(
        [
            positions[session]
            .loc[:, ["ID", "x", "y"]]
            .rename(columns={"ID": "ID1", "x": "x1", "y": "y1"})
            .assign(RecSes1=session)
            for session in [sessions[0], sessions[1]]
        ]
    )

    coords2 = pd.concat(
        [
            positions[session]
            .loc[:, ["ID", "x", "y"]]
            .rename(columns={"ID": "ID2", "x": "x2", "y": "y2"})
            .assign(RecSes2=session)
            for session in [sessions[1], sessions[0]]
        ]
    )

    # Merge with matches DataFrame
    newmatches = matches.merge(coords1, on=["RecSes1", "ID1"])
    newmatches = newmatches.merge(coords2, on=["RecSes2", "ID2"])
    newmatches = newmatches.drop_duplicates(subset=["ID1", "ID2", "RecSes1", "RecSes2"])
    newmatches.index = idx
    matches = newmatches

    # Calculate shanks (rounded x coordinates)
    matches["shank1"] = matches["x1"].round(-2).astype(int)
    matches["shank2"] = matches["x2"].round(-2).astype(int)
    # Apply corrections where necessary
    if not nocorr:
        matches["idx"] = matches.index
        matches = matches.merge(
            corrections[["rec1", "rec2", "shank", "ydiff"]],
            how="left",
            left_on=["RecSes1", "RecSes2", "shank1"],
            right_on=["rec1", "rec2", "shank"],
        )
        matches.index = matches["idx"]
        matches.drop(["rec1", "rec2", "shank", "idx"], axis=1, inplace=True)
        # Apply the drift correction conditionally
        matches["y2_corr"] = np.where(
            matches["shank1"] != matches["shank2"],
            1000,
            matches["y2"] - matches["ydiff"].fillna(0),
        )
    else:
        matches["y2_corr"] = matches["y2"]
    # Calculate the Euclidean distance
    matches["dist"] = np.sqrt(
        (matches["x1"] - matches["x2"]) ** 2 + (matches["y1"] - matches["y2_corr"]) ** 2
    )
    return matches


def get_corrections(matches, positions):

    pos1 = pd.concat(
        [positions[key].assign(RecSes1=key) for key in positions.keys()],
        ignore_index=True,
    )
    pos2 = pos1.rename(
        columns={"RecSes1": "RecSes2", "x": "x2", "y": "y2", "ID": "ID2"}
    )

    # Merge matches with positions data to get all necessary columns in one DataFrame
    matches = matches.merge(
        pos1, left_on=["RecSes1", "ID1"], right_on=["RecSes1", "ID"], how="left"
    ).merge(pos2, left_on=["RecSes2", "ID2"], right_on=["RecSes2", "ID2"], how="left")

    # Drop rows with missing positions data
    matches = matches.dropna(subset=["x", "y", "x2", "y2"])

    # Calculate shank and ydiff in a vectorized way
    matches["shank1"] = matches["x"].round(-2)
    matches["shank2"] = matches["x2"].round(-2)
    matches["ydiff"] = matches["y2"] - matches["y"]

    # Filter only rows with matching shanks
    matches = matches[matches["shank1"] == matches["shank2"]]

    # Group by session pairs and shank, then calculate median ydiff
    output = (
        matches.groupby(["RecSes1", "RecSes2", "shank1"])["ydiff"]
        .median()
        .reset_index()
        .rename(columns={"shank1": "shank", "RecSes1": "rec1", "RecSes2": "rec2"})
    )
    return output


def pairwise_histogram_correlation(A, B):
    A = A.astype(float)
    B = B.astype(float)
    A -= np.nanmean(A, axis=1, keepdims=True)
    B -= np.nanmean(B, axis=1, keepdims=True)
    # Track rows that are undefined (any NaN remaining, or zero variance)
    undef_A = np.any(np.isnan(A), axis=1) | (
        np.linalg.norm(np.nan_to_num(A), axis=1) == 0
    )
    undef_B = np.any(np.isnan(B), axis=1) | (
        np.linalg.norm(np.nan_to_num(B), axis=1) == 0
    )
    A = np.nan_to_num(A)
    B = np.nan_to_num(B)
    norm_A = np.linalg.norm(A, axis=1, keepdims=True)
    norm_B = np.linalg.norm(B, axis=1, keepdims=True)
    norm_A[norm_A == 0] = 1
    norm_B[norm_B == 0] = 1
    result = (A / norm_A) @ (B / norm_B).T
    result[undef_A, :] = np.nan
    result[:, undef_B] = np.nan
    return result


def get_ISI_histograms(param, ISIbins):

    fs = 3e4
    nclus = param["n_units"]
    KSdirs = param["KS_dirs"]
    good_units = param["good_units"]

    ISIMat = np.zeros((len(ISIbins) - 1, 2, nclus))
    index = 0
    for session in range(len(good_units)):
        times = np.load(os.path.join(KSdirs[session], "spike_times.npy")) / fs
        clusters = np.load(os.path.join(KSdirs[session], "spike_clusters.npy"))

        for clusid in tqdm(np.atleast_1d(good_units[session].squeeze())):
            idx = np.where(clusters == clusid)[0]
            if idx.size < 50:
                print(
                    f"Warning: Fewer than 50 spikes for neuron {clusid}, please check your inclusion criteria"
                )
            # cross-validation folds: first and second half of the unit's spikes
            # (before, the second fold was taken from the first half, i.e. the
            # second quarter of the spikes, a subset of the first fold)
            for cv, idx_cv in enumerate([idx[: idx.size // 2], idx[idx.size // 2 :]]):
                if idx_cv.size > 0:
                    ISIMat[:, cv, index], _ = np.histogram(
                        np.diff(times[idx_cv].astype(float)), bins=ISIbins
                    )

            index += 1
    return ISIMat


def ISI_correlations(param):

    # Define ISI bins
    ISIbins = np.concatenate(([0], 5 * 10 ** np.arange(-4, 0.1, 0.1)))
    ISIMat = get_ISI_histograms(param, ISIbins)
    A, B = ISIMat[:, 0, :].T, ISIMat[:, 1, :].T  # pull out each cross-validation fold

    return pairwise_histogram_correlation(A, B)  # compute pairwise correlations


def _isi_histogram_to_pmf(A, eps=1e-6):
    """
    Normalize each row of A (raw ISI histogram counts, one row per unit) into
    a probability mass function, with a small additive (Laplace-style)
    smoothing so KL divergence never divides by / takes the log of zero.

    Rows that sum to zero (no valid ISIs in that fold -- too few spikes) are
    marked undefined and returned as NaN, rather than smoothed into a
    degenerate near-uniform PMF that would look like real data.
    """
    A = A.astype(float)
    totals = A.sum(axis=1)
    undef = (totals == 0) | np.any(np.isnan(A), axis=1)
    safe_totals = np.where(totals == 0, 1.0, totals)[:, None]
    P = (A + eps) / (safe_totals + eps * A.shape[1])
    P[undef, :] = np.nan
    return P, undef


def _pairwise_kl_divergence(P, Q, chunk_size=500):
    """
    KL(P_i || Q_j) for every pair (i, j): sum_b P_i[b] * log(P_i[b] / Q_j[b]).
    Chunked over i to bound memory for large unit counts (mirrors
    metric_functions.get_euclidean_metrics_chunked's chunking pattern) --
    KL(P_i||Q_j) = sum_b P_i[b]*log(P_i[b]) - sum_b P_i[b]*log(Q_j[b]), so the
    first (i-only) term is precomputed once and the second is a single matrix
    product per chunk rather than an O(n^2 * n_bins) broadcasted array.

    Asymmetric like FR_diff/ISI_CV_diff/ISI_correlations' own (i, j) fold
    comparison -- not symmetrized, so entry (i, j) and (j, i) are genuinely
    different comparisons (fold 0 of i vs fold 1 of j, and vice versa).
    """
    n = P.shape[0]
    out = np.full((n, n), np.nan)
    logQ = np.log(Q)
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        Pc = P[start:end]
        logPc = np.log(Pc)
        self_term = np.nansum(Pc * logPc, axis=1)  # depends only on i
        cross_term = Pc @ logQ.T  # (chunk, n): sum_b P_i[b] * log(Q_j[b])
        out[start:end, :] = self_term[:, None] - cross_term
    return out


def _pairwise_wasserstein_distance(P, Q, bin_widths, chunk_size=500):
    """
    1D Wasserstein-1 (earth mover's) distance between P_i and Q_j for every
    pair (i, j), using the closed form for piecewise-constant distributions
    sharing the same (possibly non-uniform) bin edges:
        W1 = sum_k |CDF_P(k) - CDF_Q(k)| * bin_width(k)
    equivalent to scipy.stats.wasserstein_distance but vectorised across all
    pairs at once -- scipy has no batched/pairwise version, and an O(n^2) loop
    of per-pair scipy calls does not scale to realistic unit counts. Chunked
    over i to bound memory.
    """
    n = P.shape[0]
    out = np.full((n, n), np.nan)
    cdf_Q = np.cumsum(Q, axis=1)
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        cdf_Pc = np.cumsum(P[start:end], axis=1)
        diff = np.abs(cdf_Pc[:, None, :] - cdf_Q[None, :, :])  # (chunk, n, n_bins)
        out[start:end, :] = diff @ bin_widths
    return out


def ISI_KL_divergence(param):
    """
    Pairwise KL divergence between cross-validated ISI distributions --
    complements ISI_correlations (Pearson correlation between the same
    histograms) with a genuine distributional divergence: it penalises
    probability-mass mismatches regardless of how far apart the mismatched
    ISI values are (contrast with ISI_wasserstein_distance below).

    KLDiv[i, j] = KL(unit i's fold-0 ISI histogram || unit j's fold-1 ISI
    histogram). Lower values indicate more similar ISI distributions (likely
    same unit). Units with no valid ISIs in either fold are NaN across their
    *entire* row and column (see _isi_histogram_to_pmf) -- necessary because
    AUC() only checks for fully-NaN rows, so a unit with an undefined fold
    must be excluded symmetrically (both as itself and as a comparison
    partner) or its still-defined fold would silently leak into other units'
    comparisons while the unit itself goes unexcluded.

    Note: the AUC function expects higher = better match, so pass
    -ISI_KL_divergence(param) when calling AUC for this metric.
    """
    ISIbins = np.concatenate(([0], 5 * 10 ** np.arange(-4, 0.1, 0.1)))
    ISIMat = get_ISI_histograms(param, ISIbins)
    A, B = ISIMat[:, 0, :].T, ISIMat[:, 1, :].T  # (n_units, n_bins) each

    P, undef_P = _isi_histogram_to_pmf(A)
    Q, undef_Q = _isi_histogram_to_pmf(B)

    kl = _pairwise_kl_divergence(P, Q, chunk_size=param.get("chunk_size", 500))

    invalid = undef_P | undef_Q
    kl[invalid, :] = np.nan
    kl[:, invalid] = np.nan
    return kl


def ISI_wasserstein_distance(param):
    """
    Pairwise 1D Wasserstein (earth mover's) distance between cross-validated
    ISI distributions, using the actual ISI bin values (seconds) as the
    support -- unlike ISI_KL_divergence, this is sensitive to *how far apart*
    differing ISI values are, not just whether probability mass differs.

    WassDist[i, j]: unit i's fold-0 ISI histogram vs unit j's fold-1 ISI
    histogram. Lower values indicate more similar distributions (likely same
    unit). Units with no valid ISIs in either fold are NaN across their
    entire row and column (see ISI_KL_divergence's docstring for why this
    must be symmetric).

    Note: the AUC function expects higher = better match, so pass
    -ISI_wasserstein_distance(param) when calling AUC for this metric.
    """
    ISIbins = np.concatenate(([0], 5 * 10 ** np.arange(-4, 0.1, 0.1)))
    ISIMat = get_ISI_histograms(param, ISIbins)
    A, B = ISIMat[:, 0, :].T, ISIMat[:, 1, :].T

    P, undef_P = _isi_histogram_to_pmf(A)
    Q, undef_Q = _isi_histogram_to_pmf(B)
    bin_widths = np.diff(ISIbins)

    wass = _pairwise_wasserstein_distance(
        P, Q, bin_widths, chunk_size=param.get("chunk_size", 500)
    )

    invalid = undef_P | undef_Q
    wass[invalid, :] = np.nan
    wass[:, invalid] = np.nan
    return wass


def get_binned_psth(param, bin_size=0.01):
    """
    Bin spike times into a population activity matrix per session.
    Returns list of (n_units_session x n_time_bins) arrays, one per session.
    bin_size is in seconds (default 10 ms, matching MATLAB UMparam.binsz).
    """
    fs = 3e4
    KSdirs = param["KS_dirs"]
    good_units = param["good_units"]

    session_psthas = []
    for session in range(len(good_units)):
        times = np.load(os.path.join(KSdirs[session], "spike_times.npy")) / fs
        clusters = np.load(os.path.join(KSdirs[session], "spike_clusters.npy"))

        edges = np.arange(times.min() - bin_size / 2, times.max() + bin_size, bin_size)

        session_units = good_units[session]
        if hasattr(session_units, "squeeze"):
            session_units = session_units.squeeze()

        sr = np.zeros((len(session_units), len(edges) - 1))
        for uid, clusid in enumerate(session_units):
            idx = np.where(clusters == clusid)[0]
            if idx.size > 0:
                sr[uid, :], _ = np.histogram(times[idx], bins=edges)

        session_psthas.append(sr)

    return session_psthas


def _pairwise_corr_cols(A, B):
    """
    Pairwise Pearson r between all column pairs of A (n×p) and B (n×q),
    equivalent to MATLAB corr(A, B, 'rows', 'pairwise').

    NaN entries (at most one per column in our use case) are replaced by the
    column mean before correlating — a negligible approximation when NaNs are
    sparse. Columns that are entirely NaN or have zero variance are genuinely
    undefined and returned as NaN, not 0 -- a fabricated "0 correlation"
    would misleadingly look like a real, informative fingerprint mismatch
    rather than "no data" (mirrors pairwise_histogram_correlation's own
    compute-with-a-safe-placeholder-then-remask pattern, which already gets
    this right).
    Returns (p, q).
    """
    A = A.copy().astype(float)
    B = B.copy().astype(float)
    for M in (A, B):
        for j in range(M.shape[1]):
            nan_mask = np.isnan(M[:, j])
            if nan_mask.all():
                M[:, j] = 0.0  # placeholder (constant zero -> corrcoef gives NaN, remasked below)
            elif nan_mask.any():
                M[nan_mask, j] = np.nanmean(M[:, j])
    p = A.shape[1]
    combined = np.vstack([A.T, B.T])  # (p+q) × n
    with np.errstate(invalid="ignore", divide="ignore"):
        C = np.corrcoef(combined)  # (p+q) × (p+q)
    result = C[:p, p:]
    # A zero-variance column produces an entirely-NaN row/column in result --
    # use *all* (not any) to detect it: a normal column that merely pairs
    # against one such undefined column has exactly one NaN entry, not a
    # fully undefined row/column, and must not be masked out wholesale.
    undef_A = np.all(np.isnan(result), axis=1)
    undef_B = np.all(np.isnan(result), axis=0)
    result = np.nan_to_num(result, nan=0.0)
    result[undef_A, :] = np.nan
    result[:, undef_B] = np.nan
    return result


def refpop_correlations(param, matches=None, bin_size=0.01):
    """
    Cross-correlation population fingerprint (refPopCorr), following
    MATLAB ComputeFunctionalScores / CrossCorrelationFingerPrint.

    Within-session: fingerprint is the cross-validated pairwise correlation
    (fold1 vs fold2), i.e. MATLAB corr(fold1, fold2, 'rows', 'pairwise').

    Cross-session: the reference population is restricted to matched units
    (equal-length by definition of a match). Each unit's fingerprint is its
    correlation profile with those matched reference units in its own session;
    these equal-length vectors are then compared across sessions.

    Parameters
    ----------
    param : dict
        Must contain 'KS_dirs', 'good_units', 'n_units'.
    matches : np.ndarray (n_units, n_units) bool, optional
        Final match matrix. Required for cross-session blocks; cross-session
        blocks are left as zero when not provided.
    bin_size : float
        PSTH bin size in seconds (default 10 ms, matching UMparam.binsz).
    """
    session_psthas = get_binned_psth(param, bin_size)
    good_units = param["good_units"]
    n_sessions = len(good_units)
    eps = 1e-7

    session_fold1, session_fold2, session_avg = [], [], []
    for sr in session_psthas:
        n_fold = sr.shape[1] // 2
        C1 = np.corrcoef(sr[:, :n_fold])
        C2 = np.corrcoef(sr[:, n_fold : 2 * n_fold])
        # NaN here means a unit had zero variance in that fold (e.g. no
        # spikes) -- genuinely undefined, not "0 correlation". Left as NaN:
        # it propagates cleanly through arctanh/tanh below (no warning, no
        # crash -- verified), and _pairwise_corr_cols already knows how to
        # handle NaN-containing columns for the within-session block that
        # uses these arrays directly.
        # z-transform average of the two folds (MATLAB: tanh(nanmean(atanh(...))))
        avg = np.tanh(
            0.5
            * (
                np.arctanh(np.clip(C1, -1 + eps, 1 - eps))
                + np.arctanh(np.clip(C2, -1 + eps, 1 - eps))
            )
        )
        # NaN the diagonal — self-correlation is excluded from fingerprints
        np.fill_diagonal(C1, np.nan)
        np.fill_diagonal(C2, np.nan)
        np.fill_diagonal(avg, np.nan)
        session_fold1.append(C1)
        session_fold2.append(C2)
        session_avg.append(avg)

    unit_session = []
    for si, units in enumerate(good_units):
        if hasattr(units, "squeeze"):
            units = units.squeeze()
        unit_session.extend([si] * len(units))
    unit_session = np.array(unit_session)

    nclus = param["n_units"]
    refPopCorr = np.zeros((nclus, nclus))

    for si in range(n_sessions):
        rows_i = np.where(unit_session == si)[0]
        n_si = len(rows_i)

        for sj in range(n_sessions):
            rows_j = np.where(unit_session == sj)[0]
            n_sj = len(rows_j)

            if si == sj:
                # Cross-validated within-session fingerprint:
                # corr(fold1, fold2, 'rows', 'pairwise') — n_si observations
                block = _pairwise_corr_cols(session_fold1[si], session_fold2[si])

            else:
                if matches is None:
                    block = np.zeros((n_si, n_sj))
                else:
                    # Restrict reference population to matched units only.
                    # Both sessions contribute exactly the same number of matched
                    # units (one per pair), so fingerprint vectors are equal-length.
                    match_block = matches[np.ix_(rows_i, rows_j)]  # (n_si × n_sj)
                    match_pos = np.argwhere(match_block)  # (n_matched × 2)

                    if len(match_pos) == 0:
                        block = np.zeros((n_si, n_sj))
                    else:
                        local_si = match_pos[
                            :, 0
                        ]  # local indices of matched units in si
                        local_sj = match_pos[
                            :, 1
                        ]  # local indices of matched units in sj

                        # Each row is one matched unit's correlation with all session units.
                        # Diagonal NaN (self-correlation) already set via fill_diagonal above.
                        SC1 = session_avg[si][local_si, :]  # (n_matched × n_si)
                        SC2 = session_avg[sj][local_sj, :]  # (n_matched × n_sj)

                        # corr(SC1, SC2, 'rows', 'pairwise') → (n_si × n_sj)
                        block = _pairwise_corr_cols(SC1, SC2)

            refPopCorr[np.ix_(rows_i, rows_j)] = block

    return refPopCorr


def get_FR(param):
    """
    Compute mean firing rate (spikes/s) per unit for two cross-validation halves.
    Returns array of shape (2, n_units): FR[fold, unit].
    Units with too few spikes in a fold to bin a rate get FR = NaN -- not
    enough data to estimate a rate, distinct from a genuine near-zero rate,
    which would otherwise look like "identical firing rate" and bias
    FR_diff toward spuriously resembling a match for unrelated sparse units.
    """
    fs = 3e4
    nclus = param["n_units"]
    KSdirs = param["KS_dirs"]
    good_units = param["good_units"]

    FR = np.full((2, nclus), np.nan)
    index = 0
    for session in range(len(good_units)):
        times = np.load(os.path.join(KSdirs[session], "spike_times.npy")) / fs
        clusters = np.load(os.path.join(KSdirs[session], "spike_clusters.npy"))

        session_units = good_units[session]
        if hasattr(session_units, "squeeze"):
            session_units = session_units.squeeze()

        for clusid in session_units:
            idx = np.where(clusters == clusid)[0]
            if idx.size > 0:
                n = len(idx)
                for cv, cv_idx in enumerate([idx[: n // 2], idx[n // 2 :]]):
                    t_cv = times[cv_idx]
                    if len(t_cv) > 1:
                        bins = np.arange(int(t_cv.min()), int(t_cv.max()) + 2)
                        if len(bins) > 1:
                            FR[cv, index] = np.nanmean(np.histogram(t_cv, bins=bins)[0])
            index += 1

    return FR


def FR_diff(param):
    """
    Pairwise absolute firing rate difference (cross-validated), analogous to
    the MATLAB ComputeFunctionalScores FRDiff.

    FRDiff[i, j] = |FR_fold2[i] - FR_fold1[j]|.
    Lower values indicate more similar firing rates (likely same unit).

    Units where either fold's FR is NaN (get_FR: too few spikes to bin a
    rate) are NaN across their *entire* row and column here, not just the
    entries that directly involve the missing fold -- AUC() only checks for
    fully-NaN rows, so a unit must be excluded symmetrically (both as itself
    and as a comparison partner) or its still-finite fold would silently leak
    into other units' comparisons while the unit itself goes unexcluded.

    Note: the AUC function expects higher = better match, so pass
    -FR_diff(param) when calling AUC for this metric.
    """
    FR = get_FR(param)  # (2, n_units)
    diff = np.abs(FR[1, :, np.newaxis] - FR[0, np.newaxis, :])
    invalid = np.isnan(FR[0]) | np.isnan(FR[1])
    diff[invalid, :] = np.nan
    diff[:, invalid] = np.nan
    return diff


def get_ISI_CV(param):
    """
    Compute the coefficient of variation (CV = std/mean) of interspike intervals
    per unit for two cross-validation halves.
    Returns array of shape (2, n_units): CV[fold, unit].
    Units with fewer than 2 spikes in a fold get CV = NaN -- not enough data to
    estimate regularity, distinct from a genuinely low (near-zero) CV, which
    would otherwise look like "perfectly regular firing" and bias ISI_CV_diff
    toward spuriously resembling a match for unrelated sparse units.
    """
    fs = 3e4
    nclus = param["n_units"]
    KSdirs = param["KS_dirs"]
    good_units = param["good_units"]

    CV = np.full((2, nclus), np.nan)
    index = 0
    for session in range(len(good_units)):
        times = np.load(os.path.join(KSdirs[session], "spike_times.npy")) / fs
        clusters = np.load(os.path.join(KSdirs[session], "spike_clusters.npy"))

        session_units = good_units[session]
        if hasattr(session_units, "squeeze"):
            session_units = session_units.squeeze()

        for clusid in session_units:
            idx = np.where(clusters == clusid)[0]
            if idx.size > 1:
                n = len(idx)
                for cv, cv_idx in enumerate([idx[: n // 2], idx[n // 2 :]]):
                    isis = np.diff(times[cv_idx].astype(float))
                    if len(isis) > 0 and isis.mean() > 0:
                        CV[cv, index] = isis.std() / isis.mean()
            index += 1

    return CV


def ISI_CV_diff(param):
    """
    Pairwise absolute difference in ISI coefficient of variation (cross-validated).
    CVDiff[i, j] = |CV_fold2[i] - CV_fold1[j]|.
    Lower values indicate more similar firing regularity (likely same unit).

    Units where either fold's CV is NaN (get_ISI_CV: too few spikes to
    estimate) are NaN across their *entire* row and column here, not just the
    entries that directly involve the missing fold -- AUC() only checks for
    fully-NaN rows, so a unit must be excluded symmetrically (both as itself
    and as a comparison partner) or its still-finite fold would silently leak
    into other units' comparisons while the unit itself goes unexcluded.

    Note: the AUC function expects higher = better match, so pass
    -ISI_CV_diff(param) when calling AUC for this metric.
    """
    CV = get_ISI_CV(param)  # (2, n_units)
    diff = np.abs(CV[1, :, np.newaxis] - CV[0, np.newaxis, :])
    invalid = np.isnan(CV[0]) | np.isnan(CV[1])
    diff[invalid, :] = np.nan
    diff[:, invalid] = np.nan
    return diff

def get_natim_responses(param, merged_architecture=False):
    """
    Bin spike times into stimulus-triggered PSTH per session.
    Returns list of arrays with shape (n_time_bins, n_stimuli, n_units, max_repeats).
    Organized as: time × stimulus × neurons × repeats
    Time dimension: onset bins followed by offset bins (concatenated).
    """
    fs = 3e4
    nclus = param["n_units"]
    KSdirs = param["KS_dirs"]
    good_units = param["good_units"]

    session_timecourses = []
    session_stimulus_responses = []
    for session in range(len(good_units)):
        times = np.load(os.path.join(KSdirs[session], "spike_times.npy")) / fs
        clusters = np.load(os.path.join(KSdirs[session], "spike_clusters.npy"))

        session_units = good_units[session]
        if hasattr(session_units, "squeeze"):
            session_units = session_units.squeeze()
        n_units = len(session_units)

        # Try to load trial files; if they don't exist, use NaN arrays
        if merged_architecture:
            trial_path = KSdirs[session]
        else:
            trial_path = os.path.dirname(os.path.dirname(KSdirs[session]))
        try:
            trials_IDs = np.load(os.path.join(trial_path, "trial.imageIDs.npy"))
            trials_offsetTimes = np.load(
                os.path.join(trial_path, "trial.offsetTimes.npy")
            )
            trials_onsetTimes = np.load(
                os.path.join(trial_path, "trial.onsetTimes.npy")
            )
        except FileNotFoundError:
            # Trial files don't exist; return NaN arrays
            bin_size = 0.005
            onset_window = [-0.3, 0.5]
            offset_window = [0.0, 0.5]
            onset_bins = np.arange(
                onset_window[0], onset_window[1] + bin_size, bin_size
            )
            offset_bins = np.arange(
                offset_window[0], offset_window[1] + bin_size, bin_size
            )
            n_time_bins_total = (len(onset_bins) - 1) + (len(offset_bins) - 1)

            timecourse = np.full((2, n_time_bins_total, n_units), np.nan)
            stimulus_response = np.full((2, 112, n_units), np.nan)

            session_timecourses.append(timecourse)
            session_stimulus_responses.append(stimulus_response)
            continue

        bin_size = 0.005
        onset_window = [-0.3, 0.5]
        offset_window = [0.0, 0.5]
        psth, _ = get_stimulus_triggered_psth(
            times,
            clusters,
            trials_onsetTimes,
            trials_offsetTimes,
            trials_IDs,
            session_units,
            onset_window=onset_window,
            offset_window=offset_window,
            bin_size=bin_size,
        )

        # psth shape: (time, stimulus, neurons, repeats)
        # Average timecourse over stimuli and repeats: (fold, time, neurons)
        timecourse1 = np.nanmean(psth[:, :, :, 1::2], axis=(1, 3))
        timecourse2 = np.nanmean(psth[:, :, :, ::2], axis=(1, 3))
        timecourse = np.stack(
            [timecourse1, timecourse2], axis=0
        )  # shape: (fold, time, neurons)

        # Average response across repeats for each stimulus, using only first 200ms after onset
        # onset_window = [-0.3, 0.5], we want time 0 to 0.2s
        ms_after_onset = 0.2
        bins_in_window = int(ms_after_onset / bin_size)  # 40 bins
        onset_start_bin = int(
            (0 - onset_window[0]) / bin_size
        )  # skip to time 0 (60 bins)
        onset_end_bin = onset_start_bin + bins_in_window  # 100
        stimulus_response1 = np.nanmean(
            psth[onset_start_bin:onset_end_bin, :, :, 1::2], axis=(0, 3)
        )
        stimulus_response2 = np.nanmean(
            psth[onset_start_bin:onset_end_bin, :, :, ::2], axis=(0, 3)
        )
        stimulus_response = np.stack(
            [stimulus_response1, stimulus_response2], axis=0
        )  # shape: (fold, stimulus, neurons)

        session_timecourses.append(timecourse)
        session_stimulus_responses.append(stimulus_response)

    return session_stimulus_responses, session_timecourses


def get_stimulus_triggered_psth(
    times,
    clusters,
    trials_onsetTimes,
    trials_offsetTimes,
    trials_IDs,
    good_units,
    onset_window=[-0.3, 0.5],
    offset_window=[0, 0.5],
    bin_size=0.005,
):
    """
    Extract PSTH responses around stimulus onset and offset for each neuron.
    Groups trials by stimulus ID, organizing responses by stimulus identity.
    Onset and offset responses are concatenated along the time axis.

    Parameters
    ----------
    times : np.ndarray
        Spike times in seconds
    clusters : np.ndarray
        Cluster IDs for each spike
    trials_onsetTimes : np.ndarray
        Stimulus onset times for each trial
    trials_offsetTimes : np.ndarray
        Stimulus offset times for each trial
    trials_IDs : np.ndarray
        Stimulus IDs for each trial (groups stimulus presentations)
    good_units : array-like
        Unit IDs to include
    onset_window : list
        Time window around stimulus onset [start, end] in seconds
    offset_window : list
        Time window around stimulus offset [start, end] in seconds
    bin_size : float
        Bin size in seconds

    Returns
    -------
    psth : np.ndarray
        Shape (n_onset_bins + n_offset_bins, n_stimulus_types, n_units, max_repeats)
        Dimensions: time × stimulus × neurons × repeats
        Time dimension: onset bins [0:n_onset_bins] then offset bins [n_onset_bins:]
    unique_stimulus_ids : np.ndarray
        Unique stimulus IDs in order
    """

    if hasattr(good_units, "squeeze"):
        good_units = good_units.squeeze()

    good_units = np.array(good_units)
    n_units = len(good_units)

    # Get unique stimulus IDs and bin edges
    unique_stimulus_ids = np.unique(trials_IDs)
    n_stimulus_types = len(unique_stimulus_ids)

    onset_bins = np.arange(onset_window[0], onset_window[1] + bin_size, bin_size)
    offset_bins = np.arange(offset_window[0], offset_window[1] + bin_size, bin_size)
    n_onset_bins = len(onset_bins) - 1
    n_offset_bins = len(offset_bins) - 1
    n_time_bins_total = n_onset_bins + n_offset_bins

    # Count max repeats per stimulus to determine output size
    max_repeats = 0
    for stim_id in unique_stimulus_ids:
        n_repeats = np.sum(trials_IDs == stim_id)
        max_repeats = max(max_repeats, n_repeats)

    # Initialize output: time (onset+offset concatenated) × stimulus × neurons × repeats
    psth = np.zeros((n_time_bins_total, n_stimulus_types, n_units, max_repeats))

    # Extract PSTH for each stimulus type
    for stim_idx, stim_id in enumerate(unique_stimulus_ids):
        # Get all trials with this stimulus ID
        stim_trials = np.where(trials_IDs == stim_id)[0]
        # repeats this stimulus doesn't have are missing (NaN, skipped by the
        # nanmeans in get_natim_responses), not trials without spikes (0)
        psth[:, stim_idx, :, len(stim_trials):] = np.nan

        for repeat_idx, trial_idx in enumerate(stim_trials):
            trial_onset = trials_onsetTimes[trial_idx]
            trial_offset = trials_offsetTimes[trial_idx]

            # Extract spikes around onset
            onset_start = trial_onset + onset_window[0]
            onset_end = trial_onset + onset_window[1]
            onset_spike_mask = (times >= onset_start) & (times <= onset_end)
            onset_spike_times = times[onset_spike_mask] - trial_onset
            onset_spike_clusters = clusters[onset_spike_mask]

            # Extract spikes around offset
            offset_start = trial_offset + offset_window[0]
            offset_end = trial_offset + offset_window[1]
            offset_spike_mask = (times >= offset_start) & (times <= offset_end)
            offset_spike_times = times[offset_spike_mask] - trial_offset
            offset_spike_clusters = clusters[offset_spike_mask]

            # Bin spikes for each unit
            for unit_idx, unit in enumerate(good_units):
                # Onset PSTH (first n_onset_bins of time axis)
                unit_onset_spikes = onset_spike_times[onset_spike_clusters == unit]
                if len(unit_onset_spikes) > 0:
                    hist_onset, _ = np.histogram(unit_onset_spikes, bins=onset_bins)
                    psth[:n_onset_bins, stim_idx, unit_idx, repeat_idx] = hist_onset

                # Offset PSTH (remaining n_offset_bins of time axis)
                unit_offset_spikes = offset_spike_times[offset_spike_clusters == unit]
                if len(unit_offset_spikes) > 0:
                    hist_offset, _ = np.histogram(unit_offset_spikes, bins=offset_bins)
                    psth[
                        n_onset_bins : n_onset_bins + n_offset_bins,
                        stim_idx,
                        unit_idx,
                        repeat_idx,
                    ] = hist_offset

    return psth, unique_stimulus_ids


def natim_correlations(param, merged_architecture=False):
    """
    Compute pairwise correlations of natural image stimulus fingerprints across neurons.
    Fingerprints combine average timecourse over stimuli + average response across stimuli.

    merged_architecture must match how param["KS_dirs"] is laid out: True when
    KS_dirs points at a merged-dataset tree (trial.imageIDs.npy etc. copied
    directly into each session folder by generate_merged_dataset.py), False
    for the original per-mouse, non-merged KS directories (trial files live
    two levels up -- see get_natim_responses). Passing the wrong value means
    get_natim_responses looks in the wrong place, silently finds nothing
    (FileNotFoundError -> NaN fallback per session), and this score quietly
    disappears from functional_scores instead of erroring.
    """
    session_stimulus_responses, session_timecourses = get_natim_responses(
        param, merged_architecture=merged_architecture
    )

    # Concatenate fingerprints from all sessions
    all_timecourses = np.concatenate(
        session_timecourses, axis=2
    )  # (fold, time, n_all_units)
    all_stimulus_responses = np.concatenate(
        session_stimulus_responses, axis=2
    )  # (fold, stimulus, n_all_units)

    # Compute pairwise correlations for timecourses and stimulus responses
    timecourse_corr = pairwise_histogram_correlation(
        all_timecourses[0, :, :].T, all_timecourses[1, :, :].T
    )
    stimulus_corr = pairwise_histogram_correlation(
        all_stimulus_responses[0, :, :].T, all_stimulus_responses[1, :, :].T
    )

    # Fisher z-transform (arctanh; the former extra factor 0.5 shrank the
    # combined correlation without changing its ranking, so AUCs are unaffected)
    z_timecourse = np.arctanh(timecourse_corr)
    z_stimulus = np.arctanh(stimulus_corr)

    # Average z-scores
    z_fingerprint = (z_timecourse + z_stimulus) / 2.0

    # Inverse transform with tanh
    fingerprint_corr = np.tanh(z_fingerprint)
    return fingerprint_corr


def AUC(matches: np.ndarray, func_metric: np.ndarray, session_id):
    """
    The AUC depends on a functional metric which is considered as ground truth. This is passed in via func_metric.
    """

    # Filter out NaN values
    nan_mask = np.all(~np.isfinite(func_metric), axis=1)
    func_metric = func_metric[~nan_mask, :][:, ~nan_mask]
    matches = matches[~nan_mask, :][:, ~nan_mask]
    session_id = session_id[~nan_mask]

    # Only across-session pairs are meaningful for cross-session AUC.
    # P must be computed from across-session matches so that recall and FPR
    # are correctly normalised (DeepUnitMatch already filters to across-session
    # before calling this; UMPy's raw threshold matrix includes within-session
    # self-matches that would otherwise inflate P and deflate recall).
    within_session = (session_id[:, None] == session_id).astype(bool)
    func_across = func_metric[~within_session]
    matches_across = matches[~within_session]
    # Single undefined pairs (e.g. a unit with only one undefined fold: NaN
    # column, finite row) are left out too; argsort would otherwise rank NaN
    # as the highest value.
    defined = np.isfinite(func_across)
    func_across = func_across[defined]
    matches_across = matches_across[defined]

    P = np.sum(matches_across)
    if P < 1:
        raise ValueError("No matches found - can't compute AUC")

    sorted_indices = np.argsort(func_across)[::-1]

    tp, fp = 0, 0
    N = len(func_across) - P
    recall, fpr = [], []

    for idx in sorted_indices:
        if matches_across[idx]:
            tp += 1
        else:
            fp += 1
        recall.append(tp / P)
        fpr.append(fp / N)

    # NumPy compatibility: `np.trapezoid` exists in newer NumPy versions;
    # `np.trapz` is the older equivalent.
    if hasattr(np, "trapezoid"):
        auc = np.trapezoid(recall, fpr)
    else:
        auc = np.trapz(recall, fpr)
    return auc


# Functional scores where *lower* means a better match (so AUC() -- which
# expects higher = better -- must be called on the negated matrix). Single
# source of truth for this sign convention, instead of repeating the choice
# at every pipeline call site that computes an AUC for these metrics.
NEGATE_FOR_AUC = {"FR_diff", "ISI_CV_diff", "ISI_KL_divergence", "ISI_wasserstein_distance"}


def auc_summary_from_functional_scores(functional_scores, matches, session_id):
    """
    Recompute the scalar AUC for every functional score already collected in
    functional_scores (the same dict save_to_output writes into
    MatchTable.csv columns), applying the correct sign convention per metric
    (see NEGATE_FOR_AUC). Used to persist a small AUC_summary.json alongside
    the rest of a pipeline's output -- otherwise these numbers only ever get
    printed to console/logs.

    A metric that raises inside AUC() (e.g. no across-session matches survive
    after dropping its NaN rows) is silently omitted from the summary rather
    than failing the whole thing.

    Also includes "n_matches_across_sessions": the count of matches in
    `matches` restricted to across-session pairs -- excluding within-recording
    matches (including the trivial unit-matches-itself diagonal), regardless
    of whether a given pipeline's raw `matches` matrix already excludes
    within-session pairs itself (DeepUnitMatch's directional_filter_matrix and
    the EMD aggregator's final_matches both already do; UMPy's raw threshold
    matrix does not -- see AUC()'s own within_session filtering for why that
    matters). Applying the same across-session mask here regardless keeps the
    count consistent across all three, rather than depending on each
    pipeline's own filtering behaviour.
    """
    summary = {}
    for key, value in functional_scores.items():
        signed = -value if key in NEGATE_FOR_AUC else value
        try:
            summary[key] = float(AUC(matches, signed, session_id))
        except Exception:
            pass

    across_session = session_id[:, None] != session_id[None, :]
    summary["n_matches_across_sessions"] = int(np.sum(matches & across_session)) // 2
    return summary


if __name__ == "__main__":
    pass
