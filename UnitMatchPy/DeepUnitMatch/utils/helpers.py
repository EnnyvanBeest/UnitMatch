import pandas as pd
import numpy as np
import os
import h5py
import json
import pickle
import sqlite3
import datetime
import sys


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # .../UnitMatchPy/DeepUnitMatch


def _paper_config():
    """
    PaperAnalyses/pipeline_config.py, the paths of the paper analysis. Imported
    only when needed: PaperAnalyses/ is not part of the installed package.
    """
    path = os.path.join(os.path.dirname(REPO_ROOT), "PaperAnalyses")
    if path not in sys.path:
        sys.path.insert(0, path)
    import pipeline_config

    return pipeline_config


def __getattr__(name):
    # PROJECT_ROOT (merged-data analysis output), METADATA_INDEX_PATH (recording
    # date of every session) and _cfg, as used by the paper-analysis scripts
    if name == "_cfg":
        return _paper_config()
    if name == "PROJECT_ROOT":
        return _paper_config().ANALYSIS_OUTPUT
    if name == "METADATA_INDEX_PATH":
        return _paper_config().METADATA_INDEX_PATH
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


_metadata_index_cache = None


def create_dataframe(good_units, prob_matrix, session_list=None):
    # Create dataframe for all session pairs

    # Get number of sessions and units per session
    if session_list is None:
        n_sessions = len(good_units)
        session_list = list(range(n_sessions))
    session_switch = np.cumsum(
        [np.asarray(units).ravel().shape[0] for units in good_units]
    )
    session_switch = np.insert(session_switch, 0, 0)

    d = {
        "RecSes1": [],
        "RecSes2": [],
        "ID1": [],
        "ID2": [],
        "Prob": [],
    }

    # Generate all pairs of sessions (including within-session pairs)
    for i, ses1 in enumerate(session_list):
        for j, ses2 in enumerate(session_list):
            units_ses1 = np.asarray(good_units[i]).ravel().astype(int)
            units_ses2 = np.asarray(good_units[j]).ravel().astype(int)
            n_units_ses1 = units_ses1.shape[0]
            n_units_ses2 = units_ses2.shape[0]

            # Extract probability matrix block for this session pair
            prob_block = prob_matrix[
                session_switch[i] : session_switch[i + 1],
                session_switch[j] : session_switch[j + 1],
            ]

            # Add all unit pairs from this session pair
            d["RecSes1"].extend([ses1] * (n_units_ses1 * n_units_ses2))
            d["RecSes2"].extend([ses2] * (n_units_ses1 * n_units_ses2))
            d["ID1"].extend(np.repeat(units_ses1, n_units_ses2).tolist())
            d["ID2"].extend(np.tile(units_ses2, n_units_ses1).tolist())
            d["Prob"].extend(prob_block.ravel().tolist())

    df = pd.DataFrame(d)
    return df


def get_unit_id(filepath: str):
    fp = os.path.basename(filepath)
    if fp[:4] == "Unit" and fp[-14:] == "_RawSpikes.npy":
        fp = fp.replace("Unit", "")
        id = fp.replace("_RawSpikes.npy", "")
        if "+" in id:
            id = id[: id.find("+")]
        if "#" in id:
            id = id.replace("#", "")
        try:
            return int(id)
        except:
            print(id)
            raise ValueError(f"Invalid filepath format for this waveform: {filepath}")
    else:
        raise ValueError(f"Invalid filepath format for this waveform: {filepath}")


def read_pos(path, skip_removed_units=True):
    files = os.listdir(path)
    x = []
    y = []
    filenames = []

    for file in files:
        if skip_removed_units:
            if "+" in file or "#" in file:
                continue
        fp = os.path.join(path, file)
        with h5py.File(fp, "r") as f:
            # waveform = f['waveform'][()]
            MaxSitepos = f["MaxSitepos"][()]
        x.append(MaxSitepos[0])
        y.append(MaxSitepos[1])
        filenames.append(get_unit_id(file))
    output = {"ID": filenames, "x": x, "y": y}
    return pd.DataFrame(output).sort_values("ID").reset_index(drop=True)


def _load_metadata_index():
    """Load and cache the committed metadata_index.json (built once per process)."""
    global _metadata_index_cache
    if _metadata_index_cache is None:
        METADATA_INDEX_PATH = _paper_config().METADATA_INDEX_PATH
        if not os.path.isfile(METADATA_INDEX_PATH):
            raise FileNotFoundError(
                f"Metadata index not found at {METADATA_INDEX_PATH}; "
                f"run build_metadata_index.py to create it."
            )
        with open(METADATA_INDEX_PATH) as f:
            _metadata_index_cache = json.load(f)
    return _metadata_index_cache


def loc_key_from_mt_path(mt_path: str):
    """Machine-independent 'mouse/probe/loc' key for a match-table path.

    mt_path is always <data_root>/<mouse>/<probe>/<loc>/<mt_name>.csv, so the key
    is derived purely from the trailing path components -- independent of the data
    root prefix and of the match-table filename. Used by both the metadata index
    builder (build_metadata_index.py) and expids_from_index() so the keys agree.
    """
    loc_dir = os.path.dirname(mt_path)
    loc = os.path.basename(loc_dir)
    probe = os.path.basename(os.path.dirname(loc_dir))
    mouse = os.path.basename(os.path.dirname(os.path.dirname(loc_dir)))
    return f"{mouse}/{probe}/{loc}"


def _index_entry(key: str):
    """Look up a 'mouse/probe/loc' key in the committed metadata index."""
    index = _load_metadata_index()
    if key not in index:
        raise KeyError(
            f"'{key}' is not in the metadata index ({_paper_config().METADATA_INDEX_PATH}); "
            f"re-run build_metadata_index.py if this location is new."
        )
    return index[key]


_session_folder_cache = {}


def session_folders(mouse, probe, loc):
    """
    {RecSes (1-based int): position in the location's full session list} for
    the merged-data runs of this location.

    metadata_index.json numbers sessions by folder (key = folder + 1), but a
    run's RecSes count only the sessions it loaded: sessions without usable
    units are dropped (see run_deepunitmatch_batch_onMerged.load_waveforms_for_good_units),
    so after a dropped session RecSes and folder differ. Every run saves the
    folder of each RecSes as param["session_index"] (all methods load the same
    sessions); older outputs without it fall back to RecSes = folder + 1.
    """
    key = (mouse, probe, loc)
    if key not in _session_folder_cache:
        mapping = None
        for method in ("DeepUnitMatch", "UMPy"):
            path = os.path.join(_paper_config().ANALYSIS_OUTPUT, mouse, probe, loc, method, "UMparam.pickle")
            if os.path.isfile(path):
                with open(path, "rb") as f:
                    index = pickle.load(f).get("session_index")
                if index is not None:
                    mapping = {recses: int(folder) for recses, folder in enumerate(index, start=1)}
                    break
        _session_folder_cache[key] = mapping
    return _session_folder_cache[key]


def _by_recses(mouse, probe, loc, per_folder_key):
    """Re-key a {str(folder + 1): value} dict of the metadata index by RecSes."""
    folders = session_folders(mouse, probe, loc)
    if folders is None:  # older outputs: RecSes = folder + 1
        return {int(k): v for k, v in per_folder_key.items()}
    return {recses: per_folder_key.get(str(folder + 1)) for recses, folder in folders.items()}


def expids_from_index(mt_path: str):
    """Data-drive-free replacement for expids_from_metadata.

    Returns (exp_ids, metadata) with the exact same shape as expids_from_metadata,
    but reads everything from the committed metadata_index.json instead of scanning
    the loc directory's per-experiment metadata.json files. Only the mt_path (its
    trailing mouse/probe/loc components) is needed -- the data drive does not have
    to be mounted.

    exp_ids maps each RecSes (int) to its experiment folder name; metadata is the
    loc-level dict with "mouse", "probe" and "loc".
    """
    entry = _index_entry(loc_key_from_mt_path(mt_path))
    exp_ids = _by_recses(entry["mouse"], entry["probe"], entry["loc"], entry["exp_ids"])
    metadata = {k: entry[k] for k in ("mouse", "probe", "loc")}
    return exp_ids, metadata


def index_dates_from_loc(mouse, probe, loc):
    """Return {RecSes (int): datetime.date | None} for a location from the index.

    Reads the per-session recording dates baked into metadata_index.json by
    build_metadata_index.py, so no per-experiment metadata.json (and no mounted
    data drive) is needed at test time.
    """
    entry = _index_entry(f"{mouse}/{probe}/{loc}")
    # the index is keyed by folder; RecSes can differ (see session_folders)
    by_recses = _by_recses(mouse, probe, loc, entry.get("dates", {}))
    return {recses: datetime.date.fromisoformat(d) if d else None for recses, d in by_recses.items()}


def pick(mt, r1, r2, tight: bool = False):
    if tight:
        return mt.loc[(mt["RecSes1"] == r1) & (mt["RecSes2"] == r2)]
    else:
        return mt.loc[(mt["RecSes1"].isin([r1, r2])) & (mt["RecSes2"].isin([r1, r2]))]


def create_um_lookup(UM_results):
    """Create a fast lookup dictionary for UM_results"""
    lookup = {}
    for _, row in UM_results.iterrows():
        key = (row["mouse"], row["probe"], row["loc"])
        if key not in lookup:
            lookup[key] = []
        lookup[key].append(row.to_dict())
    return {k: pd.DataFrame(v) for k, v in lookup.items()}


def get_locations_from_sqlite(db_path="matchtables.db"):
    """Get all locations from the SQLite database"""
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()
    cursor.execute("SELECT name FROM sqlite_master WHERE type='table';")
    tables = cursor.fetchall()
    conn.close()

    locations = []
    for table in tables:
        name = table[0]
        parts = name.split("_")
        mouse = parts[0]
        probe = parts[1]
        loc = "_".join(parts[2:])  # Join remaining parts for loc  

        # if mouse != "AL036" or probe != "19011116882" or loc != "2":
        #   continue

        locations.append((mouse, probe, loc))
    return locations


def save_intermediate_results(results_accumulator, results_dir, col_names):
    """Save intermediate results to avoid losing work"""
    for col_name in col_names:
        if results_accumulator[col_name]:
            df = pd.concat(results_accumulator[col_name], ignore_index=True)
            temp_path = os.path.join(results_dir, f"{col_name}_results_temp.csv")
            df.to_csv(temp_path, index=False)


def save_final_results(results_accumulator, results_dir, save_names=None):
    """Save final consolidated results"""
    os.makedirs(results_dir, exist_ok=True)

    for i, col_name in enumerate(results_accumulator):
        if save_names and i < len(save_names):
            save_name = save_names[i]
        else:
            save_name = col_name

        temp_path = os.path.join(results_dir, f"{save_name}_results_temp.csv")
        final_path = os.path.join(results_dir, f"{save_name}_results.csv")

        # The accumulator holds every location; the temp file is only a snapshot
        # of part of it (written every 20 locations in case of a crash). It used
        # to be concatenated with the accumulator here, so every location in the
        # snapshot was written twice: drop_duplicates() missed the copies because
        # reading the temp CSV back changes dtypes (probe/loc as int, not str).
        df_final = pd.concat(results_accumulator[col_name], ignore_index=True)
        if os.path.exists(temp_path):
            os.remove(temp_path)

        df_final.drop_duplicates(inplace=True)
        df_final = df_final.reset_index(drop=True)

        df_final.to_csv(final_path, index=False)
        print(f"Saved {len(df_final)} results for {save_name}")

def avg_across_directions(mt: pd.DataFrame, columns: list):
    """
    Take the entire match table and average across rows in each direction.
    """

    # Create DataFrame for forward direction
    forward = mt.loc[mt["RecSes1"] < mt["RecSes2"]].copy()

    # Create a MultiIndex for efficient lookup
    mt_indexed = mt.set_index(["RecSes1", "ID1", "RecSes2", "ID2"])

    # Create a reversed index for lookup
    reverse_indices = [
        (r2, i2, r1, i1)
        for r1, i1, r2, i2 in zip(
            forward["RecSes1"], forward["ID1"], forward["RecSes2"], forward["ID2"]
        )
    ]

    # Get the reverse values for all rows at once
    reverse_values = mt_indexed.loc[reverse_indices, columns].values

    # Calculate average and update forward DataFrame
    forward.loc[:, columns] = (forward[columns].values + reverse_values) / 2

    return forward