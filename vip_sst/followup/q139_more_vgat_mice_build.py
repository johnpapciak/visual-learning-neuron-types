#!/usr/bin/env python
"""Build the same dataset for the project's other Vgat-Cre mice, which have no cell-type labels.

Our six mice are the ones of project "Learning mFISH-V1omFISH" with HCR cell typing and a published ROI -> HCR
mapping. The project's metadata (queried 2026-12-11) lists 21 more Slc32a1-IRES-Cre x Oi1 (jGCaMP8s) mice with at
least 15 public processed multiplane sessions; 14 of them went through the whole curriculum to the OPHYS_1/4/6 image
sessions, the others are partway through training. Two (783551, 785054) have HCR assets but no mapping, so none
can be typed. Every imaged cell is inhibitory, as in our six, on the same rig, indicator and curriculum.

This reuses build_dataset.py unchanged (the teammates' file is not edited): its steps read the module globals
MICE and OUT, so they are set here before the steps run, and the outputs go to their own directory,
allen_visual_learning_data/derived/more_vgat/. The labels step is skipped (no mapping), so every ROI is left
"no_mapping_for_mouse", as for our untyped mouse 800792. The metadata service gives the newest sessions' start
times with a "T" between date and time; the manifest step rewrites them with a space, as all the others have, since
the package's assemble step parses the column with one format.

State (2026-12-11): 344 sessions of 16 mice are condensed. One session's asset is empty on the server (767018,
2025-01-31). The five newest mice (853372, 853375, 860497, 870599, 878874; 84 sessions) are NOT included: their
processed imaging assets hold no behavior (no stimulus, trial, running or lick tables; the pipeline now writes the
behavior to a second "processed" asset of the same name pattern, a few MB each), and that asset's NWB file stores
its text columns pickled, which the reader refuses to decode for safety ("unpickling data can execute arbitrary
code"). Left as it is until the owner decides; with it allowed, the two files would have to be merged for the
builder. Their imaging assets also hold the movies: see nwb_only_sync.

Usage:
  python vip_sst/followup/q139_more_vgat_mice_build.py manifest
  python vip_sst/followup/q139_more_vgat_mice_build.py condense --workers 4 [--limit N]
  VL_DERIVED=.../derived/more_vgat python vip_sst/code/build_data.py featurize --workers 8   (the package's own step)
  python vip_sst/followup/q139_more_vgat_mice_build.py assemble_untyped
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_dataset as bd  # noqa: E402

MORE_MICE = ["736963", "739564", "747107", "747667", "749315", "755252", "767018", "767022", "775682", "779891",
             "783551", "785054", "804670", "822862", "822867", "823831", "853372", "853375", "860497", "870599",
             "878874"]
assert not set(MORE_MICE) & set(bd.MICE)

bd.MICE = MORE_MICE
bd.OUT = bd.DATA / "derived" / "more_vgat"
_sync = bd.s3_sync


def nwb_only_sync(src: str, dst: Path, *extra: str) -> None:
    """The builder downloads a session's whole processed asset. The newest sessions' assets also hold the imaging
    movies (over 100 GB a session: seven of them filled the disk on 2026-12-11) and keep the NWB file in a folder
    (nwb/). The condense step reads nothing but the NWB file, so only that is fetched, and where it sits in a
    folder it is linked at the top of the download, where the builder looks for it."""
    if extra:                                               # the builder's own filtered downloads: unchanged
        return _sync(src, dst, *extra)
    _sync(src, dst, "--exclude", "*", "--include", "*.nwb.zarr/*")
    dst = Path(dst)
    if not list(dst.glob("*.nwb.zarr")):
        for z in sorted(dst.glob("*/*.nwb.zarr"))[:1]:
            (dst / z.name).symlink_to(z.relative_to(dst), target_is_directory=True)


bd.s3_sync = nwb_only_sync



def uniform_start_times() -> None:
    path = bd.OUT / "session_manifest.csv"
    m = pd.read_csv(path, dtype={"subject_id": str})
    m["session_start_time"] = m["session_start_time"].str.replace(r"^(\d{4}-\d{2}-\d{2})T", r"\1 ", regex=True)
    m.to_csv(path, index=False)


def assemble_untyped() -> None:
    """sessions.csv and cell_sessions.csv as the package's assemble step writes them, without its label tables (these
    mice have no ROI -> HCR mapping, so there are no tracked cells to check or to list)."""
    os.environ["VL_DERIVED"] = str(bd.OUT)                  # the package reads its dataset directory at import
    sys.path.insert(0, str(REPO / "vip_sst" / "code"))
    import build_data as vb
    feat = vb.OUT / "features"
    sessions = pd.DataFrame([json.loads(f.read_text()) for f in sorted(feat.glob("*_session.json"))])
    for col in ("join_status", "windows"):
        sessions[col] = sessions[col].map(json.dumps)
    sessions["subject_id"] = sessions["subject_id"].astype(str)
    sessions = sessions.merge(vb.learning_schedule(), on="session_id", how="left")
    sessions = sessions.sort_values(["subject_id", "session_index"]).reset_index(drop=True)
    sessions.to_csv(vb.OUT / "sessions.csv", index=False)
    keep = ["session_id", "session_index", "days_from_first", "stage", "stage_group", "acquisition_type", "kind",
            "image_set", "image_set_exposure", "hit_rate", "fa_rate", "dprime", "hit_rate_engaged",
            "fa_rate_engaged", "dprime_engaged", "engaged_frac_time", "mean_running_speed"]
    keep = [c for c in keep if c in sessions]
    cs = pd.concat([pd.read_csv(f) for f in sorted(feat.glob("*_cells.csv"))], ignore_index=True)
    cs = cs.merge(sessions[keep + ["subject_id"]], on="session_id", how="left")
    cs.insert(1, "subject_id", cs.pop("subject_id"))
    cs["image_selective"] = np.where(cs["image_anova_p"].notna(), (cs["image_anova_p"] < 0.01).astype(float), np.nan)
    cs.to_csv(vb.OUT / "cell_sessions.csv", index=False)
    print(f"assemble_untyped: {len(sessions)} sessions of {sessions['subject_id'].nunique()} mice, {len(cs)} "
          f"cell-session rows; kinds {sessions['kind'].value_counts().to_dict()}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["assemble_untyped"]:
        sys.exit(assemble_untyped())
    code = bd.main()
    if sys.argv[1:2] == ["manifest"]:
        uniform_start_times()
    sys.exit(code)
