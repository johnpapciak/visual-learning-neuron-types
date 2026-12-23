#!/usr/bin/env python
"""Extract the Neuropixels mice's novel-image sessions, as q83 extracted their familiar ones.

Each mouse of q83's selection was recorded on a second day with images it had not seen in training ("Novel" in the
sessions table; a new insertion, so other units). Per mouse of q83's selection, its Novel session with no abnormal
histology or activity noted, extracted by q83.extract unchanged (the same layout, units filter, eye tracking and
optotagging counts) into external_data/allen_vbn/extracted_novel/. Each NWB file goes into its own new directory under
external_data/allen_vbn/download/ and is deleted after reading, as in q83.

Output: external_data/allen_vbn/extracted_novel/<session>.npz, external_data/allen_vbn/meta/q90_selection.csv
Usage: python vip_sst/followup/q90_vbn_extract_novel.py   (after q83)
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import q83_vbn_extract as q83  # noqa: E402

TARGET = q83.VBN / "extracted_novel"
WORKERS = 3                # files downloaded and read at once (each 2.5-3.7 GB)


def choose_novel(sessions: pd.DataFrame) -> pd.DataFrame:
    mice = pd.read_csv(q83.META / "q83_selection.csv")["mouse_id"]
    s = sessions[(sessions["experience_level"] == "Novel") & sessions["abnormal_histology"].isna()
                 & sessions["abnormal_activity"].isna() & sessions["mouse_id"].isin(mice)]
    return s.sort_values("ecephys_session_id").drop_duplicates("mouse_id")


def job(args: tuple[int, pd.DataFrame]) -> str:
    q83.VBN_RAW = TARGET
    return q83.extract(*args)


def main() -> None:
    TARGET.mkdir(parents=True, exist_ok=True)
    sessions, good = q83.metadata()
    sel = choose_novel(sessions)
    sel.to_csv(q83.META / "q90_selection.csv", index=False)
    print(f"{len(sel)} novel sessions of {sel.mouse_id.nunique()} mice", flush=True)
    jobs = [(sid, good[good["ecephys_session_id"] == sid]) for sid in sel["ecephys_session_id"].astype(int)]
    with Pool(WORKERS) as pool:
        for msg in pool.imap_unordered(job, jobs):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
