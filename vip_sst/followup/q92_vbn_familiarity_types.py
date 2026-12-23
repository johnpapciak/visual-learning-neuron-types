#!/usr/bin/env python
"""Does familiarity spare Sst's response in identified Sst units? Result 25 in the Neuropixels mice.

Result 25 (our mice, imaging): familiarity halves the fast excitation of Pvalb, Lamp5 and Vip, and new images restore
it (from late training to the first day with a new set: Pvalb x1.8, Lamp5 x3.3, Vip's early peak x2.8), while Sst's
response is spared (x0.93); relative to each fast type, Sst's response is spared in every mouse. Each Neuropixels mouse
(q83, q90) was recorded once with its trained images ("familiar") and once with images it had never seen ("novel";
the other of the sets G and H; 46 of 49 mice the familiar session first), and in the Sst and Vip lines the light
identifies those cells (q86).

Per session (familiar: q83's files; novel: q90's), each good unit of the visual cortical areas is a tagged unit of
its line, untagged fast-spiking (waveform duration below q86.FS_MAX ms; mostly Pvalb cells) or untagged
regular-spiking (mostly excitatory cells). Tagging: q86's rule (q86.threshold: p < q86.P_TAG unless the wild-type
units' passes put a line's false-discovery rate above 10%, and at least q86.MIN_GAIN added spikes per pulse), fixed
on the familiar sessions; the familiar sessions' tags from q86_units.csv, the novel sessions' from q86.light_table on
q90's files with the rule applied to them anew (the wild-type mice's novel sessions give their false positives). A
unit's image response: its mean spike rate over a window after a flash's onset minus that over [-0.1, 0) before it,
averaged over the flashes; windows [0.02, 0.12) s (early; Vip's brief excitation in result 25), [0.02, 0.25) s
(Pvalb's) and [0.12, 0.30) s (late; Vip's later component); the 10 ms bins whose centers lie in the window. Flashes
of the active block: repeats (not a change, not omitted, the flash before not omitted, at least q81.POS_MIN flashes
after a change, no lick over [-0.75, 0.3) s) and changes (not omitted, no lick over [-0.75, 0) s, no reward over
[-0.1, 0.15) s, which leaves out the free rewards), separately; licks after a change can still fall in its windows
from 0.15 s on. Each kind also over the first half of the active block alone (result 25 used the first half of each
session: new images lose their novelty as a session goes on). Per session and group, the mean over units; per mouse,
the novel-to-familiar ratio of the two sessions' means (log2; mice where either mean is not positive are counted and
left out); across mice q81.summary. Unit composition differs between the two days (new insertions), so also per area:
each area's ratio, averaged over the areas with at least MIN_AREA units of the group on both days. Primary test, set
before any novel session was examined: in the Sst mice, the repeats' response over [0.02, 0.25) s, log2 of the
Sst-tagged units' novel-to-familiar ratio minus that of the untagged fast-spiking units, paired over mice (result 25
predicts it negative: Sst spared relative to the fast type).

Also adaptation to the repeated image: per mouse, day and group, log2 of the repeats' response over the changes' (an
image's first flash after a run of another; each a mean over units); each group across mice, and the tagged units
minus the untagged, paired over mice. Secondary: the Sst-tagged units split by waveform (narrow below q86.FS_MAX ms,
as q86's groups). Checks (checks): the primary test with at least q86.MIN_TAGGED tagged units on each day, and by
recording order; the untagged groups' ratios by the familiar image set (every Sst mouse had set G as its familiar
set, so for the Sst units novelty and the image set cannot be told apart).

Result (2026-12-11; verified, with corrections, in the twenty-second review; result 52): novel sessions tagged anew
at p < 1e-6 (none of 7,872 wild-type units passing): 719 Sst-tagged units, 10 Vip-tagged. Primary: repeats,
Sst-tagged minus fast-spiking, log2 novel/familiar −1.43 (1/20 mice, 95% CI −1.88 to −0.98, p < 0.001): Sst ×1.1
(+0.15, n.s.), fast-spiking ×2.4 (+1.29, 49/49), regular-spiking ×2.2 (+1.16, 49/49); per area −1.71; changes −0.81
(4/20). Narrow and broad Sst units alike (+0.34, +0.36; against fast-spiking −1.23 and −1.25). With at least 2 tagged
units each day −1.41 (1/19); familiar day first −1.34 (1/17). All Sst mice had set G as their familiar set; in the
wild-type mice the fast-spiking units rise +1.41 when H is new and +0.78 when G is (Welch p = 0.06; the review's
v7b). Adaptation (repeats over changes): Sst −0.62, fast-spiking −1.40, regular-spiking −1.52 on the familiar day
(Sst minus fast-spiking +0.93, 20/20); on the novel day +0.32 (18/20, p < 0.001), over the misses alone +0.14
(p = 0.05; the review's v7d). Vip: 8 visual tagged units on the novel day, in 5 mice, a ratio in 3–4 (the review's
v1); cannot tell.

Output: vip_sst/followup/output/q92_units.csv, q92_sessions.csv, q92_mouse.csv, q92_adaptation.csv, q92_tests.csv
Usage: python vip_sst/followup/q92_vbn_familiarity_types.py   (after q86 and q90)
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import q81_allen_prechange_excitatory as q81  # noqa: E402
import q83_vbn_extract as q83  # noqa: E402
import q86_vbn_tagged_types as q86  # noqa: E402
import q90_vbn_extract_novel as q90  # noqa: E402

OUT = HERE / "output"
WINDOWS = {"early": (0.02, 0.12), "full": (0.02, 0.25), "late": (0.12, 0.30)}
BASE = (-0.1, 0.0)
MIN_AREA = 3               # units of a group in an area, on each day, for the per-area ratio
GROUPS = ("Sst tagged", "Vip tagged", "VIS FS", "VIS RS", "Sst tagged narrow", "Sst tagged broad")
TAGGED = ("Sst tagged", "Vip tagged", "Sst tagged narrow", "Sst tagged broad")


def tags() -> pd.DataFrame:
    """Each visual unit's group on each day."""
    fam = pd.read_csv(OUT / "q86_units.csv")[["session", "line", "unit_id", "tagged", "waveform_duration"]]
    raw = q83.VBN_RAW
    q83.VBN_RAW = q90.TARGET
    try:
        nov = q86.light_table(q83.META / "q90_selection.csv")
    finally:
        q83.VBN_RAW = raw
    p_cut, _ = q86.threshold(nov)                  # q86's rule, with the novel sessions' own wild-type check
    passes = (nov["p"] < p_cut) & (nov["gain"] >= q86.MIN_GAIN)
    nov["tagged"] = passes & (nov["line"] != "wt")
    print(f"novel sessions: p < {p_cut:g}; {nov['tagged'].sum()} tagged units "
          f"({nov.groupby('line')['tagged'].sum().to_dict()}); wild-type units passing "
          f"{int(passes[nov['line'] == 'wt'].sum())} of {int((nov['line'] == 'wt').sum())}", flush=True)
    u = pd.concat([fam.assign(day="familiar"), nov[fam.columns].assign(day="novel")], ignore_index=True)
    fs = u["waveform_duration"] < q86.FS_MAX
    u["group"] = np.where(u["tagged"], u["line"] + " tagged", np.where(fs, "VIS FS", "VIS RS"))
    return u


def responses(job: tuple[int, str, dict]) -> pd.DataFrame | str:
    """Each visual unit's mean image response in one session, per flash kind and window. With a fourth element in job,
    a tuple of image names, each kind is also split by whether its image is one of them (q101)."""
    sid, day, group, *shared = job
    try:
        z = np.load((q83.VBN_RAW if day == "familiar" else q90.TARGET) / f"{sid}.npz")
        t, counts, uid, area = z["t"], z["unit_counts"], z["unit_ids"], z["unit_area"]
        dt = float(np.median(np.diff(t)))
        cs = np.vstack([np.zeros((1, counts.shape[1]), np.int64), np.cumsum(counts, axis=0, dtype=np.int64)])
        o = np.argsort(z["start"])
        st, om, ch, since = z["start"][o], z["omitted"][o] | (z["image"][o] == "omitted"), z["is_change"][o], \
            z["since_change"][o]
        licks, rewards = np.sort(z["licks"]), np.sort(z["rewards"])

        def count(times: np.ndarray, a: float, b: float) -> np.ndarray:
            return np.searchsorted(times, st + b) - np.searchsorted(times, st + a)

        prev_ok = np.r_[False, ~om[:-1]]
        kinds = {"repeats": ~ch & ~om & prev_ok & (since >= q81.POS_MIN) & (count(licks, -0.75, 0.30) == 0),
                 "changes": ch & ~om & (count(licks, -0.75, 0.0) == 0) & (count(rewards, -0.10, 0.15) == 0)}
        first = st < (st[0] + st[-1]) / 2                  # the first half of the active block
        kinds |= {f"{k}, first half": m & first for k, m in list(kinds.items())}
        if shared:
            img = np.isin(z["image"][o], shared[0])
            kinds |= {f"{k} | {name}": m & sel for k, m in list(kinds.items())
                      for name, sel in (("shared images", img), ("other images", ~img))}

        def rate(s: np.ndarray, a: float, b: float) -> np.ndarray:
            i0, i1 = np.searchsorted(t, s + a), np.searchsorted(t, s + b)     # the bins whose centers lie inside
            return (cs[i1] - cs[i0]) / ((i1 - i0)[:, None] * dt)

        rows = []
        for kind, m in kinds.items():
            s = st[m]
            s = s[(s + BASE[0] > t[0]) & (s + 0.30 < t[-1])]
            base = rate(s, *BASE).mean(axis=0)
            out = {"session": sid, "day": day, "unit_id": uid, "area": area, "kind": kind, "flashes": len(s),
                   "baseline": base}
            for w, (a, b) in WINDOWS.items():
                out[w] = rate(s, a, b).mean(axis=0) - base
            rows.append(pd.DataFrame(out))
        d = pd.concat(rows, ignore_index=True)
        d["group"] = d["unit_id"].map(group)
        return d.dropna(subset=["group"])
    except Exception as err:  # reported and left out
        return f"{day} {sid}: {err!r}"


def log_ratio(nov: pd.Series, fam: pd.Series) -> pd.Series:
    ok = (nov > 0) & (fam > 0)
    return np.log2(nov.where(ok) / fam.where(ok))


def checks(pm: pd.DataFrame) -> list[dict]:
    """The primary test with at least q86.MIN_TAGGED tagged units on each day, by recording order, and the untagged
    groups' ratios by the familiar image set (every Sst mouse had set G as its familiar set)."""
    meta = {}
    for day, f in (("familiar", "q83_selection.csv"), ("novel", "q90_selection.csv")):
        sel = pd.read_csv(q83.META / f).set_index("mouse_id")
        meta[f"date {day}"] = pd.to_datetime(sel["date_of_acquisition"], utc=True, format="mixed")
        meta[f"set {day}"] = sel["image_set"]
    meta = pd.DataFrame(meta)
    meta["order"] = np.where(meta["date novel"] < meta["date familiar"], "novel day first", "familiar day first")
    col, out = "full: log2 novel/familiar", []
    w = pm[pm["kind"] == "repeats"].pivot(index="mouse_id", columns="group")
    diff = w[(col, "Sst tagged")] - w[(col, "VIS FS")]
    n_min = q86.MIN_TAGGED
    enough = (w[("units familiar", "Sst tagged")] >= n_min) & (w[("units novel", "Sst tagged")] >= n_min)
    out.append({"kind": "check, repeats", "effect": f"primary, at least {q86.MIN_TAGGED} tagged units each day",
                **q81.summary(diff[enough].dropna())})
    for order, g in meta.groupby("order"):
        v = diff.reindex(g.index).dropna()
        if len(v) >= 3:
            out.append({"kind": "check, repeats", "effect": f"primary, {order}", **q81.summary(v)})
    for kind in ("repeats", "changes"):
        w = pm[pm["kind"] == kind].pivot(index="mouse_id", columns="group")
        for grp in ("VIS FS", "VIS RS"):
            for image_set, g in meta.groupby("set familiar"):
                v = w[(col, grp)].reindex(g.index).dropna()
                if len(v) >= 3:
                    out.append({"kind": f"check, {kind}", "effect": f"{grp} {col}, familiar set {image_set}",
                                **q81.summary(v)})
    return out


def main() -> None:
    u = tags()
    pairs = pd.read_csv(q83.META / "q83_selection.csv")[["mouse_id", "ecephys_session_id"]].merge(
        pd.read_csv(q83.META / "q90_selection.csv")[["mouse_id", "ecephys_session_id"]], on="mouse_id",
        suffixes=("_familiar", "_novel"))
    jobs = []
    for day in ("familiar", "novel"):
        for sid in pairs[f"ecephys_session_id_{day}"].astype(int):
            g = u[(u["session"] == sid) & (u["day"] == day)]
            jobs.append((sid, day, dict(zip(g["unit_id"], g["group"]))))
    with Pool(6) as pool:
        res = pool.map(responses, jobs)
    for r in res:
        if isinstance(r, str):
            print(r)
    d = pd.concat([r for r in res if not isinstance(r, str)], ignore_index=True)
    mouse = pd.concat([pairs.rename(columns={f"ecephys_session_id_{x}": "session"}).assign(day=x)[
        ["mouse_id", "session", "day"]] for x in ("familiar", "novel")])
    d = d.merge(mouse, on=["session", "day"], validate="many_to_one")
    d.to_csv(OUT / "q92_units.csv", index=False)
    wd = u.drop_duplicates("unit_id").set_index("unit_id")["waveform_duration"]
    sst = d[d["group"] == "Sst tagged"]           # secondary: the Sst-tagged units split by waveform, as q86's groups
    d = pd.concat([d, sst.assign(group=np.where(sst["unit_id"].map(wd) < q86.FS_MAX, "Sst tagged narrow",
                                                "Sst tagged broad"))], ignore_index=True)

    s = d.groupby(["mouse_id", "day", "kind", "group"]).agg(units=("unit_id", "size"),
                                                           **{w: (w, "mean") for w in WINDOWS}).reset_index()
    s.to_csv(OUT / "q92_sessions.csv", index=False)
    a = d.groupby(["mouse_id", "day", "kind", "group", "area"]).agg(units=("unit_id", "size"),
                                                                    **{w: (w, "mean") for w in WINDOWS}).reset_index()
    rows = []
    for (m, kind, grp), g in s.groupby(["mouse_id", "kind", "group"]):
        if set(g["day"]) != {"familiar", "novel"}:
            continue
        f, n = g.set_index("day").loc["familiar"], g.set_index("day").loc["novel"]
        r = {"mouse_id": m, "kind": kind, "group": grp, "units familiar": f["units"], "units novel": n["units"]}
        for w in WINDOWS:
            r[f"{w}: familiar"], r[f"{w}: novel"] = f[w], n[w]
            r[f"{w}: log2 novel/familiar"] = log_ratio(pd.Series([n[w]]), pd.Series([f[w]])).iloc[0]
        ga = a[(a["mouse_id"] == m) & (a["kind"] == kind) & (a["group"] == grp)].pivot(index="area", columns="day")
        if {("units", "familiar"), ("units", "novel")} <= set(ga.columns):
            keep = (ga[("units", "familiar")] >= MIN_AREA) & (ga[("units", "novel")] >= MIN_AREA)
            for w in WINDOWS:
                lr = log_ratio(ga.loc[keep, (w, "novel")], ga.loc[keep, (w, "familiar")])
                r[f"{w}: log2 novel/familiar, per area"] = lr.mean() if lr.notna().any() else np.nan
        rows.append(r)
    pm = pd.DataFrame(rows)
    pm.to_csv(OUT / "q92_mouse.csv", index=False)

    tests = []
    for (kind, grp), g in pm.groupby(["kind", "group"]):
        for w in WINDOWS:
            for col in (f"{w}: log2 novel/familiar", f"{w}: log2 novel/familiar, per area"):
                if col in g and g[col].notna().sum() >= 3:
                    tests.append({"kind": kind, "effect": f"{grp} {col}", "left out (not positive)":
                                  int(g[col].isna().sum()), **q81.summary(g[col])})
    for kind in pm["kind"].unique():
        w_ = pm[pm["kind"] == kind].pivot(index="mouse_id", columns="group")
        for tagged in TAGGED:
            for other in ("VIS FS", "VIS RS"):
                for w in WINDOWS:
                    for suffix in ("", ", per area"):
                        col = f"{w}: log2 novel/familiar{suffix}"
                        if (col, tagged) not in w_ or (col, other) not in w_:
                            continue
                        diff = (w_[(col, tagged)] - w_[(col, other)]).dropna()
                        if len(diff) >= 3:
                            tests.append({"kind": kind, "effect": f"{tagged} minus {other}, {col}",
                                          **q81.summary(diff)})
    # adaptation within a session: the repeats' response relative to the changes', per mouse, day and group
    ad = s[s["kind"].isin(["repeats", "changes"])].pivot_table(index=["mouse_id", "day", "group"], columns="kind",
                                                                 values=list(WINDOWS)).reset_index()
    for w in WINDOWS:
        ad[f"{w}: log2 repeats/changes"] = log_ratio(ad[(w, "repeats")], ad[(w, "changes")])
    ad.columns = [c if isinstance(c, str) else (c[0] if not c[1] else f"{c[0]} {c[1]}") for c in ad.columns]
    ad.to_csv(OUT / "q92_adaptation.csv", index=False)
    for day, g in ad.groupby("day"):
        w_ = g.pivot(index="mouse_id", columns="group")
        for w in WINDOWS:
            col = f"{w}: log2 repeats/changes"
            for grp in GROUPS:
                if (col, grp) in w_ and w_[(col, grp)].notna().sum() >= 3:
                    tests.append({"kind": f"adaptation, {day}", "effect": f"{grp} {col}",
                                  **q81.summary(w_[(col, grp)])})
            for tagged in TAGGED:
                for other in ("VIS FS", "VIS RS"):
                    if (col, tagged) in w_ and (col, other) in w_:
                        diff = (w_[(col, tagged)] - w_[(col, other)]).dropna()
                        if len(diff) >= 3:
                            tests.append({"kind": f"adaptation, {day}", "effect": f"{tagged} minus {other}, {col}",
                                          **q81.summary(diff)})
    tests += checks(pm)
    t = pd.DataFrame(tests)
    t.to_csv(OUT / "q92_tests.csv", index=False)
    pd.set_option("display.width", 220)
    print(t.to_string(index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
