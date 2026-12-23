#!/usr/bin/env python
"""Does the response to an image change differ between detected and missed changes, and from what latency?

Slide 2 and result 10: the state before a change predicts whether the mouse detects it (Vip minus Sst higher
before hits). The question here is whether the response to the change differs as well, beyond that state, and
when the difference starts. A difference within the first visual responses (about 40-70 ms after onset, results 20
and 23) would mean that detection depends on how strongly the change drives the circuit from the start; a
difference that starts only later would mean the early response is the same and the outcome is settled downstream.

Changes on engaged trials (trial_engaged), not auto-rewarded, with ordinary repeats two slots either side,
contiguous 0.75 s slots (as in common.event_masks) and no lick or reward in the slot before:
  misses  trial_miss, and no lick or reward in the change slot or the next one
  hits    trial_hit, and the first lick at least LICK_MIN s after onset (lick times from behavior_events.csv), so
          the window analyzed, up to WIN_END s, ends well before licking (tongue and jaw movement precede the
          first lick contact by tens of milliseconds)
Equivalent-time sampling as in q24 (causal estimate from dF/F, TAU; 10 ms bins). Sessions need at least MIN_EACH
hits and misses; session curves are averaged within mouse. Reported per type:
  state      hit minus miss over [-0.3, 0) s, the level before onset
  response   hit minus miss after subtracting each curve's own level before onset, averaged over the early
             window [0.03, 0.1) s and the later window [0.1, WIN_END) s; and per 20 ms
  latency    q27.diff_latency on the per-mouse response difference, when it rises
and, per mouse, the mean time in session and running speed of each set. The second argument "late" keeps only
changes at least LATE_MIN minutes into the task, past the drift of Sst's dF/F scale (result 12), because misses
come later in the session than hits.

Outputs: vip_sst/followup/output/q28_hit_miss_tau<TAU>_<group>[_late].csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q28_hit_miss_timing.py [TAU] [familiar|novel] [late]
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
sys.path.insert(0, str(HERE))
from common import AFTER, BEFORE, CYCLE, DERIVED, FLASHES, across_mice  # noqa: E402
import q1_gratings as q1  # noqa: E402
import q24_latency as q24  # noqa: E402
from q26_skip_timing import CENTERS  # noqa: E402
from q27_change_timing import diff_latency  # noqa: E402

OUT = HERE / "output"
LICK_MIN, WIN_END, MIN_EACH, LATE_MIN = 0.4, 0.25, 8, 20.0
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def shift(x: np.ndarray, k: int, fill) -> np.ndarray:
    """Value at slot i + k (fill where that slot does not exist)."""
    out = np.full(len(x), fill, dtype=x.dtype)
    if k > 0:
        out[:-k] = x[k:]
    elif k < 0:
        out[-k:] = x[:k]
    else:
        out[:] = x
    return out


def change_sets(s: pd.DataFrame, licks: np.ndarray, lick_min: float = LICK_MIN) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Masks of clean hits (first lick at least lick_min s after onset) and misses in one session (slot order), and
    each slot's first-lick latency."""
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    quiet = ~om & ~ch
    nolick = ((s["n_licks"] == 0) & ~s["reward"].astype(bool)).to_numpy()
    contiguous = np.abs(s["gap_before"].to_numpy(float) - CYCLE) < 0.05
    cont = np.all([shift(contiguous, k, False) for k in range(-BEFORE + 1, AFTER + 1)], axis=0)
    nbr = np.all([shift(quiet, k, False) for k in (-2, -1, 1, 2)], axis=0)
    engaged = (s["trial_engaged"] == True).to_numpy() & ~(s["trial_auto_rewarded"] == True).to_numpy()  # noqa: E712
    base = ch & nbr & cont & shift(nolick, -1, False) & engaged
    on = s["start_time"].to_numpy(float)
    lat = np.full(len(on), np.inf)
    i = np.searchsorted(licks, on, side="left")
    ok = i < len(licks)
    lat[ok] = licks[i[ok]] - on[ok]
    miss = base & (s["trial_miss"] == True).to_numpy() & nolick & shift(nolick, 1, False)  # noqa: E712
    hit = base & (s["trial_hit"] == True).to_numpy() & (lat >= lick_min)  # noqa: E712
    return hit, miss, lat


def main() -> None:
    tau = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
    group = sys.argv[2] if len(sys.argv) > 2 else "familiar"
    late = "late" in sys.argv[3:]
    labels = q24.FAMILIAR if group == "familiar" else {"B1"}
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows, info = [], []
    n_fast = n_hit_all = 0
    for sid, s in fl.groupby("session_id", sort=False):
        if lab.get(sid) not in labels:
            continue
        s = s.sort_values("slot").reset_index(drop=True)
        ev = pd.read_csv(DERIVED / "condensed" / sid / "behavior_events.csv")
        licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
        hit, miss, lat = change_sets(s, licks)
        if late:
            keep = s["time_in_session"].to_numpy(float) >= LATE_MIN * 60
            hit, miss = hit & keep, miss & keep
        hit_any = (hit | (s["trial_hit"] == True).to_numpy()) & s["is_change"].to_numpy(bool)  # noqa: E712
        n_hit_all += int(hit_any.sum())
        n_fast += int((hit_any & (lat < LICK_MIN)).sum())
        if hit.sum() < MIN_EACH or miss.sum() < MIN_EACH:
            continue
        on = s["start_time"].to_numpy(float)
        mouse = str(s["subject_id"].iloc[0])
        for kind, m in (("hit", hit), ("miss", miss)):
            cur = q24.session_curves(sid, on[m], neurons, tau)
            info.append({"session_id": sid, "mouse": mouse, "kind": kind, "n": int(m.sum()),
                         "minutes": s["time_in_session"].to_numpy(float)[m].mean() / 60,
                         "run_speed": s["run_speed"].to_numpy(float)[m].mean(),
                         "first_lick": np.median(lat[m]) if kind == "hit" else np.nan})
            for ty in q24.TYPES:
                rows.append({"session_id": sid, "mouse": mouse, "subclass": ty, "kind": kind,
                             **dict(zip(CENTERS.round(3), cur[ty]))})
    d = pd.DataFrame(rows)
    suffix = f"tau{tau:g}_{group}{'_late' if late else ''}"
    d.to_csv(OUT / f"q28_hit_miss_{suffix}.csv", index=False)
    I = pd.DataFrame(info)
    cols = [c for c in d.columns if isinstance(c, float)]
    t = np.array(cols)
    w = d.groupby(["subclass", "kind", "mouse"])[cols].mean()
    pd.set_option("display.width", 250)
    print(f"tau {tau}; {group}{' (late)' if late else ''}; sessions {d.session_id.nunique()}; mice {I.mouse.nunique()}; "
          f"hits {I[I.kind == 'hit'].n.sum()}, misses {I[I.kind == 'miss'].n.sum()}; "
          f"hits dropped for a first lick under {LICK_MIN} s: {n_fast} of {n_hit_all}")
    per = I.groupby(["mouse", "kind"])[["minutes", "run_speed", "first_lick"]].mean().unstack("kind")
    for c in ("minutes", "run_speed"):
        a = across_mice((per[(c, "hit")] - per[(c, "miss")]).dropna())
        print(f"{c}: hits {per[(c, 'hit')].mean():.2f}, misses {per[(c, 'miss')].mean():.2f}; "
              f"hit minus miss {a['mean']:+.2f} ({a['n_pos']}/{a['n_mice']}, p = {a['p']:.3f})")
    print(f"median first lick of the hits kept: {per[('first_lick', 'hit')].mean() * 1000:.0f} ms")
    pre = (t >= -0.3) & (t < 0)
    early = (t >= 0.03) & (t < 0.1)
    later = (t >= 0.1) & (t < WIN_END)
    show = [c for c in cols if -0.1 <= c < WIN_END + 0.05][::2]
    sel = [cols.index(c) for c in show]
    for ty in q24.TYPES:
        h, m = w.loc[(ty, "hit")], w.loc[(ty, "miss")]
        state = h.loc[:, pre].mean(axis=1) - m.loc[:, pre].mean(axis=1)
        resp = (h.sub(h.loc[:, pre].mean(axis=1), axis=0) - m.sub(m.loc[:, pre].mean(axis=1), axis=0))
        out = [f"\n{ty} (x1e3): state before onset {across_mice(state)['mean'] * 1e3:+.1f} "
               f"({across_mice(state)['n_pos']}/{len(state)}, p = {across_mice(state)['p']:.3f})"]
        for name, win in (("response 30-100 ms", early), (f"response 100-{WIN_END * 1000:.0f} ms", later)):
            a = across_mice(resp.loc[:, win].mean(axis=1))
            out.append(f"{name} {a['mean'] * 1e3:+.1f} ({a['n_pos']}/{a['n_mice']}, p = {a['p']:.3f})")
        print(" | ".join(out))
        print(pd.DataFrame([resp.mean().to_numpy()[sel] * 1e3, (resp > 0).sum().to_numpy()[sel]],
                           index=["response diff", "n_pos"], columns=[f"{c * 1000:.0f}" for c in show]).round(1).to_string())
        lat = pd.DataFrame([diff_latency(r.to_numpy(float)) for _, r in resp.iterrows()])
        print(f"latency of the response difference (mean over mice): t25 {lat.t25.mean() * 1000:.0f} ms, "
              f"t50 {lat.t50.mean() * 1000:.0f} ms, peak {lat.t_peak.mean() * 1000:.0f} ms (meaningful only if it rises)")


if __name__ == "__main__":
    main()
