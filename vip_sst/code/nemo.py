#!/usr/bin/env python
"""Does NEMO anticipate the next image the way Vip does?

Vip activity ramps up during the 0.5 s gray gap before an expected image (familiar images; the ramp drops for new
images and returns). This script asks whether NEMO, run with its public simulator and the parameters of its
sequence-memory demo, produces such a ramp, with or without a clock input during the gap. To our knowledge NEMO's
papers do not address this task; the mapping of the task onto the model below is ours. NEMO has no general rule
for when an area is released from inhibition (that follows from a schedule or from wiring between areas, chosen
for each model), so a ramp of a disinhibitory population would have to be designed. What is tested here is
whether anticipation emerges from NEMO's learning rule, in the excitatory assemblies of the visual area.

Model (NEMO's public simulator by Max Dabagia, github.com/mdabagia/nemo, imported unchanged). A V1-like area of
1000 neurons with random recurrent connections (p = 0.4), of which k = 30 fire per step (k-cap); a synapse grows by
1 + beta (beta 0.1) when its target fires one step after its source; incoming weights are renormalized once per
0.75 s slot (our choice; the demo renormalizes after each presentation of its sequence; the simulator normalizes
each input pathway and the recurrent weights separately). Time step: each slot is 37 steps of about 20 ms, the
duration NEMO's authors suggest for a step ("think of each step as 20 ms", arXiv:2108.02189): the image for steps
0-11, gray for 12-36. The
16 images (8 familiar, set A; 8 new, set B) and the gray screen are disjoint sets of 30 input neurons. The task
stream has 1000 training slots (A), 1500 familiar slots (A) and 1500 new-image slots (B); images change on about
5.7% of slots and are skipped on about 1.9% of familiar and new-image slots. A readout area reads V1's previous step.
  Sst and Vip. NEMO does not model local interneurons explicitly (their effect is the k-cap). Its explicit
  inhibition acts on whole areas (in some papers also on the fibers between them) and is all-or-none: an
  inhibited area is silent (and here does not learn). In the
  version with long-range interneurons (Dabagia, Papadimitriou & Vempala, arXiv:2306.03812) an inhibitory
  population outside the area silences it, and a disinhibitory population suppresses that one. Reading Vip as the
  disinhibitory population follows the argument NEMO cites (PNAS 2020 argues the plausibility of inhibit and
  disinhibit in terms of VIP cells via arXiv:1611.03698, whose published version, eNeuro 2020, has VIP cells
  inhibit the PV+ and SOM+ cells that inhibit pyramidal cells); reading Sst as the inhibitory one is our choice.
  Both are assumptions, since Vip and Sst are local interneurons.
  In this simulator an area is inhibited by an explicit call, so when that happens is a schedule we choose
  (NEMO's website lists the "inhibition schedule of brain areas" among "the choices available to the designer").
  The Vip-like signal is therefore not taken from the schedule but read from the assemblies (a population driven
  by anticipating neurons would ramp). The schedules are: none;
  "change", a reset at every input change (image onset and offset; the main one); "clock", a reset at every expected
  image onset; "image_gate", open only while an image is on; "clock_gate", open only at expected image times; and
  "offset", a reset only at image offset (used to show why V1 must be cleared at image onset).
  The Vip-like signal. k-cap fixes how many neurons fire, so an area cannot ramp in rate. What can rise before an
  image is how much of that image's assembly is already active: the overlap of the area's active neurons at each
  step with the assembly it shows at the end of the next image (step 11 of the next slot). ramp = mean over the last
  6 gap steps (31-36, the last 0.12 s) minus mid-gap (19-24). Gaps before an image change (to an image no clock can
  predict) give the generic part; the image-specific part is the difference.
  The clock. NEMO's sequence memory is formed from a distinct input at each step, which a constant gray screen
  does not give, so nine clocks (plus an empty control) were supplied as a second input to V1 (or only to the
  readout area): A, external time cells, either restarted at each image offset ("trig") or a rhythm locked to the
  slot ("loop"), with distinct or slowly drifting states; B, NEMO's own sequence memory, trained on the time-cell
  sequence and then replaying it from an external cue at each image offset, as a chain (B1) or a loop (B2, also
  with drifting states, B2_loop_drift); C, the simulator's finite-state machine (FSMNetwork, whose arc area carries
  a firing-dependent bias, RefractedArea, which the finite-state-machine section of arXiv:2306.03812 does not
  describe; arXiv:2110.03171 uses a similar negative bias in its MNIST experiments. The machine makes one transition per
  V1 step, where the published construction alternates two areas and takes two), taught every transition, as a
  counter that an image resets and gray advances (C1 stops at the expected onset, C2 counts modulo the slot).
  "none" keeps the second input empty.

Runs (3 seeds each; seeds fix the network, the task stream and the noise):
  stimulus_only   the stimulus is V1's only input (no clock): 5 schedules x 0 or 20% input noise (30 runs).
  clock           the clock grid, 198 runs: 10 clocks x schedules change and clock x noise into V1; 9 clocks x noise
                  into the readout only; beta 0.03 and 0.01 for A_trig_drift and A_loop_drift (V1 and readout).
  weak_clock      clock->V1 weights scaled by 0.3 or 0.1 (a 3-10x weaker clock throughout), or a larger time-cell
                  pool (3000, 10000), which weakens the clock only before learning (weights are normalized per
                  input pathway).
  no_gray         no gray input: only the clock and V1's recurrence drive the gap.
  no_onset_reset  schedule "offset": V1 is not cleared at image onset.
  clock_gate      V1 open only at expected image times, with rhythmic clocks (what happens at skipped images).
  sequence        NEMO's own positive control: a 25-item sequence of distinct inputs is memorized (10 presentations)
                  and replayed from a cue of the first item, also with up to 80% of the cue replaced (1.0 = random
                  cue, the chance control). Models: a single area and NEMO's scaffold.

Outputs (vip_sst/results/):
  nemo_runs.csv     one row per run and measure (long format; sequence-check values are rows too).
  nemo_gap.csv      overlap with the upcoming image's assembly per step of the slot, mean and range over seeds, per
                    condition, area (v1 / readout) and kind (steady: before the same image; prechange: before a
                    change; skip: the skipped slot, against the image after the skip). t_s = seconds from the slot's
                    image onset; t_next_s = seconds relative to the next onset (negative before it).
  nemo_summary.csv  summary statistics per condition, one row each (the report's numbers are among them or follow
                    from nemo_runs.csv and nemo_gap.csv).

NEMO's code is not copied here. Clone it into a folder named external next to the repository (or point
NEMO_EXTERNAL at the folder holding it). From the repository root:
  git clone https://github.com/mdabagia/nemo ../external/dabagia-nemo && git -C ../external/dabagia-nemo checkout cd263cf
(MIT license, (c) 2024 Max Dabagia). brain.py is imported unchanged; its module-level random generator is set per run.

Usage: python vip_sst/code/nemo.py            (all runs; NEMO_WORKERS processes, default half the logical CPUs.
                                              The runs are memory-bound: about 2 h on a 16-core desktop)
       python vip_sst/code/nemo.py --summary  (rebuild nemo_summary.csv from nemo_runs.csv)
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")             # one thread per process; runs are spread over processes

import importlib.util  # noqa: E402
import sys  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from multiprocessing import Pool  # noqa: E402
from pathlib import Path  # noqa: E402
from typing import NamedTuple  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

EXTERNAL = Path(os.environ.get("NEMO_EXTERNAL", common.REPO.parent / "external"))
sys.dont_write_bytecode = True                 # leave the clone untouched
_spec = importlib.util.spec_from_file_location("nemo_brain", EXTERNAL / "dabagia-nemo" / "brain.py")
seq = importlib.util.module_from_spec(_spec)   # NEMO's simulator (RecurrentArea, ScaffoldNetwork, FSMNetwork)
_spec.loader.exec_module(seq)

# --------------------------------------------------------------------------------------------------- parameters
N, K, DENSITY, BETA = 1000, 30, 0.4, 0.1       # the sequence cell of NEMO's demo notebook
SEEDS, NOISE = [1, 2, 3], [0.0, 0.2]
WORKERS = int(os.environ.get("NEMO_WORKERS", max(1, (os.cpu_count() or 2) // 2)))
T, ON, N_IMG = 37, 12, 8                       # steps per slot; image on steps 0-11; images per set
STEP_S = common.CYCLE / T                      # seconds per step (~20 ms)
GRAY = 2 * N_IMG                               # stimulus 16 is gray; 0-7 are set A, 8-15 set B
STIM = np.arange((2 * N_IMG + 1) * K).reshape(-1, K)
P_CHANGE, P_OMIT = 0.055, 0.0225
PHASES = [("train", 1000, 0, 0.0), ("familiar", 1500, 0, P_OMIT), ("novel", 1500, 1, P_OMIT)]
MID, LATE = slice(19, 25), slice(31, 37)       # mid-gap and the last 6 gap steps
SCHEDULES = ["none", "change", "clock", "image_gate", "clock_gate"]
SEQ_LEN, N_PRES, CUE_NOISE, N_CUE_REP = 25, 10, [0.0, 0.2, 0.4, 0.6, 0.8, 1.0], 20
EMPTY = np.zeros(0, int)

N_CLK = 1000           # time-cell pool, as large as the stimulus pool, so a clock state starts as strong as an image
DRIFT = 3              # drifting states: 3 of 30 cells replaced per step
L_TRIG = 2 * T         # offset-triggered time cells: enough states to run through a skipped slot
CHAIN_LEN = T - ON     # B1 chain: the 25 gap states
CLOCKS = {             # name: (source, timing, state geometry)
    "none": ("none", None, None),
    "A_trig_distinct": ("ext", "trig", "distinct"), "A_trig_drift": ("ext", "trig", "drift"),
    "A_loop_distinct": ("ext", "loop", "distinct"), "A_loop_drift": ("ext", "loop", "drift"),
    "B1_chain": ("area", "chain", "distinct"), "B2_loop": ("area", "loop", "distinct"),
    "B2_loop_drift": ("area", "loop", "drift"),
    "C1_counter": ("fsm", "chain", None), "C2_counter": ("fsm", "loop", None),
}
B_PRES = 10            # B: presentations of the clock sequence (demo protocol)
# C: the simulator's FSMNetwork with the demo's cap, density, plasticity and number of presentations. The state and
# arc areas are sized for this counter (the demo uses 500 and 5000 neurons): the arc area holds exactly one
# assembly per transition (with spare arc neurons the counter loses its count).
FSM_CAP, FSM_DENSITY, FSM_BETA, FSM_SYM_N, FSM_STATE_N, FSM_PRES = 70, 0.2, 0.1, 1000, 2700, 15
FSM_SYM = {"image": np.arange(FSM_CAP), "gray": np.arange(FSM_CAP, 2 * FSM_CAP)}
FSM_NQ = {"chain": CHAIN_LEN + 2, "loop": T}   # chain: q0 (image), q1..q25 (gap), q_end; loop: q0..q36
FSM_ARC_N = {k: 2 * v * FSM_CAP for k, v in FSM_NQ.items()}


class Run(NamedTuple):
    family: str
    clock: str | None          # None: no clock input at all, the stimulus is V1's only input
    route: str = "v1"          # v1: the clock is V1's second input; readout: only the readout area gets it
    schedule: str = "change"
    noise: float = 0.0
    seed: int = 1
    beta: float = BETA
    gain: float = 1.0          # scale on the clock->V1 weights
    pool: int = N_CLK          # time-cell pool size (A clocks)
    gray: bool = True          # gray screen as an input


def grid() -> list[Run]:
    runs = [Run("stimulus_only", None, "v1", s, nz, sd) for s in SCHEDULES for nz in NOISE for sd in SEEDS]
    runs += [Run("clock", c, "v1", s, nz, sd) for c in CLOCKS for s in ("change", "clock") for nz in NOISE
             for sd in SEEDS]
    runs += [Run("clock", c, "readout", "change", nz, sd) for c in CLOCKS if c != "none" for nz in NOISE
             for sd in SEEDS]
    runs += [Run("clock", c, r, "change", 0.0, sd, b) for c in ("A_trig_drift", "A_loop_drift")
             for r in ("v1", "readout") for b in (0.03, 0.01) for sd in SEEDS]
    checks = {   # family: (clock, schedule, gain, pool, gray)
        "weak_clock": [("A_trig_drift", "change", 0.3, 1000, True), ("A_trig_drift", "change", 0.1, 1000, True),
                       ("A_trig_drift", "change", 1.0, 3000, True), ("A_trig_drift", "change", 1.0, 10000, True),
                       ("A_loop_drift", "change", 0.3, 1000, True), ("A_loop_drift", "change", 0.1, 1000, True),
                       ("A_trig_distinct", "change", 0.3, 1000, True), ("B1_chain", "change", 0.3, 1000, True),
                       ("B1_chain", "change", 0.1, 1000, True), ("C2_counter", "change", 0.3, 1000, True)],
        "no_gray": [("none", "change", 1.0, 1000, False), ("A_trig_drift", "change", 1.0, 1000, False),
                    ("A_trig_drift", "change", 0.3, 1000, False), ("A_loop_drift", "change", 1.0, 1000, False),
                    ("B1_chain", "change", 1.0, 1000, False), ("A_trig_drift", "offset", 1.0, 1000, False),
                    ("A_trig_drift", "offset", 0.3, 1000, False)],
        "no_onset_reset": [(c, "offset", g, 1000, True) for c, g in [
            ("none", 1.0), ("A_trig_drift", 1.0), ("A_trig_drift", 0.3), ("A_trig_distinct", 1.0),
            ("A_loop_drift", 1.0), ("A_loop_drift", 0.3), ("B1_chain", 1.0), ("B1_chain", 0.3), ("C2_counter", 1.0)]],
        "clock_gate": [(c, "clock_gate", 1.0, 1000, True) for c in
                       ("none", "A_loop_distinct", "A_loop_drift", "B2_loop", "C2_counter")],
    }
    runs += [Run(fam, c, "v1", s, 0.0, sd, BETA, g, p, gr) for fam, specs in checks.items()
             for c, s, g, p, gr in specs for sd in SEEDS]
    return runs


# --------------------------------------------------------------------------------------------- task and network
def perturb(idx, frac, rng, pool=N):
    """Replace a fraction of an input set's neurons by random input neurons (input noise)."""
    if frac == 0:
        return idx
    idx = idx.copy()
    m = int(round(frac * len(idx)))
    idx[rng.choice(len(idx), m, replace=False)] = rng.choice(pool, m)
    return idx


def make_stream(rng) -> list[tuple]:
    """(phase, image, change, skipped) per slot. A change never follows a skip; a skip is never on or right after a
    change or another skip (as in the Allen task). A skipped slot carries the image that was expected."""
    rows = []
    for phase, n, img_set, p_omit in PHASES:
        images = list(range(img_set * N_IMG, (img_set + 1) * N_IMG))
        cur, prev_change, prev_omit = int(rng.choice(images)), True, False
        for i in range(n):
            change = i == 0 or (not prev_omit and rng.random() < P_CHANGE)
            if change and i > 0:
                cur = int(rng.choice([x for x in images if x != cur]))
            omit = (not change) and (not prev_change) and (not prev_omit) and rng.random() < p_omit
            rows.append((phase, cur, change, omit))
            prev_change, prev_omit = change, omit
    return rows


def gate(schedule, t, shown, new_item):
    """(open, reset) of V1 at step t. Closed: inhibited (silent, no plasticity). Reset: inhibited for an instant
    before this step, which clears the previous step's activity."""
    return {"none": (True, False), "change": (True, new_item), "clock": (True, t == 0),
            "image_gate": (shown, False), "clock_gate": (t < ON, False),
            "offset": (True, new_item and not shown)}[schedule]


def clock_states(geometry, n, rng, pool):
    """n clock states of K input neurons: independent random subsets ("distinct"), or a window sliding by DRIFT
    over a random ordering of the pool ("drift"; circular for a loop of T states)."""
    if geometry == "distinct":
        return [np.sort(rng.choice(pool, K, replace=False)) for _ in range(n)]
    m = n * DRIFT if n == T else (n - 1) * DRIFT + K
    order = rng.choice(pool, m, replace=False)
    return [order[(j * DRIFT + np.arange(K)) % m] for j in range(n)]


def train_clock_area(timing, states, noise, crng, beta, pool):
    """B: an area memorizes the time-cell sequence as in NEMO's demo (input-driven presentations, normalized after
    each; a chain is inhibited before each presentation, a loop is presented continuously so its wrap is learned).
    Returns the area and its assembly for each state in the last presentation."""
    ca = seq.RecurrentArea(pool, N, K, DENSITY, beta)
    ca.normalize()
    ref = {}
    for _ in range(B_PRES):
        if timing == "chain":
            ca.inhibit()
        for j, s in enumerate(states):
            ca.forward(perturb(s, noise, crng, pool))
            ref[j] = np.array(ca.read(), int)
        ca.normalize()
    ca.inhibit()
    return ca, ref


def fsm_next(timing, q, symbol):
    """Counter transition: an image resets to q0; gray advances (chain: stops at q_end; loop: modulo T)."""
    if symbol == "image":
        return 0
    return (q + 1) % T if timing == "loop" else min(q + 1, CHAIN_LEN + 1)


def train_counter(timing):
    """C: NEMO's FSMNetwork trained as in the demo, every valid transition presented FSM_PRES times."""
    nq = FSM_NQ[timing]
    fsm = seq.FSMNetwork(FSM_SYM_N, FSM_STATE_N, FSM_ARC_N[timing], FSM_CAP, FSM_DENSITY, FSM_BETA)
    states = np.arange(nq * FSM_CAP).reshape(nq, FSM_CAP)
    trans = [(q, s, fsm_next(timing, q, s)) for s in ("image", "gray") for q in range(nq)]
    for _ in range(FSM_PRES):
        for q, s, q2 in trans:
            fsm.train(FSM_SYM[s], states[q], states[q2])
    fsm.inhibit()
    fsm.state_area.fire(states[0], update=False)
    return fsm, states


def simulate(r: Run) -> dict:
    """Run the task once; returns the stream and every step's active neurons in V1 (W1), the readout (WR) and the
    clock area or counter (WC), plus what the clock should be doing (SO, QE) and the learned clock->V1 links."""
    src, timing, geom = CLOCKS[r.clock] if r.clock else ("none", None, None)
    seq.rng = np.random.default_rng(r.seed)
    rng = np.random.default_rng(10_000 + r.seed)       # task stream and stimulus noise
    rows = make_stream(rng)
    crng = np.random.default_rng(30_000 + r.seed)      # clock states and clock noise
    n_states = T if timing == "loop" else (L_TRIG if timing == "trig" else CHAIN_LEN)
    states = clock_states(geom, n_states, crng, r.pool) if src in ("ext", "area") else None
    inputs = [N] if r.clock is None else [N, {"none": r.pool, "ext": r.pool, "area": N, "fsm": FSM_STATE_N}[src]]
    v1 = seq.RecurrentArea(inputs, N, K, DENSITY, r.beta)     # V1: stimulus (+ clock) + recurrence
    ro = seq.RecurrentArea(inputs, N, K, DENSITY, r.beta)     # readout: V1's previous step (+ clock) + recurrence
    v1.normalize()
    ro.normalize()
    if r.gain != 1.0:
        v1.input_weights[1] *= r.gain
    ca = fsm = None
    clock_ref = {}
    if src == "area":
        ca, clock_ref = train_clock_area(timing, states, r.noise, crng, r.beta, r.pool)
    if src == "fsm":
        fsm, fsm_states = train_counter(timing)
        clock_ref = dict(enumerate(fsm_states))
    nC = len(rows)
    W1, WR = np.full((nC, T, K), -1, np.int16), np.full((nC, T, K), -1, np.int16)
    WC = np.full((nC, T, FSM_CAP if src == "fsm" else K), -1, np.int16)
    SO = np.full((nC, T), -1, np.int16)                # steps since the last image offset
    QE = np.full((nC, T), -1, np.int16)                # the state a perfect counter would be in
    link, last_shown = {}, None
    prev, since_off, q_exp = None, None, 0
    for c, (phase, img, _, omit) in enumerate(rows):
        for t in range(T):
            shown = t < ON and not omit
            item = img if shown else GRAY
            is_open, reset = gate(r.schedule, t, shown, item != prev)
            prev = item
            offset = t == ON and not omit
            since_off = 0 if offset else (None if since_off is None else since_off + 1)
            SO[c, t] = -1 if since_off is None else since_off
            if src == "ext":                           # time cells
                j = since_off if timing == "trig" else (t - ON) % T
                clk = EMPTY if j is None else perturb(states[j], r.noise, crng, r.pool)
            elif src == "area":                        # memorized sequence, replayed with plasticity off
                clk = np.array(ca.read(), int)         # the clock area's previous step
                if timing == "chain":
                    if since_off == 0:
                        ca.inhibit()
                        ca.forward(perturb(states[0], r.noise, crng, r.pool), update=False)   # cued at offset
                    elif since_off is not None and since_off < CHAIN_LEN:
                        ca.step(update=False)
                    elif since_off == CHAIN_LEN:
                        ca.inhibit()                   # the chain ends at the expected onset
                elif offset:
                    ca.inhibit()
                    ca.forward(perturb(states[0], r.noise, crng, r.pool), update=False)       # re-cued
                elif since_off is not None:
                    ca.step(update=False)              # the loop keeps cycling, skips included
                a = np.array(ca.read(), int)
                WC[c, t, :len(a)] = a
            elif src == "fsm":                         # counter
                clk = np.array(fsm.read(), int)        # the counter's previous state
                symbol = "image" if shown else "gray"
                fsm.forward(perturb(FSM_SYM[symbol], r.noise, crng, FSM_SYM_N), update=False)
                q_exp = fsm_next(timing, q_exp, symbol)
                QE[c, t] = q_exp
                a = np.array(fsm.read(), int)
                WC[c, t, :len(a)] = a
            else:
                clk = EMPTY
            if not is_open or reset:
                v1.inhibit()
                ro.inhibit()
            if not is_open:
                continue
            r_in = v1.read()
            stim = perturb(STIM[item], r.noise, rng) if (r.gray or item != GRAY) else EMPTY
            if r.clock is None:
                v1.forward([stim])
                ro.forward([r_in])
            else:
                v1.forward([stim, clk if r.route == "v1" else EMPTY])
                ro.forward([r_in, clk if r.route == "readout" else EMPTY])
            a, b = v1.read(), ro.read()
            W1[c, t, :len(a)] = a
            WR[c, t, :len(b)] = b
        v1.normalize()                                 # once per slot
        ro.normalize()
        if r.gain != 1.0:
            v1.input_weights[1] *= r.gain
        if phase == "familiar" and not omit:
            last_shown = c
        if src == "ext" and r.route == "v1" and phase == "familiar" and (c + 1 == nC or rows[c + 1][0] != phase):
            link = clock_links(v1, states, W1[last_shown, ON - 1])
    return dict(rows=rows, W1=W1, WR=WR, WC=WC, SO=SO, QE=QE, clock_ref=clock_ref, link=link)


def clock_links(v1, states, assembly) -> dict:
    """Learned clock->V1 input to an image assembly at the end of the familiar phase: from the clock state of the
    last gap step (index T-1-ON for both the trig and the loop clocks), from the state at image onset (T-ON), and,
    for comparison, from the last gap state to the neurons outside the assembly."""
    w = v1.input_weights[1]
    asm = assembly[assembly >= 0]
    other = np.setdiff1d(np.arange(N), asm)
    last, onset = w[states[T - 1 - ON]].sum(0), w[states[T - ON]].sum(0)
    return {"clock_link_last_gap_state": float(last[asm].mean()), "clock_link_onset_state": float(onset[asm].mean()),
            "clock_link_last_gap_to_other": float(last[other].mean())}


# ----------------------------------------------------------------------------------------------------- measures
def dense(Wc):
    X = np.zeros((len(Wc), N + 1), np.float32)
    X[np.arange(len(Wc))[:, None], Wc] = 1.0          # -1 (silent) lands in the extra column
    return X[:, :N]


def nanmean(a, axis=None):
    with warnings.catch_warnings():                    # silent (gated) steps give all-NaN columns
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(np.asarray(a, float), axis=axis)


def ramp(a):
    return float(nanmean(a[:, LATE]) - nanmean(a[:, MID]))


def area_measures(rows, W) -> tuple[dict, dict]:
    """Measures for one area over the familiar phase. Cycles are classified by the next slot: steady (the same image
    follows), prechange (a change follows) or skip (this slot was skipped; the expected image follows).
      ant           per step, overlap with the assembly the area shows at step 11 of the next slot
      spec_ref      overlap with the upcoming image's latest reference assembly (step 11 of its last shown slot)
                    minus the mean over the other images' references
      time code     gap_consecutive_overlap (step to step), gap_settle_step (first gray step from which activity no
                    longer changes), gap_distinct_neurons, gap_reproducibility (same step, consecutive repeats of
                    an image), gap_step_decoding (gap step decoded from the area; chance 1/25)
      assemblies    image_reproducibility, image_asm_pairwise_overlap (between the 8 familiar images' references at
                    the end of the phase; 1 = merged), assembly_run_to_run (an image's assembly at the end of one run
                    of it against the next run)."""
    refs, final = {}, {}
    curves, ref_up, ref_oth = defaultdict(list), defaultdict(list), defaultdict(list)
    cons, settle, union, repro, steady = [], [], [], [], []
    for c, (phase, img, change, omit) in enumerate(rows):
        X = dense(W[c])
        nxt = rows[c + 1] if c + 1 < len(rows) else None
        if phase == "familiar" and nxt is not None and nxt[0] == phase and not nxt[3]:
            kind = "skip" if omit else ("prechange" if nxt[2] else "steady")
            curves[kind].append(X @ dense(W[c + 1])[ON - 1] / K)
            cur = [i for i in range(N_IMG) if i in refs]
            if kind != "prechange":
                O = X @ np.stack([refs[i] for i in cur]).T / K
                e = cur.index(img)
                ref_up[kind].append(O[:, e])
                ref_oth[kind].append((O.sum(1) - O[:, e]) / (len(cur) - 1))
            if kind == "steady":
                steady.append(c)
                active = X.sum(1) > 0
                cc = np.full(T, np.nan)
                both = active[1:] & active[:-1]
                cc[1:][both] = (X[1:] * X[:-1]).sum(1)[both] / K
                cons.append(cc)
                gap = cc[ON:]
                moving = np.flatnonzero(gap[1:] < 1)
                settle.append(np.nan if np.isnan(gap[1:]).all() else (moving[-1] + 2 if len(moving) else 1))
                union.append(X[ON:].max(0).sum() if active[ON:].any() else np.nan)
                if rows[c - 1][1] == img and not rows[c - 1][3]:
                    P = dense(W[c - 1])
                    rp = np.full(T, np.nan)
                    b2 = active & (P.sum(1) > 0)
                    rp[b2] = (X * P).sum(1)[b2] / K
                    repro.append(rp)
        if not omit:
            refs[img] = X[ON - 1].copy()
        if nxt is None or nxt[0] != phase:
            final[phase] = dict(refs)
    sc, cv = {}, {}
    a, g, s = (np.stack(curves[k]) for k in ("steady", "prechange", "skip"))
    cv["steady"], cv["prechange"], cv["skip"] = a.mean(0), g.mean(0), s.mean(0)
    sc["ramp"], sc["late"], sc["mid"] = ramp(a), float(nanmean(a[:, LATE])), float(nanmean(a[:, MID]))
    sc["ramp_generic"] = ramp(g)
    sc["ramp_specific"] = sc["ramp"] - sc["ramp_generic"]
    sc["late_specific"] = sc["late"] - float(nanmean(g[:, LATE]))
    sc["late_max_step"] = float(np.abs(np.diff(cv["steady"][LATE.start - 1:LATE.stop])).max())
    sc["ramp_spec_ref"] = ramp(np.stack(ref_up["steady"]) - np.stack(ref_oth["steady"]))
    sc["skip_recall"] = float(s[:, :ON].mean())       # the expected image's assembly during the skipped image
    sc["skip_recall_rise"] = float(s[:, :ON].mean() - a[:, MID].mean())
    sc["skip_spec_ref"] = float((np.stack(ref_up["skip"]) - np.stack(ref_oth["skip"]))[:, :ON].mean())
    sc["postskip_ramp"] = ramp(s)                      # ramp before the image after a skip
    cons = np.array(cons)
    sc["gap_consecutive_overlap"] = float(nanmean(cons[:, ON + 1:]))
    sc["gap_settle_step"] = float(nanmean(settle))
    sc["gap_distinct_neurons"] = float(nanmean(union))
    if repro:
        repro = np.array(repro)
        sc["gap_reproducibility"] = float(nanmean(repro[:, ON + 1:]))
        sc["image_reproducibility"] = float(nanmean(repro[:, ON - 1]))
    A = [v for i, v in final["familiar"].items() if i < N_IMG]
    sc["image_asm_pairwise_overlap"] = float(np.mean([x @ y / K for i, x in enumerate(A) for y in A[i + 1:]]))
    G = np.stack([dense(W[c])[ON:] for c in steady])   # gap-step decoding: templates from odd cycles, test on even
    pred = np.einsum("csn,tn->cst", G[0::2], G[1::2].mean(0)).argmax(-1)
    sc["gap_step_decoding"] = float((pred == np.arange(T - ON)[None, :]).mean())
    ends, last = defaultdict(list), None                # run-to-run stability of each image's assembly
    for c, (phase, img, _, omit) in enumerate(rows):
        if phase != "familiar" or omit:
            continue
        if last is not None and last[0] != img:
            ends[last[0]].append(last[1])
        last = (img, dense(W[c])[ON - 1])
    v = [float(x @ y / K) for e in ends.values() for x, y in zip(e[:-1], e[1:])]
    sc["assembly_run_to_run"] = nanmean(v) if v else np.nan
    return sc, cv


def clock_fidelity(sim, clock) -> dict:
    """B and C: overlap of the clock area or counter with the state it should be in, over the familiar gap steps
    and in skipped slots; share of skipped-slot steps with the clock active; and how distinct its states are (mean
    overlap between states at least 10 steps apart: ~0.03 by chance, 1 if they merged and keep no time)."""
    src, timing, _ = CLOCKS[clock]
    if src not in ("area", "fsm"):
        return {}
    rows, WC = sim["rows"], sim["WC"]
    kc = WC.shape[2]
    refs = {j: set(np.asarray(v).tolist()) for j, v in sim["clock_ref"].items()}
    js = sorted(refs)
    sc = {"clock_state_overlap_far": nanmean([len(refs[a] & refs[b]) / kc for a in js for b in js if b - a >= 10])}
    gap, skip = [], []
    for c, (phase, _, _, omit) in enumerate(rows):
        if phase != "familiar":
            continue
        for t in range(T):
            if src == "fsm":
                j = int(sim["QE"][c, t])
            elif timing == "chain":
                so = int(sim["SO"][c, t])
                j = so if 0 <= so < CHAIN_LEN else None
            else:
                j = (t - ON) % T
            if j is None:
                continue
            ov = len(refs.get(j, set()) & set(WC[c, t][WC[c, t] >= 0].tolist())) / kc
            if omit:
                skip.append(ov)
            elif not (c > 0 and rows[c - 1][3]) and t >= ON + 1:
                gap.append(ov)
    sc["clock_fidelity_gap"] = nanmean(gap)
    sc["clock_fidelity_skip"] = nanmean(skip) if skip else np.nan
    act = (WC[[c for c, r in enumerate(rows) if r[0] == "familiar" and r[3]]] >= 0).any(-1)
    sc["clock_active_in_skip_slot"] = float(act.mean()) if act.size else np.nan
    return sc


def run_one(r: Run) -> tuple[Run, dict, dict]:
    sim = simulate(r)
    sc, cv = {}, {}
    for tag, W in (("v1", sim["W1"]), ("ro", sim["WR"])):
        s, c = area_measures(sim["rows"], W)
        sc.update({f"{tag}_{k}": v for k, v in s.items()})
        cv.update({(tag, k): v for k, v in c.items()})
    if r.clock:
        sc.update(clock_fidelity(sim, r.clock))
    sc.update(sim["link"])
    return r, sc, cv


# ------------------------------------------------------------------------------------------- sequence memory
def recall(net, cue, ref):
    """NEMO's demo recall: the cue drives one step, then the network runs on its own with plasticity off."""
    net.inhibit()
    net.set_input(cue)
    out = []
    for i in range(SEQ_LEN):
        net.step(update=False)
        out.append(net.read(dense=True) @ ref[i] / K)
    net.inhibit()
    return np.array(out)


def sequence_check(seed) -> list[dict]:
    """Memorize 25 distinct inputs in order (10 presentations, inhibited before each, normalized after each) and
    replay from a cue of item 1; value = overlap of the replayed item 25 with its trained assembly (latest
    presentation, or the first presentation for the noisy cues)."""
    items = np.arange(SEQ_LEN * K).reshape(SEQ_LEN, K)
    rng = np.random.default_rng(500 + seed)
    rows = []
    for model in ("single_area", "scaffold"):
        seq.rng = np.random.default_rng(seed)
        net = (seq.ScaffoldNetwork(N, N, K, DENSITY, BETA) if model == "scaffold"
               else seq.RecurrentArea(N, N, K, DENSITY, BETA))
        net.normalize()
        first = None
        for j in range(N_PRES):
            net.inhibit()
            asm = []
            for i in range(SEQ_LEN):
                net.forward(items[i])
                asm.append(net.read(dense=True))
            first = asm if first is None else first
            net.inhibit()
            net.normalize()
            rows.append(dict(family="sequence", clock=model, seed=seed, measure=f"recall_after_{j + 1}",
                             value=float(recall(net, items[0], asm)[-1])))
        for f in CUE_NOISE:
            vals = [recall(net, perturb(items[0], f, rng), first) for _ in range(N_CUE_REP)]
            rows.append(dict(family="sequence", clock=model, seed=seed, measure=f"recall_cue_replaced_{f}",
                             value=float(np.mean([v[-1] for v in vals]))))
    return rows


# ------------------------------------------------------------------------------------------------------ outputs
KEY = ["family", "clock", "route", "schedule", "noise", "beta", "gain", "pool", "gray"]


def label(r: Run) -> dict:
    d = r._asdict()
    d["clock"] = d["clock"] or "no clock"
    return d


def gap_table(results) -> pd.DataFrame:
    rows = [dict(label(r), seed=r.seed, area={"v1": "v1", "ro": "readout"}[tag], kind=kind, step=i, value=v)
            for r, _, cv in results for (tag, kind), arr in cv.items() for i, v in enumerate(arr)]
    d = pd.DataFrame(rows)
    g = d.groupby(KEY + ["area", "kind", "step"], sort=False)["value"]
    out = g.agg(mean="mean", min="min", max="max", n_seeds="count").reset_index()
    out.insert(out.columns.get_loc("step") + 1, "t_s", out["step"] * STEP_S)
    out.insert(out.columns.get_loc("t_s") + 1, "t_next_s", (out["step"] - T) * STEP_S)
    return out


def summary_table(runs: pd.DataFrame) -> pd.DataFrame:
    """Summary statistics per condition. value = mean over the selected runs, or the largest absolute value."""
    wide = runs[runs.family != "sequence"].set_index(KEY + ["seed", "measure"])["value"].unstack().reset_index()
    seqs = runs[runs.family == "sequence"]
    out = []

    def add(check, d, measure, stat="mean", note=""):
        v = d[measure].dropna() if measure in d else pd.Series(dtype=float)
        if not len(v):
            return
        val = v.abs().max() if stat == "max_abs" else v.mean()
        out.append(dict(check=check, measure=measure, statistic=stat, value=val, min=v.min(), max=v.max(),
                        n_runs=len(v), note=note))

    for model in ("single_area", "scaffold"):
        s = seqs[seqs.clock == model].pivot_table(index="seed", columns="measure", values="value")
        for m in ("recall_after_3", "recall_after_6", "recall_after_10", "recall_cue_replaced_0.8",
                  "recall_cue_replaced_1.0"):
            add(f"sequence memory ({model})", s, m, note="1.0 = random cue (chance control)" if m.endswith("1.0")
                else "")
    off = wide[(wide.family == "stimulus_only") & (wide.noise == 0)]
    for sch in SCHEDULES:
        d = off[off.schedule == sch]
        for m in ("v1_gap_settle_step", "v1_gap_consecutive_overlap", "v1_gap_reproducibility",
                  "v1_gap_distinct_neurons", "v1_image_asm_pairwise_overlap", "v1_ramp", "v1_ramp_spec_ref",
                  "ro_ramp", "v1_skip_spec_ref"):
            add(f"stimulus only, schedule {sch}", d, m)
    allo = wide[wide.family == "stimulus_only"]
    for m in ("v1_ramp", "ro_ramp", "v1_ramp_spec_ref"):
        add(f"stimulus only, all {len(allo)} runs", allo, m, "max_abs")
    clk = wide[wide.family == "clock"]
    for m in ("v1_ramp", "ro_ramp", "v1_ramp_specific", "v1_postskip_ramp"):
        add(f"clock grid, all {len(clk)} runs", clk, m, "max_abs")
    into_v1 = clk[(clk.route == "v1") & (clk.clock != "none")]         # how far a clock merges the image assemblies
    add(f"clock grid, clock into V1, all {len(into_v1)} runs", into_v1, "v1_image_asm_pairwise_overlap")
    no_clk = clk[clk.clock == "none"]
    add(f"clock grid, no clock (controls), all {len(no_clk)} runs", no_clk, "v1_image_asm_pairwise_overlap")
    to_ro = clk[clk.route == "readout"]
    for m, stat in (("v1_image_asm_pairwise_overlap", "mean"), ("ro_image_asm_pairwise_overlap", "mean"),
                    ("v1_ramp", "max_abs"), ("ro_ramp", "max_abs")):
        add(f"clock grid, clock into the readout only, all {len(to_ro)} runs", to_ro, m, stat)
    main = clk[(clk.route == "v1") & (clk.schedule == "change") & (clk.noise == 0) & np.isclose(clk.beta, BETA)]
    add("clock grid, main condition (clock into V1, reset at input change, no noise)", main, "v1_late_max_step",
        "max_abs", "largest step-to-step change over the last 0.12 s of the gap")
    for c in CLOCKS:
        d = main[main.clock == c]
        for m in ("v1_ramp", "v1_late", "v1_late_specific", "v1_image_asm_pairwise_overlap", "v1_assembly_run_to_run",
                  "v1_gap_step_decoding", "clock_fidelity_gap", "clock_state_overlap_far", "clock_fidelity_skip",
                  "clock_link_last_gap_state", "clock_link_onset_state", "clock_link_last_gap_to_other"):
            add(f"main condition, {c}", d, m)
    for fam, ms in (("weak_clock", ("v1_ramp", "v1_late", "v1_image_asm_pairwise_overlap")),
                    ("no_gray", ("v1_ramp", "v1_late", "v1_gap_step_decoding")),
                    ("no_onset_reset", ("v1_ramp", "v1_image_asm_pairwise_overlap", "v1_assembly_run_to_run")),
                    ("clock_gate", ("v1_skip_recall", "v1_skip_spec_ref", "v1_ramp"))):
        f = wide[wide.family == fam]
        add(f"{fam}, all {len(f)} runs", f, "v1_ramp", "max_abs")
        for keys, d in f.groupby(["clock", "schedule", "gain", "pool", "gray"], sort=False):
            for m in ms:
                add(f"{fam}: {keys[0]}, {keys[1]}, gain {keys[2]:g}, pool {keys[3]:g}, gray {keys[4]}", d, m)
    for m in ("v1_ramp", "ro_ramp"):
        add(f"all {len(wide)} task runs", wide, m, "max_abs")
    return pd.DataFrame(out)


def main() -> None:
    runs = sorted(grid(), key=lambda r: CLOCKS[r.clock][0] != "fsm" if r.clock else True)   # counters first
    results, rows = [], []
    with Pool(WORKERS) as pool:
        seq_rows = pool.map_async(sequence_check, SEEDS)
        for i, res in enumerate(pool.imap_unordered(run_one, runs, chunksize=1)):
            results.append(res)
            print(f"{i + 1}/{len(runs)} {res[0]}", file=sys.stderr, flush=True)
        rows += [x for rs in seq_rows.get() for x in rs]
    rows += [dict(label(r), seed=r.seed, measure=k, value=v) for r, sc, _ in results for k, v in sc.items()]
    common.save(pd.DataFrame(rows)[KEY + ["seed", "measure", "value"]], "nemo_runs")
    common.save(gap_table(results), "nemo_gap")
    write_summary()


def write_summary() -> None:
    runs = pd.read_csv(common.RESULTS / "nemo_runs.csv")
    print(common.save(summary_table(runs), "nemo_summary"))


if __name__ == "__main__":
    write_summary() if "--summary" in sys.argv else main()
