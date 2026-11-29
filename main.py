#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (*.in files with
"timestamps" and "values" arrays) and writes one JSON line per case to
MAKEFUN_OUTPUT_DIR (same stem, *.out) with {"label", "onset_time"}.

Labels: sustained_rise / step_stable / spike_recovery / no_change /
insufficient_data.  Python 3.13 standard library only; deterministic;
O(N) time, O(N) memory.

Method (all work in log10 amplitude, where multiplicative noise and
cycles are additive):
  1. Active readings: the largest log-gap in the lowest 70% of readings
     separates inactive floor readings from live ones. The lower group
     must hold >= 5% of readings so a few extreme glitch values cannot
     pose as the floor boundary.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  3. Baseline L0 = median of the first 30% of the active span; robust
     scale s = trimmed MAD; significance sig = max(2s, 0.05).
  4. A local spike scan catches short spikes that the global tests
     dilute (a 3-reading window well above the local baseline, with a
     recovered level afterwards and a sudden jump).
  5. A global level test + a two-sample z-scan (prefix sums, O(N))
     locate the change; a raw-threshold crossing with a persistence
     check gives a rough onset, refined by the record-high method:
     the first point where the 7-reading smoothed curve exceeds the
     highest level it reached well before the rough onset.
  6. Type: a spike if the late level is back at baseline while the
     peak was high; otherwise sustained_rise if the second half of the
     post-onset period sits clearly above the first half (each half
     spans more than a cycle period, and the growth must outgrow the
     pre-change cyclic range), else step_stable.
  7. Confirmation: >= 6 readings spanning >= 10 days before onset and
     >= 7 readings spanning >= 14 days after; a clear departure with
     only 2-5 elevated readings at the very end is rule C
     insufficient_data, not a change.
"""

import bisect
import json
import math
import os
import sys
from pathlib import Path


def median(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def mad(a, m=None):
    if m is None:
        m = median(a)
    return median([abs(x - m) for x in a])


def classify(ts, vs):
    n = len(ts)
    lv = [math.log10(v) for v in vs]
    order = sorted(range(n), key=lambda i: lv[i])
    slv = [lv[i] for i in order]
    m = max(2, int(0.7 * n))
    best_gap, best_k = 0.0, -1
    min_low = max(3, int(0.05 * n) + 1)
    for k in range(m - 1):
        if k + 1 < min_low:
            continue  # a few extreme glitches must not pose as the floor
        g = slv[k + 1] - slv[k]
        if g > best_gap:
            best_gap, best_k = g, k
    active = [True] * n
    if best_k >= 0:
        low_med = median(slv[:best_k + 1])
        high_med = median(slv[best_k + 1:])
        if best_gap >= 0.15 and high_med - low_med >= 0.15:
            thr = 0.5 * (slv[best_k] + slv[best_k + 1])
            active = [x > thr for x in lv]
    at = [t for t, a in zip(ts, active) if a]
    alv = [x for x, a in zip(lv, active) if a]
    N = len(at)
    if N < 15:
        return "insufficient_data", None
    span = at[-1] - at[0]
    if span < 14:
        return "insufficient_data", None
    t0, t1 = at[0], at[-1]
    early = [x for t, x in zip(at, alv) if t <= t0 + 0.30 * span]
    if len(early) < 6:
        early = alv[:max(6, N // 6)]
    L0 = median(early)
    sc = 1.4826 * mad(early, L0)
    tr = [x for x in early if abs(x - L0) <= 3 * sc + 1e-9]
    s = max(0.015, min(0.12, 1.4826 * mad(tr, median(tr)) if len(tr) >= 4 else sc))
    sig = max(2 * s, 0.05)
    late = [x for t, x in zip(at, alv) if t >= t1 - 0.20 * span]
    Llate = median(late) if late else L0
    wmed = [median(alv[i:i + 7]) for i in range(N - 6)]
    Lpeak = max(wmed) if wmed else L0
    level_change = (Llate - L0 > sig) or (Lpeak - L0 > sig)
    # ---- z-scan detection (prefix sums: O(N)) ----
    P = [0.0]
    Q = [0.0]
    for x in alv:
        P.append(P[-1] + x)
        Q.append(Q[-1] + x * x)
    best_T, best_k = -1e18, -1
    for k in range(N):
        n1, n2 = k, N - k
        if n1 < 6 or n2 < 7:
            continue
        if at[k - 1] - at[0] < 10 or at[-1] - at[k] < 14:
            continue
        s1, s2 = P[k], P[N] - P[k]
        q1, q2 = Q[k], Q[N] - Q[k]
        m1, m2 = s1 / n1, s2 / n2
        v1 = max(0.0, q1 - s1 * s1 / n1) / max(1, n1 - 1)
        v2 = max(0.0, q2 - s2 * s2 / n2) / max(1, n2 - 1)
        se = math.sqrt(v1 / n1 + v2 / n2) + 1e-9
        T = (m2 - m1) / se
        if T > best_T:
            best_T, best_k = T, k
    best_diff = 0.0
    if best_k >= 0:
        best_diff = median(alv[best_k:]) - median(alv[:best_k])
    # ---- local spike scan (sparse spikes dilute the global tests) ----
    # O(N): only readings that jump suddenly (or sit at a local peak well
    # above baseline) become candidates; each candidate's windows are
    # found with bisect, never by re-scanning the whole series.
    rec_tol = max(2.5 * s, 0.06)
    jump_thr = max(2 * sig, 0.10)
    cand_thr = max(sig, 0.08)
    spike_on = None
    prev7 = [median(alv[max(0, i - 7):i]) if i > 0 else L0 for i in range(N)]
    for i in range(N):
        ti = at[i]
        is_jump = alv[i] - prev7[i] > cand_thr
        is_single_jump = i > 0 and alv[i] - alv[i - 1] > cand_thr
        is_peak = (alv[i] > L0 + jump_thr and (i == 0 or alv[i] >= alv[i - 1])
                   and (i + 1 >= N or alv[i] >= alv[i + 1]))
        if not (is_jump or is_single_jump or is_peak):
            continue
        lo = bisect.bisect_left(at, ti - 21)
        hi = bisect.bisect_left(at, ti)
        pre_w = alv[lo:hi]
        lo = bisect.bisect_left(at, ti + 14)
        hi = bisect.bisect_right(at, ti + 45)
        post_w = alv[lo:hi]
        if len(pre_w) < 5 or len(post_w) < 5:
            continue
        hi = bisect.bisect_right(at, ti + 7)
        pre_m = median(pre_w)
        post_m = median(post_w)
        # the spike is the ELEVATED readings in the window (recovery
        # readings inside the 7 days would dilute a full-window median),
        # but a short spike right before a gap may only show 2 elevated
        # readings, so a full-window pass is accepted as well
        win_idx = [j for j in range(i, hi) if alv[j] > pre_m + sig]
        win = [alv[j] for j in win_idx]
        elev_ok = (len(win) >= 2 and at[win_idx[-1]] - ti >= 1
                   and median(win) - pre_m > jump_thr
                   and max(win) - pre_m > jump_thr)
        full = alv[i:hi]
        full_ok = (len(full) >= 3 and at[hi - 1] - ti >= 2
                   and median(full) - pre_m > jump_thr
                   and max(full) - pre_m > jump_thr)
        if not (elev_ok or full_ok):
            continue
        if abs(post_m - pre_m) > rec_tol:
            continue
        # sudden jump: the reading just before must still be near baseline
        if i > 0 and at[i] - at[i - 1] <= 3 and alv[i - 1] > pre_m + sig:
            continue
        spike_on = i
        break
    if spike_on is not None:
        i = spike_on
        pre_n = i
        post_n = N - i
        pre_span = at[i - 1] - at[0] if i > 0 else 0
        post_span = at[-1] - at[i]
        if pre_n >= 6 and pre_span >= 10 and post_n >= 7 and post_span >= 14:
            onset = 0.5 * (at[i - 1] + at[i]) if i > 0 else at[i]
            return "spike_recovery", onset
        return "insufficient_data", None
    if not level_change:
        # ---- tail rule C: 2-5 elevated readings at the very end ----
        run = []
        for j in range(N - 1, -1, -1):
            if alv[j] > L0 + sig:
                run.append(j)
            else:
                break
        run.reverse()
        if 2 <= len(run) <= 5:
            first_e = at[run[0]]
            last_pre = at[run[0] - 1] if run[0] > 0 else at[0]
            tail_span = at[-1] - 0.5 * (last_pre + first_e)
            peak_v = max(10 ** alv[j] for j in run)
            last_v = 10 ** alv[run[-1]]
            pre_max = (max(median(alv[q:q + 7]) for q in range(max(0, run[0] - 14)))
                       if run[0] >= 7 else L0)
            if (tail_span < 7 and last_v >= 0.7 * peak_v
                    and median([alv[j] for j in run]) > pre_max + max(0.5 * s, 0.02)):
                return "insufficient_data", None
        return "no_change", None
    if best_k < 0 or best_T < 2.0 or best_diff <= sig:
        return "insufficient_data", None
    # ---- generic onset: raw crossing with persistence ----
    mpre = median(alv[:best_k])
    mpost = median(alv[best_k:])
    thr_g = L0 + 0.30 * (mpost - mpre)

    def persistent(j, thr):
        # median of active values in [t_j+7, t_j+21] (or to end) must exceed thr
        tj = at[j]
        win = [x for t, x in zip(at, alv) if tj + 7 <= t <= tj + 21]
        if not win:
            win = [x for t, x in zip(at, alv) if t >= tj + 7]
        if not win:
            return True
        return median(win) > thr

    onset_i = None
    for j in range(1, N):
        if alv[j] > thr_g:
            nxt = alv[j:j + 5]
            if len(nxt) >= 3 and median(nxt) > thr_g and persistent(j, thr_g):
                onset_i = j
                break
    if onset_i is None:
        onset_i = best_k
    # ---- refined onset: record-high method ----
    # The onset is where the smoothed curve first exceeds the maximum it
    # reached well before the rough onset, and stays above it.
    sm_t = [at[i + 3] for i in range(N - 6)]
    sm_y = [median(alv[i:i + 7]) for i in range(N - 6)]
    o1 = at[onset_i]
    pre_end = o1 - 14
    pre_vals_sm = [y for t, y in zip(sm_t, sm_y) if t <= pre_end]
    if len(pre_vals_sm) < 3:
        pre_vals_sm = [y for t, y in zip(sm_t, sm_y) if t <= o1]
    pre_max = max(pre_vals_sm) if pre_vals_sm else L0
    thr_r = pre_max + max(0.25 * s, 0.01)
    cross = None
    start_t = max(t0, o1 - 21)
    for i in range(len(sm_t) - 1):
        if sm_t[i] < start_t:
            continue
        if sm_y[i] > thr_r and sm_y[i + 1] > thr_r:
            cross = i
            break
    if cross is not None:
        onset = 0.5 * (sm_t[cross - 1] + sm_t[cross]) if cross > 0 else sm_t[cross]
        k = next((j for j in range(N) if at[j] >= onset), N - 1)
    else:
        onset = at[onset_i]
        k = onset_i
    onset_i = k  # type test uses the refined onset
    pre_vals = alv[:onset_i]
    pre_level = median(pre_vals[-10:]) if len(pre_vals) >= 6 else L0
    # ---- type ----
    late_level = median([x for t, x in zip(at, alv) if t >= t1 - 0.20 * span])
    peak_level = max(median(alv[i:i + 7]) for i in range(N - 6)) if N >= 7 else L0
    rec_tol = max(2.5 * s, 0.06)
    is_spike = ((abs(late_level - pre_level) <= rec_tol)
                and (peak_level - pre_level > rec_tol)
                and (peak_level - late_level > max(2 * s, 0.05)))
    if is_spike:
        typ = "spike_recovery"
    else:
        # rise vs step: median of the first half of the post-onset period
        # vs the second half (each half spans >1 cycle period, so cycles
        # average out; a step is flat, a rise keeps growing)
        o_t = at[onset_i]
        mid_t = 0.5 * (o_t + t1)
        first_half = [y for t, y in zip(at, alv) if o_t + 3 <= t <= mid_t]
        second_half = [y for t, y in zip(at, alv) if t > mid_t]
        # cyclic range before the change: a rise must outgrow the cycles
        pre_blocks = [median(alv[q:q + 7]) for q in range(0, max(0, onset_i - 6), 7)]
        cyc = (max(pre_blocks) - min(pre_blocks)) if len(pre_blocks) >= 2 else 0.0
        thr_rise = max(2 * s, 0.05, 0.75 * cyc)
        if (first_half and second_half
                and median(second_half) - median(first_half) > thr_rise):
            typ = "sustained_rise"
        else:
            typ = "step_stable"
    # ---- confirmation + rule C ----
    pre_n, post_n = k, N - k
    pre_span = at[k - 1] - at[0] if k > 0 else 0
    post_span = at[-1] - at[k]
    if pre_n < 6 or pre_span < 10 or post_n < 7 or post_span < 14:
        return "insufficient_data", None
    elev = [i for i in range(k, N) if alv[i] > pre_level + sig]
    if 2 <= len(elev) <= 5:
        first_elev = at[elev[0]]
        last_pre = at[k - 1] if k > 0 else at[0]
        if at[-1] - 0.5 * (last_pre + first_elev) < 7:
            return "insufficient_data", None
    return typ, onset


def main():
    input_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    output_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    output_dir.mkdir(parents=True, exist_ok=True)
    for in_path in sorted(input_dir.glob("*.in")):
        with open(in_path, "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(output_dir / (in_path.stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
