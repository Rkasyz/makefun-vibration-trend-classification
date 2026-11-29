"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per case to
MAKEFUN_OUTPUT_DIR (default /output): {"label": ..., "onset_time": ...}.

Method (all in log10 amplitude space, standard library only):
  1. Drop low inactive (floor) readings: below a time-weighted median
     level by more than 0.5 dex. Drop isolated glitches (spikes far above
     a local median with no similar neighbours).
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  3. Rule C: a clear upward departure only at the very end, with 2-5
     elevated readings and under 7 days from the departure midpoint to
     the last reading, also means insufficient_data.
  4. Otherwise scan for the best upward change point (prefix-sum means),
     tell a rise from a step by whether the post-change level keeps
     climbing, and tell a spike by a mid-series peak that falls back.
  5. Onset is the start of the departure: for a step, the change-point
     itself; for a rise or spike, where a short rolling median first
     crosses a low fraction of the total move and stays there.
"""

import json
import math
import os
import statistics


def med(a):
    return statistics.median(a)


def weighted_median(vals, wts):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    tot = sum(wts)
    acc = 0.0
    for i in order:
        acc += wts[i]
        if acc >= tot / 2.0:
            return vals[i]
    return vals[order[-1]]


def classify(t, v):
    n = len(t)
    y = [math.log10(max(x, 1e-12)) for x in v]
    # time weights: half the gap to each neighbour (trapezoidal)
    w = []
    for i in range(n):
        a = t[i - 1] if i > 0 else t[i]
        b = t[i + 1] if i < n - 1 else t[i]
        w.append(max(b - a, 1e-9))
    ref = weighted_median(y, w)
    floor = [yy < ref - 0.5 for yy in y]
    active = [i for i in range(n) if not floor[i]]
    if len(active) < 4:
        active = list(range(n))
    ay = [y[i] for i in active]
    m = len(active)
    # isolated glitches: far above the local median, no similar neighbours
    glitch = [False] * m
    for k in range(m):
        lo = max(0, k - 8)
        hi = min(m, k + 9)
        loc = med(ay[lo:hi])
        if ay[k] > loc + 0.6:
            near = [ay[j] for j in range(max(0, k - 2), min(m, k + 3))
                    if j != k]
            if sum(1 for z in near if abs(z - ay[k]) < 0.25) <= 1:
                glitch[k] = True
    clean = [active[k] for k in range(m) if not glitch[k]]
    if len(clean) < 4:
        clean = active
    at = [t[i] for i in active]
    ct = [t[i] for i in clean]
    cy = [y[i] for i in clean]
    mc = len(clean)
    # --- rules A / B ---
    if len(active) < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None
    # --- binned levels ---
    nb = 12 if mc >= 24 else max(4, mc // 2)
    bins = []
    btimes = []
    for b in range(nb):
        a = b * mc // nb
        c = (b + 1) * mc // nb
        bins.append(med(cy[a:c]))
        btimes.append(med(ct[a:c]))
    l0 = med(bins[:2])
    l1 = med(bins[-2:])
    mx = max(bins)
    pk = bins.index(mx)

    def rolling():
        win = 5 if mc >= 10 else 3
        half = win // 2
        return [med(cy[max(0, i - half):min(mc, i + half + 1)])
                for i in range(mc)]

    def cross_from(roll, thr):
        """First time the rolling median crosses thr and stays (3-point
        persistence); None if it never does."""
        for i in range(mc):
            if all(roll[j] > thr for j in range(i, min(i + 3, mc))):
                return ct[i]
        return None

    def cross(thr):
        """First time a rolling median crosses thr and stays."""
        got = cross_from(rolling(), thr)
        return ct[-1] if got is None else got

    def confirmed(onset):
        pre = [j for j in range(mc) if ct[j] < onset]
        post = [j for j in range(mc) if ct[j] >= onset]
        return (len(pre) >= 6 and onset - ct[0] >= 10
                and len(post) >= 7 and ct[-1] - onset >= 14)

    def rule_c():
        """Tail-only departure: elevated readings only at the very end,
        with under 7 days from the departure midpoint to the last
        reading."""
        thr = l0 + 0.25
        elev = [j for j in range(mc) if cy[j] > thr]
        if len(elev) < 2:
            return False
        if elev != list(range(elev[0], mc)):
            return False
        first = elev[0]
        # last pre-departure active timestamp, first elevated active one
        pre_act = [x for x in at if x < ct[first]]
        last_pre = pre_act[-1] if pre_act else ct[first]
        mid = (last_pre + ct[first]) / 2.0
        return at[-1] - mid < 7

    # --- spike: mid-series peak that falls back ---
    if mx - min(l0, l1) >= 0.25 and 2 <= pk <= nb - 3 and mx - l1 >= 0.12:
        onset = cross(l0 + 0.40 * (mx - l0))
        if confirmed(onset):
            return "spike_recovery", round(onset, 4)
        return "insufficient_data", None
    # --- change: best split by mean difference (prefix sums) ---
    if l1 - l0 >= 0.06:
        pref = [0.0]
        for z in cy:
            pref.append(pref[-1] + z)
        best_k, best_d = -1, 0.0
        for k in range(6, mc - 6):
            if ct[k - 1] - ct[0] < 10 or ct[-1] - ct[k] < 14:
                continue
            d = (pref[mc] - pref[k]) / (mc - k) - pref[k] / k
            if d > best_d:
                best_d, best_k = d, k
        if best_k > 0:
            onset = (ct[best_k - 1] + ct[best_k]) / 2.0
            # rise vs step: does the post-change level keep climbing?
            post = cy[best_k:]
            h = max(1, len(post) // 2)
            rise = med(post[h:]) - med(post[:h]) >= 0.08
            if rise:
                roll = rolling()
                onset = cross_from(roll, l0 + 0.10 * (l1 - l0))
                if onset is None:
                    onset = ct[-1]
                # Validate: the level must keep rising after the crossing.
                # A slow drift that stalls is not the real departure; in
                # that case take the later crossing of a higher level.
                span = ct[-1] - ct[0]
                w = max(7.0, min(20.0, 0.25 * span))
                i0 = next(j for j in range(mc) if ct[j] >= onset)
                i1 = max(j for j in range(mc) if ct[j] <= onset + w)
                if roll[i1] - roll[i0] < 0.10 * (l1 - l0):
                    later = cross_from(roll, l0 + 0.25 * (l1 - l0))
                    if later is not None:
                        onset = later
                if confirmed(onset):
                    return "sustained_rise", round(onset, 4)
            elif confirmed(onset):
                return "step_stable", round(onset, 4)
            # A real departure that cannot be confirmed (too few readings
            # or too short a span after it) is insufficient data.
            return "insufficient_data", None
    # --- no clear change: rule C, else no_change ---
    if rule_c():
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
