"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output).  Python 3.13 standard library only,
fully deterministic: no randomness, no time, no dict-order dependence.

Method (all in log10 amplitude, where multiplicative vibration changes are
additive and heavy-tailed noise is tamed by medians):
  1. Split low "inactive / floor" readings from active ones with the largest
     wide gap in the sorted log values (floor is a tight cluster far below
     the active level).  Rules A/B count active readings only.
  2. Drop isolated single-point glitches (a point far above/below both of
     its neighbours, which then agree with each other).
  3. Bin the surviving active points by time (median per bin) to average
     out daily/weekly cycles and correlated noise.
  4. Segment the binned series into at most 3 constant-level pieces by
     exact dynamic programming (weighted SSE + a noise-scaled penalty).
  5. Read the labels off the pieces: flat-then-rising = sustained_rise,
     flat-then-flat-higher = step_stable, up-then-back = spike_recovery,
     nothing significant = no_change.  Rule C (a short elevated tail at
     the very end) gives insufficient_data.
  6. Onset is refined on the raw active points by walking back from the
     segment boundary to the first sustained departure, and reported as
     the midpoint of the two active readings bracketing that departure
     (so it lies inside the true bracketing interval, even across a gap).
"""
import json
import math
import os
from statistics import median


# ---------------------------------------------------------------- helpers

def _med(a):
    return float(median(a)) if a else 0.0


def _mad_sig(a):
    """Robust sigma of a list, floored so quiet series stay detectable."""
    if len(a) < 2:
        return 0.05
    m = _med(a)
    return min(0.25, max(0.02, 1.4826 * _med([abs(x - m) for x in a])))


def _slope(xs, ys):
    """Least-squares slope; 0 for a degenerate / single-point series."""
    n = len(xs)
    if n < 2:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0:
        return 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den


def _seg_stat(vals):
    """(median, last-quarter median minus first-quarter median) of a list."""
    if not vals:
        return 0.0, 0.0
    m = _med(vals)
    k = max(1, len(vals) // 4)
    return m, _med(vals[-k:]) - _med(vals[:k])


# ------------------------------------------------------- floor / glitches

def _active_mask(lg):
    """True for active readings; False for low inactive floor readings."""
    n = len(lg)
    s = sorted(lg)
    med = s[n // 2]
    # Repeated identical minimum far below the median: a hard floor.
    if n >= 4 and s[0] < med - 0.8 and s[3] == s[0]:
        cut = (s[0] + s[4]) / 2.0 if n > 4 else s[0] + 0.1
        return [x > cut for x in lg]
    # Largest wide gap in the lower part of the sorted logs, with a tight
    # low cluster (a real step plateau is wider / less separated, so it
    # does not qualify).  A floor may dominate the series, so allow a low
    # cluster up to 95% of readings, but then demand a wider gap.
    best, best_i = 0.0, -1
    for i in range(n - 1):
        gap = s[i + 1] - s[i]
        frac = (i + 1) / n
        need = 0.8 if frac <= 0.7 else 1.2
        if gap < need or frac > 0.99:
            continue
        lo = s[:i + 1]
        if lo[-1] - lo[0] > 0.5 or _med(s[i + 1:]) - _med(lo) < 1.0:
            continue
        if gap > best:
            best, best_i = gap, i
    if best_i >= 0:
        cut = (s[best_i] + s[best_i + 1]) / 2.0
        return [x > cut for x in lg]
    return [True] * n


def _glitch_mask(al):
    """True for isolated single-point glitches in the active log series."""
    n = len(al)
    if n < 3:
        return [False] * n
    sig = _mad_sig([al[i + 1] - al[i] for i in range(n - 1)]) / 1.4142
    sig = min(0.25, max(0.02, sig))
    thr = max(0.30, 5.0 * sig)
    out = [False] * n
    for i in range(1, n - 1):
        p, q = al[i - 1], al[i + 1]
        if abs(p - q) < 0.20:
            if al[i] - max(p, q) > thr or min(p, q) - al[i] > thr:
                out[i] = True
    return out


# ------------------------------------------------------------- segmentation

def _bin(ts, lg):
    """Time bins (median log per bin); returns (bin_time, bin_log, count)."""
    span = ts[-1] - ts[0]
    w = min(5.0, max(0.5, span / 90.0)) if span > 0 else 1.0
    t0 = ts[0]
    bins = {}
    for t, v in zip(ts, lg):
        bins.setdefault(int((t - t0) / w), []).append((t, v))
    bt, bv, bw = [], [], []
    for k in sorted(bins):
        pts = bins[k]
        bt.append(_med([p[0] for p in pts]))
        bv.append(_med([p[1] for p in pts]))
        bw.append(len(pts))
    return bt, bv, bw


def _segment(bt, bv, sig):
    """DP segmentation into <=3 pieces. Returns list of (lo, hi) bin ranges."""
    m = len(bv)
    if m == 0:
        return []
    if m < 6:
        return [(0, m)]
    # Prefix sums for O(1) SSE of any interval (unweighted bins).
    px = [0.0]
    px2 = [0.0]
    for v in bv:
        px.append(px[-1] + v)
        px2.append(px2[-1] + v * v)

    def cost(a, b):
        n = b - a
        s = px[b] - px[a]
        return max(0.0, (px2[b] - px2[a]) - s * s / n)

    minlen = 3 if m >= 9 else 2
    pen = 12.0 * sig * sig * math.log(m + 1.0)
    INF = float("inf")
    # best[k][j]: min cost of first j bins in k segments; back[k][j]: split.
    best = [[INF] * (m + 1) for _ in range(4)]
    back = [[0] * (m + 1) for _ in range(4)]
    best[0][0] = 0.0
    for k in range(1, 4):
        for j in range(k * minlen, m + 1):
            for i in range((k - 1) * minlen, j - minlen + 1):
                if best[k - 1][i] == INF:
                    continue
                c = best[k - 1][i] + cost(i, j) + (pen if k > 1 else 0.0)
                if c < best[k][j]:
                    best[k][j], back[k][j] = c, i
    # Prefer fewer segments unless the extra one clearly pays (penalty
    # already encodes that; pick the k with the lowest penalised cost,
    # requiring a real improvement over k-1 to add a segment).
    kbest, cbest = 1, best[1][m]
    for k in (2, 3):
        if best[k][m] < cbest - 1e-12:
            kbest, cbest = k, best[k][m]
    segs, j = [], m
    for k in range(kbest, 0, -1):
        i = back[k][j]
        segs.append((i, j))
        j = i
    return segs[::-1]


# ---------------------------------------------------------------- onset

def _onset(ts, lg, base, thr, boundary_t):
    """First sustained departure near boundary_t; midpoint of the two
    active readings bracketing it (or the first reading itself)."""
    n = len(ts)
    # First index at/after the boundary.
    j = 0
    while j < n and ts[j] < boundary_t:
        j += 1
    if j >= n:
        j = n - 1
    # Walk back while the recent points stay above base + thr.
    i = j
    while i > 0:
        win = lg[max(0, i - 3):i]
        if _med(win) > base + thr:
            i -= 1
        else:
            break
    # i is the first departed index; the departure lies between i-1 and i.
    if i == 0:
        return ts[0]
    return (ts[i - 1] + ts[i]) / 2.0




def _post_rising(stats, bt, bv, bw, post_a, sig):
    """True if the post-onset window is still rising through its end
    (a step's plateau is flat there, even if it began with a ramp).
    The post slope must also clear a significance gate, so a chance
    drift across a handful of sparse post bins is not called a rise."""
    post_rise = sum(max(0.0, s["rise"]) for s in stats if s["a"] >= post_a)
    sl_all = _slope(bt[post_a:], bv[post_a:])
    n_all = len(bt) - post_a
    if n_all >= 4:
        # Bin medians are less noisy than single readings.
        sig_bin = sig / math.sqrt(max(1, _med(bw[post_a:])))
        mt = sum(bt[post_a:]) / n_all
        se_all = sig_bin / max(1e-9, math.sqrt(n_all) *
                               math.sqrt(sum((t - mt) ** 2 for t in bt[post_a:]) / n_all))
    else:
        se_all = 1e9
    if sl_all <= 2.5 * se_all and sl_all <= 0.0045:
        return False
    t0, t1 = bt[post_a], bt[-1]
    cut = t0 + 2.0 * (t1 - t0) / 3.0
    li = [i for i in range(post_a, len(bt)) if bt[i] >= cut]
    if len(li) >= 2:
        sl = _slope([bt[i] for i in li], [bv[i] for i in li])
        dur = bt[li[-1]] - bt[li[0]]
    else:
        sl, dur = 0.0, 0.0
    return (post_rise > max(0.09, 1.8 * sig) and sl > 0.0) or \
        sl * dur > max(0.06, 1.5 * sig)




def _rise_onset(bt, bv):
    """Grid-search the break of a flat-then-(linear+quadratic) model over
    the binned series, with the pre level fixed to the early baseline so
    a slow early rise is not absorbed into it.  A linear post fit finds
    a slow or accelerating rise far too late; the quadratic term lets
    the break sit where the departure actually begins.  Returns a bin
    time or None."""
    m = len(bv)
    if m < 6:
        return None
    base = _med(bv[:max(3, m // 4)])
    best_k, best_c = -1, float("inf")
    for k in range(2, m - 2):
        c = sum((v - base) ** 2 for v in bv[:k])
        xs = [t - bt[k] for t in bt[k:]]
        ys = [v - base for v in bv[k:]]
        sx2 = sum(x * x for x in xs)
        sx3 = sum(x ** 3 for x in xs)
        sx4 = sum(x ** 4 for x in xs)
        sxy = sum(x * y for x, y in zip(xs, ys))
        sx2y = sum(x * x * y for x, y in zip(xs, ys))
        # Post curve starts at the baseline at tau and only rises:
        # y = base + a1*x + a2*x^2, a1,a2 >= 0 (clamped refits).
        a1 = a2 = 0.0
        det = sx2 * sx4 - sx3 * sx3
        if abs(det) > 1e-12:
            a1 = (sxy * sx4 - sx2y * sx3) / det
            a2 = (sx2 * sx2y - sx3 * sxy) / det
        if a2 < 0:
            a2 = 0.0
            a1 = sxy / sx2 if sx2 > 0 else 0.0
        if a1 < 0:
            a1 = 0.0
            a2 = sx2y / sx4 if sx4 > 0 else 0.0
            if a2 < 0:
                a2 = 0.0
        c += sum((y - (a1 * x + a2 * x * x)) ** 2 for x, y in zip(xs, ys))
        if c < best_c - 1e-12:
            best_k, best_c = k, c
    return bt[best_k] if best_k >= 0 else None


# -------------------------------------------------------------- classifier

def classify(ts, vs):
    """ts, vs: parallel lists. Returns (label, onset_time or None)."""
    n = len(ts)
    if n < 4:
        return "insufficient_data", None
    order = sorted(range(n), key=lambda i: ts[i])
    ts = [float(ts[i]) for i in order]
    vs = [float(vs[i]) for i in order]
    lg = [math.log10(v) if v > 0 else -6.0 for v in vs]

    act = _active_mask(lg)
    at = [t for t, a in zip(ts, act) if a]
    al = [v for v, a in zip(lg, act) if a]
    # Rule A: fewer than 15 active readings.  Rule B: active span < 14 d.
    if len(at) < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    gl = _glitch_mask(al)
    ct = [t for t, g in zip(at, gl) if not g]   # clean active times
    cl = [v for v, g in zip(al, gl) if not g]   # clean active logs
    if len(ct) < 10:                            # glitches ate everything
        ct, cl = at, al
    sig = _mad_sig([cl[i + 1] - cl[i] for i in range(len(cl) - 1)]) / 1.4142
    sig = min(0.25, max(0.02, sig))
    delta = max(0.09, 2.5 * sig)               # significant level shift
    base_all = _med(cl[:max(5, len(cl) // 3)])

    bt, bv, bw = _bin(ct, cl)
    segs = _segment(bt, bv, sig)
    stats = []
    for (a, b) in segs:
        m, rise = _seg_stat(bv[a:b])
        stats.append({
            "a": a, "b": b, "med": m, "rise": rise,
            "t0": bt[a], "t1": bt[b - 1],
            "slope": _slope(bt[a:b], bv[a:b]),
            "dur": max(0.0, bt[b - 1] - bt[a]),
        })

    label, onset = "no_change", None
    boundary = None
    if len(stats) == 1:
        s = stats[0]
        if s["slope"] * max(s["dur"], 1.0) > max(0.14, 3.0 * sig) and \
                _med(bv[-3:]) - _med(bv[:3]) > delta:
            label = "sustained_rise"
            boundary = bt[0]
    elif len(stats) == 2:
        s0, s1 = stats
        d = s1["med"] - s0["med"]
        if d > delta:
            boundary = s1["t0"]
            label = "sustained_rise" if _post_rising(stats, bt, bv, bw, s1["a"], sig) \
                else "step_stable"
        elif s1["rise"] > max(0.10, 2.5 * sig) and \
                _med(bv[-3:]) - s0["med"] > delta:
            label = "sustained_rise"
            boundary = s1["t0"]
    else:
        s0, s1, s2 = stats[0], stats[1], stats[2]
        d12, d13 = s1["med"] - s0["med"], s2["med"] - s0["med"]
        # A spike's recovery segment must be flat near the old baseline,
        # not still rising steeply (that is a rise with a noisy peak).
        rec_flat = s2["slope"] * max(s2["dur"], 1.0) <= max(0.10, 2.0 * sig)
        if d12 > delta and d13 < 0.45 * d12 and s1["dur"] >= 4.0 and rec_flat:
            label, boundary = "spike_recovery", s1["t0"]
        elif d13 > delta:
            boundary = s1["t0"]
            label = "sustained_rise" if _post_rising(stats, bt, bv, bw, s1["a"], sig) \
                else "step_stable"
        elif d12 > delta and s2["med"] - s1["med"] < -delta and rec_flat \
                and s1["dur"] >= 4.0:
            label, boundary = "spike_recovery", s1["t0"]

    # ---- confirmation + rule C -------------------------------------------
    def _confirm(on):
        """(pre_n, pre_span, post_n, post_span) of active readings vs onset."""
        pre = [t for t in at if t < on]
        post = [t for t in at if t >= on]
        ps = (pre[-1] - pre[0]) if len(pre) >= 2 else 0.0
        qs = (post[-1] - post[0]) if len(post) >= 2 else 0.0
        return len(pre), ps, len(post), qs

    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        base = stats[0]["med"] if stats else base_all
        if label == "sustained_rise":
            tau = _rise_onset(bt, bv)
            if tau is not None:
                j = 0
                while j < len(ct) and ct[j] < tau:
                    j += 1
                onset = ct[0] if j == 0 else (ct[j - 1] + ct[j]) / 2.0 \
                    if j < len(ct) else ct[-1]
            else:
                onset = _onset(ct, cl, base, max(0.03, 1.2 * sig),
                               boundary if boundary is not None
                               else ct[len(ct) // 2])
        else:
            onset = _onset(ct, cl, base, max(0.03, 1.2 * sig),
                           boundary if boundary is not None
                           else ct[len(ct) // 2])
        pre_n, pre_s, post_n, post_s = _confirm(onset)
        if post_n < 7 or post_s < 14.0:
            # Rule C territory: a short elevated tail at the very end.
            tail = _tail_insufficient(at, ct, cl, base_all, delta, sig)
            if tail:
                return "insufficient_data", None
            if post_n < 2:                      # departure with no follow-up
                return "insufficient_data", None
        if pre_n < 6 or pre_s < 10.0:
            # Onset too early to be a confirmed change; keep the label
            # only if the departure is overwhelming, else no change.
            if post_n >= 7 and post_s >= 14.0 and \
                    _med(cl[-5:]) - base_all > 2.0 * delta:
                pass
            else:
                return "no_change", None
        return label, round(float(onset), 6)

    # No confirmed change found: check rule C on its own.
    if _tail_insufficient(at, ct, cl, base_all, delta, sig):
        return "insufficient_data", None
    return "no_change", None


def _tail_insufficient(at, ct, cl, base, delta, sig):
    """Rule C: clear upward departure only at the very end, 2-5 elevated
    active readings (glitches excluded), spanning < 7 days from the
    midpoint between the last pre-departure active reading and the first
    elevated tail reading.  Restart transients, returns to an earlier
    high regime and lone glitches do not trigger it."""
    if len(ct) < 17:
        return False
    for k in range(2, 6):
        tail_t, tail_v = ct[-k:], cl[-k:]
        if min(tail_v) <= base + delta:
            continue
        if cl[-k - 1] > base + delta:
            continue                    # departure is not tail-only
        # Earlier sustained elevation at a similar level = recurring
        # regime, not a new departure.
        tail_med = _med(tail_v)
        for i in range(len(cl) - k - 1):
            if cl[i] > base + delta and abs(cl[i] - tail_med) < 0.12:
                if _med(cl[i:i + 2]) > base + delta:
                    return False
        # Restart transient: tail right after a long gap and decaying.
        gaps = sorted(ct[i + 1] - ct[i] for i in range(len(ct) - 1))
        med_gap = gaps[len(gaps) // 2] if gaps else 1.0
        pre_gap = tail_t[0] - ct[-k - 1]
        if pre_gap > max(5.0, 3.0 * med_gap) and \
                tail_v[0] - tail_v[-1] > 0.08:
            return False
        first_tail = tail_t[0]
        pre_t = max([t for t in at if t < first_tail], default=first_tail)
        last_t = at[-1]
        if last_t - (pre_t + first_tail) / 2.0 < 7.0:
            return True
    return False


# ------------------------------------------------------------------- main

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    if os.path.isfile(in_dir):
        cases = [(in_dir, os.path.basename(in_dir))]
    else:
        cases = []
        try:
            names = sorted(os.listdir(in_dir))
        except OSError:
            names = []
        for name in names:
            if name.endswith(".in"):
                cases.append((os.path.join(in_dir, name), name))
    for path, name in cases:
        stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(path, "r", encoding="utf-8") as f:
                data = json.loads(f.read())
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "insufficient_data", None
        line = json.dumps({"label": label, "onset_time": onset},
                          separators=(",", ":"), ensure_ascii=True) + "\n"
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            f.write(line)


if __name__ == "__main__":
    main()
