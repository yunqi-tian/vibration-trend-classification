#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads *.in files from MAKEFUN_INPUT_DIR (default /input), each one JSON line
{"timestamps": [...], "values": [...]}, and writes one {"label": ...,
"onset_time": ...} JSON line per file to MAKEFUN_OUTPUT_DIR (default
/output) with the same stem. Standard library only, deterministic.
"""
import json
import math
import os
import sys
from statistics import median

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def _mad_sigma(vals, centre):
    if not vals:
        return 0.05
    devs = sorted(abs(v - centre) for v in vals)
    mad = devs[len(devs) // 2]
    return min(0.20, max(0.02, 1.4826 * mad))


def _split_active(ts, logs):
    """Return indices of active readings.

    Inactive periods log a low floor. In log space the floor is a tight
    cluster far below the active level, so a large gap in the lower part
    of the sorted logs marks the split. A large step inside the active
    series can look similar, so a split is only accepted when the lower
    cluster is much lower than the upper one and either it is very much
    lower (a floor at the start of a series, before any active reading)
    or its readings are interleaved in time with the upper cluster's
    (inactive periods recurring between active readings) -- a step's
    lower cluster is all before its upper cluster in time.
    """
    n = len(logs)
    srt = sorted(logs)
    if n < 4:
        return list(range(n))
    cands = []
    for i in range(n - 1):
        if i + 1 > int(0.7 * n):
            break
        gap = srt[i + 1] - srt[i]
        if gap > 0.4:
            cands.append((gap, i))
    cands.sort(reverse=True)
    for gap, i in cands:
        lo = srt[:i + 1]
        hi = srt[i + 1:]
        if len(lo) < 2 or len(hi) < 2:
            continue
        ratio = math.exp(median(lo)) / math.exp(median(hi))
        if ratio >= 0.35:
            continue
        cut = srt[i]
        lo_idx = [j for j in range(n) if logs[j] <= cut]
        hi_idx = [j for j in range(n) if logs[j] > cut]
        first_hi_t = min(ts[j] for j in hi_idx)
        inter = sum(1 for j in lo_idx if ts[j] > first_hi_t) / len(lo_idx)
        if ratio < 0.20 or inter >= 0.20:
            return hi_idx
    return list(range(n))


def _glitches(ts, ys):
    """Flag isolated single readings far from agreeing neighbours.

    A point is a glitch only when the points around it agree with each
    other and it deviates strongly from them, so steps, ramps and genuine
    sustained departures are never flagged. Neighbours across a long
    inactive gap do not count: the regime may have changed there.
    """
    n = len(ys)
    bad = [False] * n
    if n >= 3:
        diffs = sorted(ts[i + 1] - ts[i] for i in range(n - 1))
        gap_thr = max(4.0, 4.0 * diffs[len(diffs) // 2])
    else:
        gap_thr = 4.0
    for i in range(n):
        nb = []
        for k in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= k < n and abs(ts[k] - ts[i]) <= gap_thr:
                nb.append(ys[k])
        if len(nb) < 2:
            continue
        m = median(nb)
        spread = max(nb) - min(nb)
        if abs(ys[i] - m) > 0.5 and spread < 0.6:
            bad[i] = True
    return bad


def _run_med(vals, w):
    """Rolling median with window w (centred, truncated at the ends)."""
    n = len(vals)
    half = w // 2
    out = []
    for i in range(n):
        out.append(median(vals[max(0, i - half):min(n, i + half + 1)]))
    return out


def classify(ts, vs):
    n = len(ts)
    logs = [math.log(v) for v in vs]
    act_idx = _split_active(ts, logs)
    at = [ts[i] for i in act_idx]
    ay = [logs[i] for i in act_idx]
    na = len(at)
    if na == 0:
        return "insufficient_data", None
    # Rule A: fewer than 15 active readings (glitches count).
    if na < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days (glitch timestamps count).
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    bad = _glitches(at, ay)
    ct = [at[i] for i in range(na) if not bad[i]]
    cy = [ay[i] for i in range(na) if not bad[i]]
    nc = len(ct)
    if nc < 15:
        # After removing glitches there may be too few clean points to
        # judge anything, but A/B are judged on active readings; fall
        # through only if there is enough clean data to classify.
        if nc < 6:
            return "insufficient_data", None

    # Baseline: the densest narrow (0.12 log) cluster among the
    # earliest clean active readings, which a brief restart transient
    # or a short low dip cannot drag -- unless that cluster disagrees
    # with the trimmed median by more than 0.1 log, which means the
    # window is spread by a strong cycle and the cluster is just one
    # phase of it; then use the trimmed median instead.
    def _baseline(vals):
        if len(vals) < 3:
            return median(vals) if vals else 0.0
        srt = sorted(vals)
        tr = int(0.2 * len(vals))
        trim = median(srt[tr:len(vals) - tr] if len(vals) - 2 * tr >= 3
                      else srt)
        best = None  # (count, lo_index)
        j = 0
        for i in range(len(srt)):
            while srt[i] - srt[j] > 0.12:
                j += 1
            cnt = i - j + 1
            if best is None or cnt > best[0]:
                best = (cnt, j)
        cnt, jj = best
        if cnt >= max(4, int(0.3 * len(vals))):
            dens = median(srt[jj:jj + cnt])
            if abs(dens - trim) <= 0.1:
                return dens
        return trim

    k0 = min(20, max(6, nc // 3))
    k0 = min(k0, nc)
    base = _baseline(cy[:k0])

    def _sigma(vals):
        if len(vals) < 3:
            return 0.05
        diffs = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
        s_diff = _mad_sigma(diffs, median(diffs)) / math.sqrt(2.0)
        # Level wander from rolling medians, judged one-sidedly from
        # the readings below the median: upward transients must not
        # inflate it, while slow cycles still count.
        roll = _run_med(vals, 3)
        m = median(roll)
        below = [m - r for r in roll if r < m]
        s_lev = 1.4826 * median(below) if below else 0.05
        return min(0.08, max(0.02, max(s_diff, s_lev)))

    sigma = _sigma(cy[:k0])
    detect = max(0.12, 2.0 * sigma)
    onset_thr = max(0.12, 2.0 * sigma)

    # Segments: the clean active series split at long inactive gaps.
    # No window (detection, persistence, centred median) may straddle
    # a gap, or a transient after a restart would be smeared into the
    # readings before the gap.
    if nc >= 3:
        _sp = sorted(ct[i + 1] - ct[i] for i in range(nc - 1))
        gap_thr = max(4.0, 4.0 * _sp[len(_sp) // 2])
    else:
        gap_thr = 4.0
    seg = [0] * nc
    for i in range(1, nc):
        seg[i] = seg[i - 1] + (1 if ct[i] - ct[i - 1] > gap_thr else 0)

    def seg_vals(i, count):
        """cy[i:i+count] truncated at the segment boundary."""
        out = []
        for j in range(i, min(nc, i + count)):
            if j > i and seg[j] != seg[i]:
                break
            out.append(cy[j])
        return out

    # --- find a sustained departure -------------------------------------
    # Earliest index whose next 7 clean readings (same segment) are
    # clearly elevated AND whose readings a little later are still
    # elevated, so a brief restart transient (a few high readings
    # that decay) is not a departure.
    det = None
    for i in range(0, nc - 6):
        win = seg_vals(i, 7)
        if len(win) >= 5 and median(win) - base > detect:
            later = seg_vals(i + len(win), 7)
            if len(later) >= 3 and median(later) - base <= detect * 0.7:
                continue
            det = i
            break
    if det is None:
        # Tail-only departure: the last few readings are elevated.
        for i in range(nc - 2, max(1, nc - 7), -1):
            if median(cy[i:]) - base > detect and len(cy[i:]) >= 2:
                det = i
                break
    if det is None:
        return "no_change", None

    # Refine onset: the detection point is where the *following* seven
    # readings first look elevated, so for a gradual rise it sits days
    # before the true onset. Scan forward from it for the first reading
    # whose centred 5-point median (same segment) is clearly elevated;
    # that is the first genuinely elevated reading. If none clears the
    # threshold (a small step), fall back to the centre of the
    # detection window.
    def find_onset(det_i, base_v, thr):
        for j in range(det_i, min(nc, det_i + 15)):
            lo = j
            while lo > 0 and seg[lo - 1] == seg[j]:
                lo -= 1
            hi = j
            while hi + 1 < nc and seg[hi + 1] == seg[j]:
                hi += 1
            cm = median(cy[max(lo, j - 2):min(hi + 1, j + 3)])
            if cm - base_v > thr:
                t_f = ct[j]
                t_p = ct[j - 1] if j > 0 else ct[0]
                return j, (t_p + t_f) / 2.0 if j > 0 else t_f
        win_t = ct[det_i:min(nc, det_i + 7)]
        return det_i, median(win_t)

    k, onset = find_onset(det, base, onset_thr)
    # Recompute the baseline from the readings just before the onset
    # (same segment, last 14 days): the global early baseline can be
    # biased by a transient or a drift, while the local level is what
    # the step or rise actually departs from.
    if k >= 6:
        local = cy[max(0, k - 10):k]
        if len(local) >= 6 and ct[k] - ct[k - len(local)] <= 30.0:
            base_loc = median(local)
            dloc = [local[i + 1] - local[i]
                    for i in range(len(local) - 1)]
            sig_loc = (_mad_sigma(dloc, median(dloc)) / math.sqrt(2.0)
                       if dloc else sigma)
            sig2 = min(sigma, max(0.02, sig_loc))
            # Adopt the local level only for a modest correction; a
            # large jump means the window is already post-change.
            use_base = base_loc if abs(base_loc - base) <= 0.15 else base
            if sig2 < sigma or use_base != base:
                k2, onset2 = find_onset(det, use_base,
                                        max(0.12, 2.0 * sig2))
                # The refined baseline must still show the departure;
                # otherwise the local window was already post-change
                # (e.g. a late onset inside a plateau) -- revert.
                chk = cy[k2:min(nc, k2 + 7)]
                if (abs(onset2 - onset) <= 10.0 and chk
                        and median(chk) - use_base > max(0.12, 2.0 * sig2)):
                    base = use_base
                    sigma = sig2
                    detect = max(0.12, 2.0 * sig2)
                    onset_thr = max(0.12, 2.0 * sig2)
                    k, onset = k2, onset2

    # Re-anchor: if the readings just after the estimated onset are
    # no higher than the readings just before it, the detection fired
    # on a noise crest and the real departure is later (e.g. a step
    # after a flat stretch). Advance to the next index whose following
    # readings are elevated.
    for _ in range(3):
        first_post = cy[k:min(nc, k + 10)]
        pre_loc = cy[max(0, k - 10):k]
        if (not first_post or not pre_loc
                or median(first_post) - median(pre_loc) > 0.10):
            break
        nxt = None
        for j in range(k + 1, nc - 6):
            w = seg_vals(j, 7)
            if len(w) >= 5 and median(w) - base > detect:
                nxt = j
                break
        if nxt is None:
            break
        det = nxt
        k, onset = find_onset(det, base, onset_thr)

    t_first = ct[k]

    # Confirmation counts/spans, split at the estimated onset.
    pre_act = [t for t in at if t < onset]
    post_act = [t for t in at if t >= onset]
    n_pre = len(pre_act)
    n_post = len(post_act)
    span_pre = (pre_act[-1] - pre_act[0]) if n_pre >= 2 else 0.0
    span_post = (post_act[-1] - post_act[0]) if n_post >= 2 else 0.0

    post_y = cy[k:]
    pre_y = cy[:k]
    post_med = median(post_y) if post_y else base
    # Peak (rolling median) and late level of the post-onset segment.
    roll = _run_med(post_y, 5) if post_y else []
    d_peak = (max(roll) - base) if roll else 0.0
    # Late segment: readings in the last 40% of the post-onset span.
    if post_y:
        t_end = ct[-1]
        t_lo = t_first + 0.6 * (t_end - t_first)
        late = [cy[i] for i in range(k, nc) if ct[i] >= t_lo]
        if len(late) < 3:
            late = post_y[-3:]
        d_late = median(late) - base
    else:
        d_late = 0.0

    # Elevated run at the start of the post segment (consecutive clean
    # readings above the onset threshold).
    run = 0
    run_span = 0.0
    for j in range(len(post_y)):
        if post_y[j] - base > onset_thr:
            run += 1
        else:
            break
    if run >= 2:
        run_span = ct[k + run - 1] - ct[k]

    confirmed = (n_pre >= 6 and span_pre >= 10.0 and
                 n_post >= 7 and span_post >= 14.0)
    if not confirmed:
        # A brief elevated run that decays back to baseline is a restart
        # transient, not a change and not rule C.
        if run <= 4 and run_span < 3.0 and d_late < 0.12:
            return "no_change", None
        # A sustained peak that then recovers, but with too little
        # post-onset data to confirm, is ambiguous.
        if d_peak > detect and d_late < 0.45 * d_peak and run >= 5:
            return "insufficient_data", None
        # Elevated to the end with too few / too short post readings:
        # rule C (tail) or the ambiguous zone -> insufficient_data.
        if post_y and post_y[-1] - base > onset_thr:
            return "insufficient_data", None
        if post_med - base > detect * 0.7:
            return "insufficient_data", None
        return "no_change", None

    if d_peak < detect:
        return "no_change", None
    # Spike: peaks well above the level it ends at.
    if d_late < 0.45 * d_peak and (d_peak - d_late) > 0.15:
        # Restart transient, not a spike: the elevated run starts
        # right after a long inactive stretch, is highest at (or near)
        # its first reading, and decays from there.
        gap_before = ct[k] - ct[k - 1] if k > 0 else 0.0
        if gap_before >= 4.0 and run >= 3:
            fh = post_y[:max(1, run // 2)]
            sh = post_y[max(1, run // 2):run]
            if (sh and post_y[0] >= max(post_y[:run]) - 0.1
                    and median(sh) - base < 0.7 * (median(fh) - base)):
                return "no_change", None
        return "spike_recovery", onset
    # Trend of the post-onset segment: compare the middle third of the
    # post-onset span with the last third, both after any ramp has
    # settled. A plateau (even one with a mid-series overshoot hump)
    # is flat here; a rise keeps climbing into the last third.
    span = ct[-1] - t_first
    mid = [cy[i] for i in range(k, nc)
           if t_first + span / 3.0 <= ct[i] < t_first + 2.0 * span / 3.0]
    late3 = [cy[i] for i in range(k, nc) if ct[i] >= t_first + 2.0 * span / 3.0]
    if len(mid) >= 3 and len(late3) >= 3:
        trend = median(late3) - median(mid)
    else:
        trend = 0.0
    if trend > 0.12:
        return "sustained_rise", onset
    return "step_stable", onset


def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.loads(f.read())
    ts = [float(x) for x in data["timestamps"]]
    vs = [float(x) for x in data["values"]]
    label, onset = classify(ts, vs)
    if onset is not None:
        onset = min(max(onset, ts[0]), ts[-1])
    out = {"label": label, "onset_time": onset}
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps(out) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        try:
            process_file(os.path.join(in_dir, fn),
                         os.path.join(out_dir, stem + ".out"))
        except Exception:
            # Never lose a case to a crash: fall back to no_change.
            try:
                with open(os.path.join(out_dir, stem + ".out"),
                          "w", encoding="utf-8") as f:
                    f.write(json.dumps({"label": "no_change",
                                        "onset_time": None}) + "\n")
            except Exception:
                pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
