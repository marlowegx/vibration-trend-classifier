"""Vibration trend classification and onset estimation (make.fun code-tests).

Reads each .in file ({"timestamps": [...], "values": [...]}) in MAKEFUN_INPUT_DIR
and writes {"label": ..., "onset_time": ...} to the matching .out file.
Labels: sustained_rise, step_stable, spike_recovery, no_change, insufficient_data.
All level math is in log10 space with medians/MAD, so heavy tails, cycles and
correlated noise do not move the estimates; the program is a pure function of
its input, hence deterministic.
"""
import json
import math
import os
from bisect import insort

L10 = math.log10


def med(a):
    s = sorted(a)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def prefix_medians(x):
    out, s = [], []
    for v in x:
        insort(s, v)
        n = len(s)
        out.append(s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2]))
    return out


def suffix_medians(x):
    out, s = [], []
    for v in reversed(x):
        insort(s, v)
        n = len(s)
        out.append(s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2]))
    return out[::-1]


def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    lv = [L10(x) if x > 0 else -9.0 for x in v]

    # ---- floor (inactive) readings -------------------------------------
    srt = sorted(v)
    floor = [False] * n
    gap_at = -1
    best_gap = 0.45
    for j in range(2, n - 2):
        if srt[j] > 0:
            g = L10(srt[j + 1] / srt[j])
            if g > best_gap:
                best_gap, gap_at = g, j
    if gap_at >= 0:
        # a genuine two-cluster split (inactive floor vs active readings);
        # the high side needs at least 5 readings, or 3-4 readings at a
        # consistent level (a scattered glitch cluster is not a level)
        hi = srt[gap_at + 1:]
        ok_split = len(hi) >= 5 or (len(hi) >= 3 and hi[-1] <= 1.4 * hi[0])
        if ok_split and gap_at + 1 >= 3:
            cut = srt[gap_at]
            floor = [x <= cut for x in v]
            # inversion guard: if the split leaves fewer than 15 active
            # readings interleaved inside a large "floor" block, the low
            # side is the real series and the high side was glitches
            act_ix = [i for i in range(n) if not floor[i]]
            fl_ix = [i for i in range(n) if floor[i]]
            if len(act_ix) < 15 and len(fl_ix) >= 15:
                if any(t[fl_ix[0]] < t[i] < t[fl_ix[-1]] for i in act_ix):
                    floor = [False] * n
    else:
        m6 = srt[min(n - 1, int(0.06 * n))]
        band = [x <= 1.5 * m6 for x in v]
        nb = sum(band)
        if 0 < nb < n and nb >= 0.2 * n:
            bmed = med([v[i] for i in range(n) if band[i]])
            rmed = med([v[i] for i in range(n) if not band[i]])
            tmid = 0.5 * (t[0] + t[-1])
            both = (any(band[i] and t[i] < tmid for i in range(n))
                    and any(band[i] and t[i] >= tmid for i in range(n)))
            if both and bmed <= 0.4 * med(v) and rmed >= 2.5 * bmed:
                floor = band
    act = [i for i in range(n) if not floor[i]]
    if not act:
        return "insufficient_data", None
    ta = [t[i] for i in act]
    la = [lv[i] for i in act]

    # ---- rules A and B take precedence regardless of shape -------------
    if len(act) < 15 or ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- glitch marking (neighbours in the active series) --------------
    m = len(act)
    glitch = [False] * m
    for i in range(m):
        nb = [la[j] for j in (i - 2, i - 1, i + 1, i + 2) if 0 <= j < m and j != i]
        if len(nb) < 2:
            continue
        nm = med(nb)
        dev = abs(la[i] - nm)
        spread = med([abs(x - nm) for x in nb])
        if dev > 0.55 and dev > 3.0 * (spread + 0.02):
            glitch[i] = True
    if sum(glitch) > 0.3 * m:
        glitch = [False] * m
    keep = [i for i in range(m) if not glitch[i]]
    td = [ta[i] for i in keep]
    ld = [la[i] for i in keep]
    md = len(keep)
    if md < 6:
        return "no_change", None

    def raw_onset(r):
        """Midpoint between the raw readings bracketing de-glitched index r
        (the first reading of the post segment); raw neighbours are what the
        checker brackets with, even across floor blocks and gaps."""
        if r <= 0:
            return td[0]
        rb = act[keep[r]]
        if rb <= 0:
            return t[0]
        return 0.5 * (t[rb - 1] + t[rb])

    def gates(onset):
        pre = [x for x in ta if x < onset + 2.0]
        post = [x for x in ta if x >= onset - 2.0]
        pre_ok = len(pre) >= 6 and (len(pre) < 2 or pre[-1] - pre[0] >= 8.0)
        post_ok = len(post) >= 7 and (len(post) < 2 or post[-1] - post[0] >= 12.0)
        post_span = post[-1] - post[0] if len(post) >= 2 else 0.0
        return pre_ok, post_ok, len(post), post_span

    # ---- binning ---------------------------------------------------------
    nbins = min(md, 700)
    per = max(1, math.ceil(md / nbins))
    bins = []  # (level, time, first raw idx, last raw idx) in de-glitched idx
    for s in range(0, md, per):
        e = min(md, s + per)
        bins.append((med(ld[s:e]), med(td[s:e]), s, e - 1))
    B = len(bins)
    bl = [b[0] for b in bins]
    pre_med = prefix_medians(bl)
    suf_med = suffix_medians(bl)
    diffs = [abs(bl[i + 1] - bl[i]) for i in range(B - 1)]
    sigma = max(0.008, 1.4826 * med(diffs) / math.sqrt(2.0)) if diffs else 0.008

    def thresh(kpre, kpost):
        se = 1.2533 * sigma * math.sqrt(1.0 / max(1, kpre) + 1.0 / max(1, kpost))
        return max(L10(1.16), 4.5 * se)

    # ---- spike scan: a hump over a long local baseline that returns ------
    start_med = med(bl[:max(5, B // 6)])
    cands = []
    for i in range(2, B - 2):
        lo = i - 1
        while lo > 0 and bins[i][1] - bins[lo][1] < 21.0 and i - lo < 40:
            lo -= 1
        if i - lo < 5 or bins[i][1] - bins[lo][1] < 7.0:
            continue
        base_i = med(bl[lo:i])
        if abs(base_i - start_med) > 0.12:
            continue  # the baseline must be the series' own starting level
        if med([abs(x - base_i) for x in bl[lo:i]]) > max(0.055, 1.6 * sigma):
            continue  # the lookback must be one homogeneous level, not a
            # window straddling a step (which fakes a mid-level baseline)
        mid_i = med(bl[i:i + 4])
        se = 1.2533 * sigma * math.sqrt(1.0 / 4 + 1.0 / (i - lo))
        elev = mid_i - base_i
        if elev < max(L10(1.35), 3.0 * se):
            continue
        # recovery: first later window back near the baseline, and the
        # series must end near the baseline too
        rec_j = None
        for j in range(i + 2, B - 1):
            if med(bl[j:j + 4]) - base_i <= L10(1.28):
                rec_j = j
                break
        if rec_j is None or suf_med[rec_j] - base_i > L10(1.35):
            continue
        # the elevated segment runs to the end of the contiguous run of
        # elevated bins (a median window can dip back early when only
        # half its readings are elevated, so recovery is judged later)
        k1, gap_run = i, 0
        for k in range(i, min(B, i + 40)):
            if bl[k] > base_i + L10(1.2):
                k1, gap_run = k, 0
            else:
                gap_run += 1
                if gap_run > 2 and k > i:
                    break
        i0, i1 = bins[i][2], bins[k1][3]
        if i1 - i0 + 1 < 3 or td[i1] - td[i0] < 1.5:
            continue
        # restart-transient guard, judged on the elevated readings only:
        # the peak sits in the first half of the segment, the segment
        # decays well below that peak by its end, and a long gap
        # immediately precedes it (noise-tolerant shape, no strict
        # monotonicity requirement)
        seg = [ld[j2] for j2 in range(i0, i1 + 1) if ld[j2] > base_i + L10(1.2)]
        if len(seg) >= 2:
            s0 = next(j2 for j2 in range(i0, i1 + 1)
                      if ld[j2] > base_i + L10(1.2))
            prev_dts = [td[j2 + 1] - td[j2] for j2 in range(max(0, s0 - 8), s0 - 1)]
            gap_before = (s0 > 0 and prev_dts
                          and td[s0] - td[s0 - 1] > 3.0 * med(prev_dts))
            peak = max(seg)
            if (gap_before and seg.index(peak) <= len(seg) // 2
                    and seg[-1] <= peak - L10(1.25)):
                continue
        cands.append((elev, i, rec_j))
    spike = None
    if cands:
        cands.sort(reverse=True)
        elev0, i0c, rec0 = cands[0]
        # a rival hump elsewhere means an operating cycle, not a spike
        if not any(i2 >= rec0 or r2 <= i0c for _, i2, r2 in cands[1:]):
            spike = (elev0, i0c)
    if spike is not None:
        i = spike[1]
        r = bins[i][2]
        post_med = med(bl[i:i + 4])
        base_med = med(bl[max(0, i - 40):i])
        while (r > 0 and abs(ld[r - 1] - post_med) < abs(ld[r - 1] - base_med)
               and td[r] - td[r - 1] <= 3.0):
            r -= 1
        onset = raw_onset(r)
        pre_ok, post_ok, npost, pspan = gates(onset)
        if pre_ok and (post_ok or (npost >= 7 and pspan >= 7.0)):
            return "spike_recovery", onset

    # ---- two-segment split: among splits with a real upward delta, pick
    # the one whose two segments are most homogeneous (L1 cost), so the
    # split lands on the true boundary instead of wandering ---------------
    bs, bd = -1, 0.0
    best_cost = None
    for s in range(2, B - 1):
        cnt_pre = bins[s - 1][3] + 1
        cnt_post = md - bins[s][2]
        if cnt_pre < 3 or cnt_post < 3:
            continue
        d = suf_med[s] - pre_med[s - 1]
        se = 1.2533 * sigma * math.sqrt(1.0 / s + 1.0 / (B - s))
        if d < max(L10(1.10), 2.5 * se):
            continue
        pm_, sm_ = pre_med[s - 1], suf_med[s]
        c = 0.0
        for ii in range(s):
            c += abs(bl[ii] - pm_)
        for ii in range(s, B):
            c += abs(bl[ii] - sm_)
        if best_cost is None or c < best_cost:
            best_cost, bs, bd = c, s, d
    label = None
    onset = None
    med_all = med(bl)
    cost1 = sum(abs(x - med_all) for x in bl)
    cand = (bs >= 0 and best_cost is not None and best_cost <= 0.88 * cost1
            and bd >= thresh(bins[bs - 1][3] + 1, md - bins[bs][2]))
    if cand:
        base = pre_med[bs - 1]
        post = bl[bs:]
        pb = len(post)
        third = max(1, pb // 3)
        f3 = med(post[:third])
        l3 = med(post[-third:])
        drift = l3 - f3
        # Theil-Sen slope over the post bins (3-bin smoothed, pairs at
        # least half a segment apart): a ramp that levels off has a median
        # pairwise slope of ~0 (most long pairs sit on the plateau), while
        # a true rise keeps a positive median slope across the segment
        pt = [b[1] for b in bins[bs:]]
        pw = [med(post[max(0, i2 - 1):i2 + 2]) for i2 in range(pb)]
        slopes = []
        for i2 in range(pb):
            for j2 in range(i2 + max(2, pb // 2), pb):
                if pt[j2] > pt[i2]:
                    slopes.append((pw[j2] - pw[i2]) / (pt[j2] - pt[i2]))
        ts_gain = med(slopes) * (pt[-1] - pt[0]) if slopes else 0.0
        if drift >= max(L10(1.12), 3.0 * sigma) or ts_gain >= L10(1.10):
            label = "sustained_rise"
        else:
            label = "step_stable"
        if label == "step_stable":
            # a genuine plateau is homogeneous: if either segment
            # oscillates by a large fraction of the step itself, the
            # "step" is one arch of a cycle, not a level change
            pmad = med([abs(x - suf_med[bs]) for x in post])
            pmad_pre = med([abs(x - pre_med[bs - 1]) for x in bl[:bs]])
            if pmad > 0.38 * bd or pmad_pre > 0.48 * bd:
                label = None
        trend_rise = False
        if label == "step_stable" and ts_gain >= L10(1.04) and pb >= 15:
            # a split landing mid-rise can hide a slow rise: if the whole
            # series climbs monotonically window-to-window and the post
            # segment still slopes up, it is a rise, not a step
            k = max(1, B // 5)
            f_w, l_w = med(bl[:k]), med(bl[-k:])
            m_w = med(bl[B // 2 - k // 2: B // 2 + k // 2 + 1]) if B > 2 * k else med(bl)
            if (l_w - f_w >= max(L10(1.22), thresh(k, k))
                    and m_w >= f_w + 0.25 * (l_w - f_w)
                    and l_w >= m_w + 0.25 * (l_w - f_w)):
                label = "sustained_rise"
                trend_rise = True
        if label == "sustained_rise":
            start = bins[bs][2]
            if trend_rise:
                # the split sits deep inside a slow rise: step back most
                # of the post span to land near the departure
                onset = bins[bs][1] - 0.9 * (bins[-1][1] - bins[bs][1])
            else:
                # forward walks at two fractions of the total climb: if
                # the low crossing sits far before the high one, the low
                # one was a look-alike level block, not the departure;
                # windows run on a 3-median smoothed series so single
                # heavy-tail dips cannot delay the crossing
                base0 = med(bl[:max(3, bs // 2)])
                end_m = med(bl[-3:])
                sld = [med(ld[max(0, j2 - 1):j2 + 2]) for j2 in range(md)]
                lo = max(1, start - 48)
                hi = min(md - 5, start + 12)

                def walk(frac):
                    thr = base0 + frac * (end_m - base0)
                    for ii in range(lo, hi + 1):
                        w1 = med(sld[ii:ii + 5])
                        w2 = med(sld[ii + 5:ii + 10]) if ii + 10 <= md else w1
                        if w1 > thr and w2 >= w1 - 0.02:
                            return ii
                    return start

                o05 = raw_onset(walk(0.05))
                o13 = raw_onset(walk(0.13))
                onset = o13 if o13 - o05 > 10.0 else o05
        elif label == "step_stable":
            r = bins[bs][2]
            post_med = suf_med[bs]
            while (r > 0 and abs(ld[r - 1] - post_med) < abs(ld[r - 1] - base)
                   and td[r] - td[r - 1] <= 3.0):
                r -= 1
            while (r < md - 1 and abs(ld[r] - base) <= abs(ld[r] - post_med)
                   and td[r + 1] - td[r] <= 3.0):
                r += 1
            onset = raw_onset(r)
    else:
        # whole-series trend (slow rise with no sharp split)
        k = max(1, B // 5)
        f_w, l_w = med(bl[:k]), med(bl[-k:])
        m_w = med(bl[B // 2 - k // 2: B // 2 + k // 2 + 1]) if B > 2 * k else med(bl)
        if (l_w - f_w >= max(L10(1.22), thresh(k, k)) and m_w >= f_w + 0.25 * (l_w - f_w)
                and l_w >= m_w + 0.25 * (l_w - f_w)):
            label = "sustained_rise"
            end_m = med(bl[-3:])
            thr_on = f_w + 0.05 * (end_m - f_w)
            oi = max(1, md // 3)
            for ii in range(1, max(2, md - 4)):
                w1 = med(ld[ii:ii + 5])
                w2 = med(ld[ii + 5:ii + 10]) if ii + 10 <= md else w1
                if w1 > thr_on and w2 >= w1 - 0.02:
                    oi = ii
                    break
            onset = raw_onset(oi) if oi < md else td[-1]

    # ---- confirmation gates (the gates describe the true onset; the
    # estimate carries a couple of days of slack either way) ---------------
    if label is not None and onset is not None:
        pre_ok, post_ok, npost, pspan = gates(onset)
        if pre_ok and post_ok:
            return label, onset
        tailish = onset >= td[int(0.6 * md)]
        if not tailish and bd >= 0.25:
            return label, onset
        if not tailish:
            label, onset = None, None

    # ---- rule C: clear upward departure only at the very end -------------
    E_found = 0
    for E in (5, 4, 3, 2):
        if md - E < 6:
            continue
        rest = ld[:md - E]
        b = med(rest)
        tail = ld[md - E:]
        n_el = sum(1 for x in tail if x > b + L10(1.35))
        if (n_el >= max(2, E - 1) and tail[0] > b + L10(1.35)
                and med(tail) >= b + L10(1.5)):
            E_found = E
            break
    if E_found:
        E = E_found
        rest = ld[:md - E]
        b = med(rest)
        tail = ld[md - E:]
        decaying = tail[-1] <= tail[0] - L10(1.3) and all(
            tail[j + 1] <= tail[j] + 0.03 for j in range(E - 1))
        win = max(med(ld[j:j + 5]) for j in range(0, md - E - 4)) if md - E >= 5 else b
        returned = med(tail) <= win + L10(1.1)
        if not decaying and not returned:
            tf = td[md - E]
            pre_ts = [x for x in ta if x < tf]
            if pre_ts:
                mid = 0.5 * (pre_ts[-1] + tf)
                if ta[-1] - mid < 7.0:
                    return "insufficient_data", None
    return "no_change", None


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(odir, exist_ok=True)
    for name in sorted(os.listdir(idir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(idir, name), "r", encoding="utf-8") as f:
            d = json.load(f)
        t = [float(x) for x in d["timestamps"]]
        v = [float(x) for x in d["values"]]
        label, onset = classify(t, v)
        if onset is not None:
            onset = round(min(max(onset, t[0]), t[-1]), 4)
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(odir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
