import json, math, sys, bisect
from statistics import median

"""Vibration trend classification and onset estimation.

Design (all work in log10 amplitude, where multiplicative changes are shifts):
- Inactive floor readings sit ~1 dex below the active baseline, so the
  lowest sorted gap >= 0.68 dex separates them; glitches are short low
  runs (<= 2 readings) that still count as active timestamps for rules A/B.
- A confirmed change needs >= 15 active readings spanning >= 14 days, with
  >= 6 readings spanning >= 10 days before onset and >= 7 spanning >= 14
  days after it; anything short of that is insufficient_data (rules A/B/C).
- Two operating levels are handled by 2-means on raw values: when the
  readings split into two levels present through time, the low mode is
  shifted up by the separation before any trend is estimated.
- Change points come from exhaustive L2 scans on binned medians (step:
  flat+flat, rise: flat+line, spike: pre/elevated/recovered), each
  candidate validated against a no-change model and against the
  confirmation minima, then refined on the raw series by a local
  two-level break search; a rise onset is the first sustained crossing
  of 10% of the fitted rise, extrapolated back along the early slope.
- A spike must recover toward the pre level and sustain (not decay), a
  step must persist, a rise must keep climbing; a lone late departure of
  2-5 readings is insufficient_data under rule C, not a change.
"""

def q(a, p):
    a = sorted(a)
    if not a: return 0.0
    i = (len(a)-1)*p; lo = int(i); hi = min(lo+1, len(a)-1)
    return a[lo] + (a[hi]-a[lo])*(i-lo)

def med(a): return median(a)

def solve(t, v):
    y = [math.log10(x) for x in v]
    n = len(t)
    # ---- floor split: lowest sorted gap >= 0.68 dex ----
    s = sorted(y); thr = None
    for i in range(n-1):
        if s[i+1]-s[i] >= 0.68 and n-(i+1) >= 4:
            thr = (s[i]+s[i+1])/2.0; break
    act = [i for i in range(n) if thr is None or y[i] > thr]
    low = [i for i in range(n) if thr is not None and y[i] <= thr]
    aset = set(act); glitch = []
    if low:
        runs = []; cur = [low[0]]
        for k in range(1, len(low)):
            prev = low[k-1]
            between = any(prev < j < low[k] for j in act)
            if between: runs.append(cur); cur = [low[k]]
            else: cur.append(low[k])
        runs.append(cur)
        for r in runs:
            if len(r) <= 2:
                t0, t1 = t[r[0]], t[r[-1]]
                if any(abs(t[j]-t0) <= 6 or abs(t[j]-t1) <= 6 for j in act):
                    glitch.extend(r)
    at = sorted([t[i] for i in act] + [t[i] for i in glitch])
    if len(at) < 15 or (at[-1]-at[0]) < 14:
        return ("insufficient_data", None)
    # ---- bimodal operating levels? 2-means on RAW active values; each mode must
    # recur in >=3 of 4 time windows (a trend/step splits by time, modes by level) ----
    ay = [y[i] for i in act]; at2 = [t[i] for i in act]
    c1, c2 = q(ay, 0.25), q(ay, 0.75)
    for _ in range(20):
        a1 = [x for x in ay if abs(x-c1) <= abs(x-c2)]
        a2 = [x for x in ay if abs(x-c1) > abs(x-c2)]
        if not a1 or not a2: break
        n1, n2 = med(a1), med(a2)
        if abs(n1-c1) < 1e-9 and abs(n2-c2) < 1e-9: c1, c2 = n1, n2; break
        c1, c2 = n1, n2
    lo_c, hi_c = min(c1, c2), max(c1, c2)
    sep = hi_c - lo_c
    if 0.25 <= sep <= 0.75:
        lab_lo = [abs(x-lo_c) <= abs(x-hi_c) for x in ay]
        sh_lo = sum(lab_lo)/len(ay)
        if 0.15 <= sh_lo <= 0.85:
            t0, t1 = at2[0], at2[-1]
            ok = True
            for lab in (True, False):
                wins = 0
                for w in range(4):
                    a_, b_ = t0 + w*(t1-t0)/4.0, t0 + (w+1)*(t1-t0)/4.0
                    cnt = sum(1 for k in range(len(ay)) if lab_lo[k] == lab and a_ <= at2[k] < b_)
                    if cnt >= 2: wins += 1
                if wins < 3: ok = False; break
            if ok:
                ay = [x + sep if l else x for x, l in zip(ay, lab_lo)]
    # ---- deglitch: median filter window 5 on (collapsed) active ----
    fy = [med(ay[max(0,i-2):i+3]) for i in range(len(ay))]
    ly = fy[:]
    diffs = [abs(ly[i+1]-ly[i]) for i in range(len(ly)-1)]
    sig = max(0.01, min(0.30, 1.4826*med(diffs)/math.sqrt(2))) if diffs else 0.01
    base = q(ly, 0.6)
    # ---- transient exclusion: elevated run after >=7d gap that decays or is short ----
    drop = set(); thr_e = base + max(0.07, 4*sig)
    i = 0
    while i < len(ly):
        if ly[i] > thr_e:
            j = i
            while j < len(ly) and ly[j] > thr_e: j += 1
            run = list(range(i, j))
            gap_before = (at2[run[0]] - at2[run[0]-1]) if run[0] > 0 else 0
            decays = len(run) >= 2 and ly[run[-1]] <= ly[run[0]] - 0.05
            short = (at2[run[-1]] - at2[run[0]]) < 3 and len(run) <= 5
            if gap_before >= 7 and (decays or short): drop.update(run)
            i = j
        else: i += 1
    keep = [k for k in range(len(ly)) if k not in drop]
    if len(keep) >= 15:
        ly = [ly[k] for k in keep]; tt = [at2[k] for k in keep]
    else:
        tt = at2
    span = tt[-1]-tt[0]
    # ---- binning helper ----
    def make_bins(w):
        bins = {}
        for a, b in zip(tt, ly):
            bins.setdefault(int((a-tt[0])//w), []).append((a, b))
        bt, bl, bc = [], [], []
        for k in sorted(bins):
            vs = bins[k]
            bt.append(med([a for a, _ in vs])); bl.append(med([b for _, b in vs])); bc.append(len(vs))
        return bt, bl, bc
    w1 = max(2.0, span/110.0)
    bt, bl, bc = make_bins(w1)
    B = len(bt)
    w2 = max(1.0, span/300.0)
    bt2, bl2, bc2 = make_bins(w2)
    B2 = len(bt2)
    # ---- scan machinery (L2, prefix sums) ----
    def scanner(bt_, bl_, bc_):
        B_ = len(bt_)
        ps = [0.0]; ps2 = [0.0]; pt = [0.0]; pt2 = [0.0]; ptb = [0.0]
        for x, b in zip(bt_, bl_):
            ps.append(ps[-1]+b); ps2.append(ps2[-1]+b*b)
            pt.append(pt[-1]+x); pt2.append(pt2[-1]+x*x); ptb.append(ptb[-1]+x*b)
        def cost(a, b):
            k = b-a
            if k <= 0: return 0.0
            s1 = ps[b]-ps[a]; s2 = ps2[b]-ps2[a]
            c = s2 - s1*s1/k
            return c if c > 0 else 0.0
        def linecost(a, b):
            k = b-a
            if k < 2: return cost(a, b)
            sx = pt[b]-pt[a]; sx2 = pt2[b]-pt2[a]; sy = ps[b]-ps[a]
            sxy = ptb[b]-ptb[a]; syy = ps2[b]-ps2[a]
            den = k*sx2 - sx*sx
            if abs(den) < 1e-12: return cost(a, b)
            rss = syy - sy*sy/k - ((k*sxy - sx*sy)**2)/(k*den)
            return rss if rss > 0 else 0.0
        def valid(s, e=None):
            # split at bin s (pre [0,s), post [s,B_)); e optional for spike recovery start
            ts = bt_[s] if s < B_ else bt_[-1]
            i0 = bisect.bisect_left(tt, ts)
            pre_n = i0; post_n = len(tt)-i0
            if pre_n < 6 or post_n < 7: return False
            if tt[i0-1]-tt[0] < 10: return False
            if tt[-1]-tt[i0] < 14: return False
            return True
        return B_, cost, linecost, valid
    B_, cost, linecost, valid = scanner(bt, bl, bc)
    noch = cost(0, B_)
    best_step = (1e18, None); best_rise = (1e18, None)
    for s in range(1, B_):
        if not valid(s): continue
        c = cost(0, s) + cost(s, B_)
        if c < best_step[0]: best_step = (c, s)
        c2 = cost(0, s) + linecost(s, B_)
        if c2 < best_rise[0]: best_rise = (c2, s)
    # spike scan on fine bins
    B2_, cost2, _, valid2 = scanner(bt2, bl2, bc2)
    best_spike = (1e18, None, None)
    for s in range(1, B2_):
        if not valid2(s): continue
        for e in range(s+1, B2_):
            if sum(bc2[e:]) < 3: continue
            if bt2[e]-bt2[s] < 1.5: continue
            c = cost2(0, s) + cost2(s, e) + cost2(e, B2_)
            if c < best_spike[0]: best_spike = (c, s, e)
    noch2 = cost2(0, B2_)
    cand = []
    if best_step[1] is not None: cand.append((best_step[0], 'step', best_step[1], None, bt, bl, noch))
    if best_rise[1] is not None: cand.append((best_rise[0], 'rise', best_rise[1], None, bt, bl, noch))
    if best_spike[1] is not None: cand.append((best_spike[0], 'spike', best_spike[1], best_spike[2], bt2, bl2, noch2))
    cand.sort(key=lambda z: z[0])
    import os
    label = "no_change"; coarse_t = None; kind = None
    if cand:
        for c0, kind, s, e, btx, blx, nch in cand:
            if nch <= 0: continue
            impr = 1 - c0/nch
            if impr < 0.15: continue
            if kind == 'spike':
                pre_lev = q([yy for tt2, yy in zip(tt, ly) if tt2 < btx[s]], 0.6)
                elev = q([yy for tt2, yy in zip(tt, ly) if btx[s] <= tt2 < btx[e]], 0.6)
                rec = q([yy for tt2, yy in zip(tt, ly) if tt2 >= btx[e]], 0.6)
                D = elev - pre_lev
                # a spike sustains its elevation; a restart transient decays
                # monotonically from the first reading: reject a decaying bump
                _ev = [yy for tt2, yy in zip(tt, ly) if btx[s] <= tt2 < btx[e]]
                _dec = False
                if len(_ev) >= 4:
                    _k = max(1, int(0.4*len(_ev)))
                    if med(_ev[:_k]) - med(_ev[-_k:]) > max(0.12, 0.4*D):
                        _dec = True
                if D >= 0.07 and not _dec and abs(rec - pre_lev) <= max(0.08, 0.30*D):
                    label = "spike_recovery"; coarse_t = btx[s]; break
            elif kind == 'rise':
                post_t = btx[s:]; post_y = blx[s:]
                if len(post_t) >= 2:
                    k = len(post_t); mx = sum(post_t)/k; my = sum(post_y)/k
                    den = sum((x-mx)**2 for x in post_t)
                    slope = sum((x-mx)*(yy-my) for x, yy in zip(post_t, post_y))/den if den else 0
                    total = slope*(post_t[-1]-post_t[0])
                else: slope = 0; total = 0
                pre_lev_r = q([yy for tt2, yy in zip(tt, ly) if tt2 < btx[s]], 0.6)
                post_r = [(tt2, yy) for tt2, yy in zip(tt, ly) if tt2 >= btx[s]]
                end_lev_r = q([yy for tt2, yy in post_r if tt2 >= post_r[-1][0]-0.25*(post_r[-1][0]-post_r[0][0])], 0.6) if post_r else pre_lev_r
                dr = end_lev_r - pre_lev_r
                sup = (sum(1 for tt2, yy in post_r if yy > pre_lev_r + 0.3*dr)/len(post_r)) if post_r and dr > 0 else 0
                if total >= 0.10 and slope >= 0.0008 and dr >= 0.10 and sup >= 0.35:
                    label = "sustained_rise"; coarse_t = btx[s]; break
            else:
                D = abs(med(blx[s:]) - med(blx[:s]))
                if D >= 0.07:
                    label = "step_stable"; coarse_t = btx[s]; break
    if label == "no_change":
        r = check_c(tt, ay, at, sig, base)
        if r[0]: return r
        return ("no_change", None)
    # ---- shape classification from raw ly segments (step vs rise only;
    # a validated spike from the scan is kept as-is) ----
    if kind == 'spike':
        label = "spike_recovery"
        onset = refine(tt, ly, coarse_t, label)
        return (label, onset)
    pre_vals = [yy for tt2, yy in zip(tt, ly) if tt2 < coarse_t]
    post = [(tt2, yy) for tt2, yy in zip(tt, ly) if tt2 >= coarse_t]
    if len(post) < 7 or len(pre_vals) < 6:
        r = check_c(tt, ay, at, sig, base)
        if r[0]: return r
        return ("no_change", None)
    pre_lev = q(pre_vals, 0.6)
    early = [yy for tt2, yy in post if tt2 <= post[0][0]+10]
    late = [yy for tt2, yy in post if tt2 >= post[-1][0]-14]
    e_lev = q(early, 0.75) if early else pre_lev
    l_lev = q(late, 0.75) if late else pre_lev
    D = e_lev - pre_lev
    q1 = max(1, len(post)//4)
    end_lev = q([yy for _, yy in post[-q1:]], 0.6); start_lev = q([yy for _, yy in post[:q1]], 0.6)
    if D >= 0.07 and abs(l_lev - pre_lev) <= max(0.08, 0.30*D):
        label = "spike_recovery"
    elif (l_lev - e_lev) >= 0.08 or (end_lev - start_lev) >= 0.12:
        label = "sustained_rise"
    else:
        label = "step_stable"
    onset = refine(tt, ly, coarse_t, label)
    return (label, onset)

def check_c(tt, ty, at, sig, base):
    thr_e = base + max(0.07, 4*sig)
    i = len(ty)-1; cnt = 0
    while i >= 0 and ty[i] > thr_e:
        cnt += 1; i -= 1
    if cnt < 2 or cnt > 5: return (None, None)
    first_tail = tt[i+1]; last_active = at[-1]
    pre_times = [a for a in at if a < first_tail]
    if not pre_times: return (None, None)
    mid = (pre_times[-1] + first_tail)/2.0
    if last_active - mid >= 7: return (None, None)
    tail = ty[i+1:]
    if len(tail) >= 2 and tail[-1] <= tail[0] - max(0.05, 2*sig):
        return (None, None)
    tail_lev = med(tail)
    pre_vals = ty[:i+1]
    if pre_vals:
        mx = max([q(pre_vals[k:k+10], 0.6) for k in range(0, len(pre_vals), 10)] or [base])
        if tail_lev <= mx + max(0.05, 2*sig):
            return (None, None)
    return ("insufficient_data", None)

def rise_onset(tt, ty, t_on):
    # Onset of a rise: first sustained crossing of pm + 10% of the total rise,
    # corrected back by (0.10*D)/early-slope. The fit window starts at the
    # crossing (near the true onset), so the local early slope -- not a slope
    # averaged over the whole rise -- sets the correction. That handles
    # accelerating (convex) and decelerating (concave) rises alike.
    post = [(a, b) for a, b in zip(tt, ty) if a >= t_on]
    pre = [b for a, b in zip(tt, ty) if a < t_on]
    if len(post) < 8 or len(pre) < 6: return None
    pm0 = q(pre, 0.6)
    t_end = post[-1][0]
    end_lev = q([b for a, b in post if a >= t_end-0.25*(t_end-post[0][0])], 0.6)
    dr0 = end_lev - pm0
    if dr0 < 0.10:
        return None
    w = 2.0
    bins = {}
    for a, b in zip(tt, ty):
        bins.setdefault(int((a-tt[0])//w), []).append((a, b))
    bk = sorted(bins)
    bt_ = [med([a for a, _ in bins[k]]) for k in bk]
    bl_ = [med([b for _, b in bins[k]]) for k in bk]
    sm_ = [med(bl_[max(0, i-1):i+2]) for i in range(len(bl_))]
    def cross(thr, lo, hi, tol=0.0):
        for i in range(len(bt_)):
            if bt_[i] < lo or bt_[i] > hi: continue
            if sm_[i] < thr: continue
            nxt = [sm_[j] for j in range(len(bt_)) if bt_[i] <= bt_[j] <= bt_[i]+10]
            if not nxt: continue
            ok = sum(1 for x in nxt if x >= thr - tol)
            if ok >= 0.6*len(nxt) and nxt[-1] >= thr - tol:
                return bt_[i]
        return None
    tc0 = cross(pm0 + 0.15*dr0, t_on-20, t_on+25)
    if tc0 is None: return None
    near = [sm_[j] for j in range(len(bt_)) if bt_[j] < tc0]
    pm = q(near, 0.6) if len(near) >= 3 else pm0
    dr = end_lev - pm
    if dr < 0.10: return None
    _pre_sm = [sm_[j] for j in range(len(bt_)) if bt_[j] < tc0]
    _sig_lev = 1.4826*med([abs(x - med(_pre_sm)) for x in _pre_sm]) if len(_pre_sm) >= 3 else 0.03
    tc10 = cross(pm + max(0.10*dr, 1.5*_sig_lev), t_on-25, t_on+25, tol=max(0.01, 0.5*_sig_lev))
    if tc10 is None: return None
    # early slope over the shortest window whose slope is significant
    # (a slow-starting rise has no measurable slope in the first 10 days)
    sl = None
    for W in (10, 18, 30, 45):
        fit = [(a, b) for a, b in post if tc10 <= a <= tc10+W and b >= pm + 0.15*dr]
        if len(fit) < 5: continue
        k = len(fit); mx = sum(a for a, _ in fit)/k; my = sum(b for _, b in fit)/k
        den = sum((a-mx)**2 for a, _ in fit)
        if den <= 0: continue
        s1 = sum((a-mx)*(b-my) for a, b in fit)/den
        rss = sum((b-(my+s1*(a-mx)))**2 for a, b in fit)
        se = (rss/max(1, k-2)/den)**0.5 if k > 2 else 9e9
        if s1 >= 0.001 and s1 >= 1.5*se:
            sl = s1; break
        if sl is None and s1 > 0.0005:
            sl = s1
    if sl is None: return None
    tau = tc10 - (0.10*dr)/sl
    if t_on-25 <= tau <= t_on+25: return tau
    return None

def refine(tt, ty, t_on, label):
    if label == "sustained_rise":
        r = rise_onset(tt, ty, t_on)
        if r is not None: return r
    if label == "spike_recovery":
        lo_t, hi_t = t_on-12, t_on+12
    else:
        lo_t, hi_t = t_on-45, t_on+45
    idx = [k for k in range(len(tt)) if lo_t <= tt[k] <= hi_t]
    if len(idx) < 6:
        j = bisect.bisect_left(tt, t_on)
        if 0 < j < len(tt): return (tt[j-1]+tt[j])/2.0
        return t_on
    if len(idx) > 400:
        step = len(idx)/400.0
        idx = [idx[int(k*step)] for k in range(400)]
    ys = [ty[k] for k in idx]; ts = [tt[k] for k in idx]
    best = (1e18, None)
    for s in range(3, len(ys)-3):
        tau = ts[s]
        # local pre level: readings in the 20 days before tau (else all pre in window)
        pre_loc = [x for x, xx in zip(ys[:s], ts[:s]) if xx >= tau-20]
        pm = q(pre_loc, 0.6) if len(pre_loc) >= 5 else q(ys[:s], 0.6)
        if label == "sustained_rise":
            # continuous piece: flat at local pre level, line anchored at (tau, pm)
            c = sum(abs(x-pm) for x in ys[:s])
            num = 0.0; den = 0.0
            for x, yy in zip(ts[s:], ys[s:]):
                dt = x - tau
                if dt > 0:
                    num += dt*(yy-pm); den += dt*dt
            sl = num/den if den > 0 else 0.0
            if sl < 0: sl = 0.0
            c += sum(abs(yy-(pm+sl*(x-tau))) for x, yy in zip(ts[s:], ys[s:]))
        elif label == "spike_recovery":
            # elevated level from the first 5 days of post (any genuine spike
            # is still elevated there); later readings cost against the pre
            # level below, since a spike recovers
            post_loc = [yy for x, yy in zip(ts[s:], ys[s:]) if x <= tau+5]
            if len(post_loc) < 3: continue
            qm = q(post_loc, 0.75)
            if qm - pm < 0.07: continue
            # only readings still elevated cost against qm; recovered ones
            # cost against the pre level (a spike recovers). Penalise a
            # break placed before the spike starts: readings in the first
            # 3 days after tau should already be elevated, else the cost
            # is flat across breaks and the earliest one wins on noise.
            _thr = pm + 0.5*(qm-pm)
            c = sum(abs(x-pm) for x in ys[:s])
            c += sum(abs(yy-qm) if (x <= tau+10 and yy >= _thr) else abs(yy-pm) for x, yy in zip(ts[s:], ys[s:]))
            c += 0.5*sum(max(0.0, _thr-yy) for x, yy in zip(ts[s:], ys[s:]) if tau < x <= tau+3)
        else:
            post_loc = [yy for x, yy in zip(ts[s:], ys[s:]) if x <= tau+20]
            qm = q(post_loc, 0.6) if len(post_loc) >= 3 else q(ys[s:], 0.6)
            if abs(qm - pm) < 0.05: continue
            c = sum(abs(x-pm) for x in ys[:s]) + sum(abs(x-qm) for x in ys[s:])
        if c < best[0]: best = (c, s)
    if best[1] is None: return t_on
    s = best[1]
    if label == "sustained_rise":
        return ts[s]
    return (ts[s-1]+ts[s])/2.0

if __name__ == '__main__':
    import os
    ind = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(outd, exist_ok=True)
    names = [ind] if os.path.isfile(ind) else [os.path.join(ind, f) for f in sorted(os.listdir(ind)) if f.endswith('.in')]
    for path in names:
        d = json.load(open(path))
        lab, on = solve(d['timestamps'], d['values'])
        if on is not None:
            on = min(max(on, d['timestamps'][0]), d['timestamps'][-1])
        stem = os.path.splitext(os.path.basename(path))[0]
        with open(os.path.join(outd, stem + '.out'), 'w') as f:
            f.write(json.dumps({'label': lab, 'onset_time': on}) + '\n')
