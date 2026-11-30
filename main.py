"""Classify a vibration trace in elapsed time, rather than sample index."""
import bisect
import json
import math
import os
from itertools import groupby
from pathlib import Path
from statistics import median


UNKNOWN = ('insufficient_data', None)
UNCHANGED = ('no_change', None)


def quantile(ordered, p):
    i = p * (len(ordered) - 1)
    j = int(i)
    return ordered[j] + (i - j) * (ordered[min(j + 1, len(ordered) - 1)] - ordered[j])


def active_mask(t, y):
    """Find a separated, concentrated low mode, not a fixed amplitude floor."""
    s = sorted(y)
    n = len(y)
    cuts = []
    for i in range(2, n - 1):
        gap = s[i] - s[i-1]
        if gap < .35:
            continue
        low = s[i//2]
        contrast = s[i + (n-i)//4] - low
        if contrast > 1.13 and s[int(.8*(i-1))] - s[int(.1*(i-1))] < .82:
            cuts.append((gap + .3*contrast, (s[i] + s[i-1])/2, contrast))
    for _, floor, contrast in sorted(cuts, reverse=True)[:12]:
        keep = [v > floor for v in y]
        indices = [i for i, ok in enumerate(keep) if ok]
        lo, hi = indices[0], indices[-1]
        if hi-lo == len(indices)-1 and contrast < 2.05 and t[hi]-t[lo] >= 14:
            continue  # two contiguous levels may be a real step
        if (len(indices) < n/5 and not any(b-a == 1 for a, b in zip(indices, indices[1:]))):
            continue  # rare, isolated highs are not an operating mode
        return keep
    return [True] * n


def preprocess(t, values):
    y = [math.log(v) for v in values]
    keep = active_mask(t, y)
    n = len(t)
    count_floor = keep.count(False)
    active = []
    signal, restarts = [], []
    for i in range(n):
        if keep[i]:
            if i >= 2 and not (keep[i-1] or keep[i-2]) and signal:
                restarts.append(t[i])
            active.append(t[i])
            signal.append((t[i], y[i]))
        elif count_floor <= max(2, n//12):
            inside = 0 < i < n-1 and keep[i-1] and keep[i+1]
            edge = ((i == 0 and keep[1] and keep[2] and t[1]-t[0] <= t[2]-t[1])
                    or (i == n-1 and keep[-2] and keep[-3] and t[-1]-t[-2] <= t[-2]-t[-3]))
            if inside or edge:
                active.append(t[i])  # an isolated low glitch in the active span
    if len(signal) < 3:
        return active, signal, restarts
    dt = median([b[0]-a[0] for a, b in zip(signal, signal[1:])])
    limit = max(5., 4*dt)
    restarts += [b[0] for a, b in zip(signal, signal[1:]) if b[0]-a[0] > limit]
    clean = []
    last = len(signal)-1
    for i, (x, v) in enumerate(signal):
        (at, av), (bt, bv) = (signal[i-1], signal[i+1]) if 0 < i < last else (
            (signal[1], signal[2]) if not i else (signal[-3], signal[-2]))
        a, b = v-av, v-bv
        unusual = (a > .35 and b > .35) or (a < -.35 and b < -.35)
        if unusual and abs(av-bv) < .22 and max(abs(x-at), abs(x-bt)) <= limit:
            continue
        clean.append((x, v))
    return active, clean, sorted(set(restarts))


def bin_signal(signal, divisions=1):
    """Use one median per occupied time cell; do not interpolate gaps."""
    result = []
    for _, readings in groupby(signal, key=lambda xy: int(xy[0]*divisions)):
        xs, ys = zip(*readings)
        size = len(xs)
        if size == 1:
            result.append((xs[0], ys[0]))
        else:
            j = size//2
            x = xs[j] if size % 2 else (xs[j-1]+xs[j])/2
            result.append((x, median(ys)))
    return result


def harmonic(points, period):
    """Fit stable cycle coefficients to local differences, not level changes."""
    if len(points) < 14 or points[-1][0]-points[0][0] < 3*period:
        return None
    phase = 2*math.pi/period
    rows = []
    x0, y0 = points[0]
    c0, s0 = math.cos(phase*x0), math.sin(phase*x0)
    for x, y in points[1:]:
        c, s = math.cos(phase*x), math.sin(phase*x)
        if x-x0 <= .6*period and abs(c-c0)+abs(s-s0) > .12:
            rows.append((c-c0, s-s0, y-y0))
        x0, y0, c0, s0 = x, y, c, s
    if len(rows) < 14:
        return None

    def fit(rows):
        cap = max(.06, 1.65*quantile(sorted(abs(d) for _, _, d in rows), .80))
        aa = ab = bb = ad = bd = 0.
        for a, b, d in rows:
            d = max(-cap, min(cap, d))
            aa += a*a
            ab += a*b
            bb += b*b
            ad += a*d
            bd += b*d
        det = aa*bb-ab*ab
        if det <= .05*(aa+bb)**2:
            return None
        return (ad*bb-bd*ab)/det, (bd*aa-ad*ab)/det

    k = len(rows)//2
    f, g = fit(rows[:k]), fit(rows[k:])
    if not f or not g:
        return None
    a, b = (f[0]+g[0])/2, (f[1]+g[1])/2
    amplitude = math.hypot(a, b)
    if amplitude < .044 or math.hypot(f[0]-g[0], f[1]-g[1]) > .95*amplitude:
        return None
    before = median([abs(d) for _, _, d in rows])
    after = median([abs(d-a*c-b*s) for c, s, d in rows])
    if after > .76*before:
        return None
    return a, b, phase


def subtract_cycle(signal, coefficients):
    a, b, phase = coefficients
    return [(x, y-a*math.cos(phase*x)-b*math.sin(phase*x)) for x, y in signal]


def align_regimes(t, y, gap):
    """Decode two recurring amplitudes from repeated signed offsets."""
    jumps = [b-a for a, b in zip(y, y[1:])]
    if len(jumps) < 14:
        return y
    jitter = quantile(sorted(abs(d) for d in jumps), .36)
    groups = {}
    for i, d in enumerate(jumps):
        if abs(d) >= max(.22, 4*jitter) and t[i+1]-t[i] <= gap:
            groups.setdefault(round(abs(d)/.08), []).append(d)
    best = None
    for k in sorted(groups):
        options = groups.get(k-1, []) + groups[k] + groups.get(k+1, [])
        up = [d for d in options if d > 0]
        down = [-d for d in options if d < 0]
        weight = min(len(up), len(down))
        if weight >= 3 and (best is None or weight > best[0]):
            offset = (median(up)+median(down))/2
            if abs(median(up)-median(down)) <= .20*offset:
                best = weight, offset
    if best is None:
        return y
    offset = best[1]
    scale = max(.035, 2*jitter, .13*offset)

    def cost(d):
        return min(4., (d/scale)**2)

    low = high = 0.
    history = []
    for d in jumps:
        stay = cost(d)
        l_from_h = high+1+cost(d+offset) < low+stay
        h_from_l = low+1+cost(d-offset) < high+stay
        history.append((l_from_h, h_from_l))
        low, high = (high+1+cost(d+offset) if l_from_h else low+stay,
                     low+1+cost(d-offset) if h_from_l else high+stay)
    state = int(high < low)
    states = [state]
    for l_from_h, h_from_l in reversed(history):
        state = int(not h_from_l) if state else int(l_from_h)
        states.append(state)
    if sum(a != b for a, b in zip(states, states[1:])) < 6:
        return y
    return tuple(v-offset*s for v, s in zip(y, reversed(states)))


def confirmed(active, x):
    j = bisect.bisect_left(active, x)
    return (j >= 6 and len(active)-j >= 7 and active[j-1]-active[0] >= 10
            and active[-1]-active[j] >= 14)


def baseline(prefix):
    base = quantile(prefix, .5)
    spread = quantile(prefix, .75) - quantile(prefix, .25)
    band = max(.115, 1.45*spread, quantile(prefix, .88)-base+.025)
    return base, band


def recent_level(t, y, start, gap):
    i = max(start, bisect.bisect_left(t, t[-1] - 10))
    for j in range(len(t)-1, i, -1):
        if t[j]-t[j-1] > gap and len(t)-j >= 2:
            i = j
            break
    return median(y[i:])


def rising_end(t, y, start, gain):
    span = t[-1]-t[start]

    def thirds(window):
        i = max(start, bisect.bisect_left(t, t[-1]-window))
        if len(t)-i < 6:
            i = max(start, len(t)-6)
        k = (len(t)-i)//3
        if not k or t[-1]-t[i] < 4:
            return 0., 0., 0., math.inf
        return (median(y[i:i+k]), median(y[i+k:-k]), median(y[-k:]),
                median([abs(y[j]-y[j-1]) for j in range(i+1, len(t))]))

    a, b, c, noise = thirds(min(32, max(9, .52*span)))
    strong = max(.043, .026*min(gain, 1.5), 1.2*noise)
    if c-a > strong and c-b > .25*strong and b > a-noise:
        return True
    if c-a <= max(.012, .74*noise) or c-b <= max(.003, .23*noise):
        return False
    a, b, c, noise = thirds(min(500, max(16, .62*span)))
    return c-a > max(.052, 1.6*noise) and c-b > .23*(c-a) and b > a-noise


def onset_estimate(t, y, i, base, band, active):
    """Profile a plateau-to-jump or plateau-to-ramp model around detection."""
    j = i
    while j+1 < len(t) and t[j+1]-t[i] <= 340 and y[j] < base+2.05*band:
        if j > i+3 and y[j] < base+.55*band:
            break
        if t[j+1]-t[j] > max(8., 3*(t[i]-t[i-1])):
            break
        j += 1
    j = max(j, min(len(t)-1, i+2))
    back = min(540, max(15, 3*(t[j]-t[i])+5))
    lo = bisect.bisect_left(t, t[i]-back)
    first = bisect.bisect_left(t, t[i]-1.55*back)
    while lo < i and not confirmed(active, t[lo]):
        lo += 1
    # A return to an old stable level is not the beginning of a later rise.
    # In that case fit from the returned plateau, not across the intervening dip.
    for k in range(i-4, max(2, first)-1, -1):
        hold = y[k:k+4]
        level = median(hold)
        if (t[k+3]-t[k] >= 2.4 and max(hold)-min(hold) <= max(.055, .32*band)
                and level-median(y[k-2:k]) >= max(.11, .64*band)
                and y[i]-level >= max(.047, .20*band)):
            width = max(.08, .39*band)
            matches = [abs(v-level) < width for v in y[max(0, k-45):k-2]]
            if any(a and b for a, b in zip(matches, matches[1:])):
                first, lo, base = k, max(lo, k+2), level
                break
    hi = min(j, i+2)
    step = max(1, (hi-lo)//64)
    stride = max(1, (j-first)//115)
    # Average nearby time cells instead of decimating and aliasing the residuals.
    xs = [median(t[k:min(k+stride, j+1)]) for k in range(first, j+1, stride)]
    ys = [median(y[k:min(k+stride, j+1)]) for k in range(first, j+1, stride)]
    count = len(xs)
    center = sum(ys)/count
    clip = max(.045, .6*band)
    best = (math.inf, t[i], i, 1)
    profiles = {}

    def search(candidates, powers):
        nonlocal best
        for u in candidates:
            if not confirmed(active, t[u]):
                continue
            p = bisect.bisect_left(active, t[u])
            jump = (active[p-1]+active[p])/2
            for power in powers:
                onset = t[u] if power else jump
                scale = 1/max(1., t[j]-onset)
                f = [((x-onset)*scale)**power if x > onset else 0. for x in xs]
                mf = sum(f)/count
                den = sum((v-mf)**2 for v in f)
                if den < .01:
                    continue
                gain = sum((v-mf)*(z-center) for v, z in zip(f, ys))/den
                intercept = center-gain*mf
                if gain < .55*band or abs(intercept-base) > band:
                    continue
                residuals = [abs(z-intercept-gain*v) for v, z in zip(f, ys)]
                loss = sum(r*r if r <= clip else clip*(2*r-clip) for r in residuals)
                loss += count*clip**2*(.004*(power not in (0, 1)) + .002*abs(t[i]-onset)/back)
                if loss < profiles.get(power, (math.inf,))[0]:
                    profiles[power] = loss, onset
                if loss < best[0]:
                    best = loss, onset, u, power

    search(sorted(set(range(lo, hi+1, step)) | {i, hi}), (0, 1, 1.8, .5))
    if step > 1:
        u, power = best[2:]
        search(range(max(lo, u-step), min(hi, u+step)+1), (power,))
    # When the data cannot separate two nearby ramp shapes, avoid snapping
    # from one onset to the other over an insignificant residual difference.
    loss, onset, _, power = best
    if power and 0 < loss < math.inf:
        weighted = [(max(0., 1-(cost-loss)/(.15*loss)), x)
                    for model, (cost, x) in profiles.items()
                    if model and abs(x-onset) <= min(24., max(8., .23*back))]
        return sum(w*x for w, x in weighted)/sum(w for w, _ in weighted)
    return onset


def recent_restart(restarts, t, horizon):
    j = bisect.bisect_right(restarts, t)
    return j > 0 and t-restarts[j-1] <= horizon


def fresh_tail(active, signal, bins, gap, restarts):
    t, y = zip(*signal)
    bt, by = zip(*bins)
    for k in range(2, min(5, len(t)-5)+1):
        first = t[-k]
        j = bisect.bisect_left(active, first)
        if (j == 0 or active[-1] - (active[j-1]+first)/2 >= 7 or first-t[-k-1] > gap
                or recent_restart(restarts, first, 5)):
            continue
        day = int(first)
        old = by[:bisect.bisect_left(bt, day)]
        i = bisect.bisect_left(t, day)
        if i < len(t)-k:
            old += (median(y[i:-k]),)
        if len(old) < 3:
            continue
        base, band = baseline(sorted(old))
        if min(y[-k:]) <= base+band or y[-k-1] > base+.7*band:
            continue
        lower = min(y[-k:]) - max(.06, .45*band)
        if sum(v >= lower for v in old) >= 2:
            continue  # the tail resembles a previously occupied level
        return True
    return False


def classify(timestamps, values):
    active, signal, restarts = preprocess(timestamps, values)
    if len(active) < 15 or active[-1]-active[0] < 14:
        return UNKNOWN
    if len(signal) < 7:
        return UNCHANGED
    gap = max(5., 4*median([b[0]-a[0] for a, b in zip(signal, signal[1:])]))
    cycle = harmonic(bin_signal(signal, 4), 1)
    if cycle:
        signal = subtract_cycle(signal, cycle)
    bins = bin_signal(signal)
    cycle = harmonic(bins, 7)
    if cycle:
        signal = subtract_cycle(signal, cycle)
        bins = bin_signal(signal)
    t, y = zip(*bins)
    y = align_regimes(t, y, gap)
    n = len(t)
    supports = []
    for i in range(n):
        j = i+1
        while j < min(n, i+3) and t[j]-t[j-1] <= gap:
            j += 1
        supports.append(median(y[i:j]) if j-i >= 2 else -math.inf)
    peak = list(range(n))
    for i in range(n-2, -1, -1):
        if supports[peak[i+1]] > supports[i]:
            peak[i] = peak[i+1]
    prefix = []
    for i in range(n):
        if len(prefix) >= 4 and confirmed(active, t[i]):
            base, band = baseline(prefix)
            local = median(y[i:min(i+3, n)])
            if local > base+band and y[i] > base+.38*band:
                end = recent_level(t, y, i, gap)
                high = peak[i]
                lift = supports[high]-base
                r = bisect.bisect_right(restarts, t[i])-1
                restart_decay = False
                if r >= 0 and t[i]-restarts[r] <= 6:
                    first = bisect.bisect_left(t, int(restarts[r]))
                    restart_decay = (t[high]-restarts[r] < 4.5
                                     and y[first] >= base+.72*lift)
                if (not restart_decay and lift > max(.173, 1.32*band) and end-base < .43*lift
                        and t[-1]-t[i] > 4 and supports[i]-base > .49*lift):
                    return 'spike_recovery', onset_estimate(t, y, i, base, band, active)
                if end-base > band:
                    # Require a continuous departure, not an older pulse followed
                    # by a separate late change. Count bins, not dense bursts.
                    early = y[i:min(n, i+6)]
                    if sum(v > base+.48*band for v in early)*2 >= len(early):
                        label = 'sustained_rise' if rising_end(t, y, i, end-base) else 'step_stable'
                        return label, onset_estimate(t, y, i, base, band, active)
        bisect.insort(prefix, y[i])
    return UNKNOWN if fresh_tail(active, signal, bins, gap, restarts) else UNCHANGED


def main():
    os.umask(0o022)
    source = Path(os.environ.get('MAKEFUN_INPUT_DIR', '/input'))
    target = Path(os.environ.get('MAKEFUN_OUTPUT_DIR', '/output'))
    target.mkdir(parents=True, exist_ok=True)
    for path in sorted(source.glob('*.in')):
        data = json.loads(path.read_text(encoding='utf-8'))
        label, onset = classify(data['timestamps'], data['values'])
        out = {'label': label, 'onset_time': onset}
        (target / (path.stem + '.out')).write_text(json.dumps(out, separators=(',', ':'))+'\n', encoding='utf-8')


if __name__ == '__main__':
    main()
