import json, math, os
from .assemble import FORMAT, TARGET

DATA = os.path.join(os.path.dirname(__file__), '..', 'data')
SUBS = [s['code'] for t in json.load(open(os.path.join(DATA, 'syllabus.json'), encoding='utf-8')) for s in t['subs']]
BOUNDS = json.load(open(os.path.join(DATA, 'boundaries.json'), encoding='utf-8'))['sessions']
TOPICS = '12345'
top = {c: c.lstrip('SAHL')[0] for c in SUBS}

NAMES = ['all', 'practice'] + ['t' + t for t in TOPICS] + ['p1', 'p2', 'p3'] + SUBS
AT = {n: i for i, n in enumerate(NAMES)}
PRIOR = [(.5, 1.1), (.2, .25)] + [(0, .5)] * 5 + [(0, .3)] * 3 + [(0, .65)] * len(SUBS)
STEP = .35
CLUMP = .16
LEVELS = {1: {2: .1, 3: .4, 4: .425, 5: .075}, 2: {2: .1, 3: .4, 4: .425, 5: .075}, 3: {4: .45, 5: .55}}


def sigma(z):
    return 1 / (1 + math.exp(-z)) if z > -700 else 0.


def links(codes):
    codes = [c for c in dict.fromkeys(codes) if c in AT]
    w = [2] + [1] * (len(codes) - 1)
    return [(c, x / sum(w)) for c, x in zip(codes, w)]


def row(codes, paper, practice):
    x = {AT['all']: 1., AT[f'p{paper}']: 1.}
    if practice:
        x[AT['practice']] = 1.
    for c, w in links(codes):
        x[AT[c]] = x.get(AT[c], 0) + w
        k = AT['t' + top[c]]
        x[k] = x.get(k, 0) + w
    return x


def recency(qs, now):
    later, out = {}, []
    for q in reversed(qs):
        m = q['codes'][0]
        out.append(.8 ** later.get(m, 0) * .5 ** (max(0, now - q['at']) / 86400 / 60))
        later[m] = later.get(m, 0) + 1
    return out[::-1]


def cholesky(H):
    n, L = len(H), []
    for i in range(n):
        Li, Hi = [0.] * n, H[i]
        for j in range(i + 1):
            Lj = L[j] if j < i else Li
            s = Hi[j] - sum(a * b for a, b in zip(Li[:j], Lj[:j]))
            Li[j] = math.sqrt(s) if i == j else s / Lj[j]
        L.append(Li)
    return L


def solve(L, b):
    n, y = len(L), []
    for i in range(n):
        y.append((b[i] - sum(a * c for a, c in zip(L[i][:i], y))) / L[i][i])
    for i in range(n - 1, -1, -1):
        y[i] /= L[i][i]
        v, Li = y[i], L[i]
        for j in range(i):
            y[j] -= Li[j] * v
    return y


class Ability:
    def __init__(self, qs, now):
        self.qs, self.w = qs, recency(qs, now)
        rows = [(row(q['codes'], q['paper'], not q['exam']), STEP * (q['level'] - 3), q['earned'] / q['marks'],
                 w * q['marks'] / (1 + CLUMP * (q['marks'] - 1))) for q, w in zip(qs, self.w) if q['marks']]
        n = len(NAMES)
        self.b = b = [m for m, _ in PRIOR]
        for _ in range(12):
            H = [[0.] * n for _ in range(n)]
            g = [(m - v) / s ** 2 for v, (m, s) in zip(b, PRIOR)]
            for i, (_, s) in enumerate(PRIOR):
                H[i][i] = 1 / s ** 2
            for x, d, y, w in rows:
                p = sigma(sum(v * b[k] for k, v in x.items()) - d)
                for k, v in x.items():
                    g[k] += w * (y - p) * v
                    for j, u in x.items():
                        H[k][j] += w * max(p * (1 - p), .02) * v * u
            self.L = cholesky(H)
            step = solve(self.L, g)
            big = max(map(abs, step))
            for i in range(n):
                b[i] += step[i] * min(1, 2 / big if big else 1)
            if big < 1e-4:
                break

    def about(self, x):
        v = [0.] * len(NAMES)
        for k, u in x.items():
            v[k] = u
        s = solve(self.L, v)
        return sum(u * self.b[k] for k, u in x.items()), math.sqrt(max(0, sum(u * s[k] for k, u in x.items())))

    def sub(self, code):
        k = AT['t' + top[code]]
        a, _ = self.about({AT['all']: 1, k: 1, AT[code]: 1})
        gap = {AT['t' + t]: -.2 for t in TOPICS}
        gap[k] += 1
        gap[AT[code]] = 1
        d, s = self.about(gap)
        return sigma(a), -d / s if s else 0

    def paper(self, p):
        n = {t: sum(top[c] == t for c in SUBS) for t in TOPICS}
        base = self.b[AT['all']] + self.b[AT[f'p{p}']]
        mean, slope = 0., {}
        for c in SUBS:
            t = top[c]
            share, z = TARGET[t] / n[t], base + self.b[AT['t' + t]] + self.b[AT[c]]
            for lv, w in LEVELS[p].items():
                v = sigma(z - STEP * (lv - 3))
                mean += share * w * v
                for k in (AT['all'], AT[f'p{p}'], AT['t' + t], AT[c]):
                    slope[k] = slope.get(k, 0) + share * w * v * (1 - v)
        return mean, slope


def evidence(qs, code, last=5):
    hit = [q for q in qs if code in q['codes']]
    return dict(n=len(hit), main=sum(q['codes'][0] == code for q in hit), recent=hit[-last:], earned=sum(q['earned'] for q in hit[-last:]), marks=sum(q['marks'] for q in hit[-last:]))


def spots(ab):
    out = []
    for c in dict.fromkeys(c for q in ab.qs for c in q['codes'] if c in AT):
        e = evidence(ab.qs, c)
        lost = e['marks'] - e['earned']
        if not e['main'] and e['n'] < 3 or lost < 2:
            continue
        rate, z = ab.sub(c)
        got = e['earned'] / e['marks']
        if got < .75 and rate < .8 and (rate < .5 or z > .7 or got < .5):
            out.append(dict(code=c, rate=rate, z=z, sure=e['n'] >= 2 and (z > .7 or rate < .5), **e))
    keep = []
    for s in sorted(out, key=lambda s: (-s['main'], s['rate'])):
        a = {id(q) for q in s['recent']}
        if not any(len(a & b) > .7 * len(a | b) for b in ({id(q) for q in k['recent']} for k in keep)):
            keep.append(s)
    return sorted(keep, key=lambda s: (not s['sure'], s['rate']))


def lost_marks(view, given):
    out = []
    for p in view['parts']:
        g = given.get(p['label'])
        if not g:
            continue
        ms = [(m, t) for st, r in zip(p['methods'][g['method']]['steps'], g['ticks']) for m, t in zip([x for x in st['marks'] if x['t'] != 'AG'], r)]
        miss = [m for m, t in ms if not t]
        if not miss:
            continue
        shown = any(x['t'] == 'AG' for st in p['methods'][g['method']]['steps'] for x in st['marks'])
        kinds = {'method': 0, 'reasoning': 0, 'accuracy': 0}
        for m in miss:
            kinds['method' if any(x['t'] == 'M' for x in miss) else 'reasoning' if m['t'] == 'R' or shown else 'accuracy'] += m['n']
        out.append(dict(label=p['label'], lost=sum(m['n'] for m in miss), kinds={k: v for k, v in kinds.items() if v}, reason=g.get('reason', ''), tip=p.get('tip', '')))
    return out


PAPERS = {int(k): v for k, v in FORMAT['papers'].items()}
IA_GUESS = (13.5, 2.5)
DAY, SCALE = 3.5, 5.


def grade_of(mark, cuts):
    return max(1, sum(mark >= c for c in cuts))


def paper_grades(p, earned):
    gs = [grade_of(earned, s[str(p)]) for s in BOUNDS if str(p) in s]
    return min(gs), max(gs), len(gs)


def exam_grades(earned):
    pc = sum(PAPERS[p]['weight'] * e / PAPERS[p]['marks'] for p, e in earned.items())
    gs = [grade_of(pc + 1e-9, [sum(PAPERS[p]['weight'] * s[str(p)][k] / PAPERS[p]['marks'] for p in earned) for k in range(7)]) for s in BOUNDS if '1' in s]
    return min(gs), max(gs), len(gs)


def missing(qs):
    marks = sum(q['marks'] for q in qs)
    by = {t: sum(q['marks'] for q in qs if top.get(q['codes'][0]) == t) for t in TOPICS}
    return dict(marks=marks, need=100, topics=[t for t in TOPICS if by[t] < 10], papers=[p for p in PAPERS if not any(q['paper'] == p for q in qs)])


def grade(ab, ia=None):
    mean, slope, papers = 0., {}, {}
    for p, F in PAPERS.items():
        m, g = ab.paper(p)
        papers[p] = m
        mean += F['weight'] * m
        for k, v in g.items():
            slope[k] = slope.get(k, 0) + F['weight'] * v
    _, s = ab.about(slope)
    if ia is None:
        mean, var = mean + IA_GUESS[0], IA_GUESS[1] ** 2
    else:
        mean, var = mean + ia, .5 ** 2
    sd = math.sqrt(s * s + var + DAY ** 2 + SCALE ** 2)
    up = [sum(.5 * math.erfc((b['overall'][k] - mean) / sd / math.sqrt(2)) for b in BOUNDS) / len(BOUNDS) for k in range(7)]
    up[0] = 1.
    lo = max(g for g in range(1, 8) if up[g - 1] >= .85)
    hi = max(g for g in range(1, 8) if up[g - 1] >= .15)
    return dict(low=lo, high=hi, percent=mean, spread=1.2816 * sd, papers={p: 100 * m for p, m in papers.items()},
                bounds=[[min(b['overall'][k] for b in BOUNDS), max(b['overall'][k] for b in BOUNDS)] for k in range(7)], sessions=len(BOUNDS))
