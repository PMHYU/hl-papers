import json, os
from ..core import FAMILIES

DATA = os.path.join(os.path.dirname(__file__), '..', '..', 'data')
FORMAT = json.load(open(os.path.join(DATA, 'exam_format.json'), encoding='utf-8'))
MARKS = json.load(open(os.path.join(DATA, 'marks.json'), encoding='utf-8'))
HOURS = FORMAT['topic_hours']
TARGET = {t: h / sum(HOURS.values()) for t, h in HOURS.items()}

STOPS = {('p3.iteration', 'fixed_points'): ('d', 4), ('p3.polynomial_roots', 'cubic_graphs'): ('e(i)', 6), ('p3.polynomial_roots', 'power_sums'): ('d(iii)', 5),
         ('p3.polynomial_roots', 'complex_triangle'): ('f', 3), ('p3.sum_patterns', 'binomial_sums'): ('e(i)', 6), ('p3.waiting', 'two_ahead'): ('e(i)', 6),
         ('p3.exponential_functions', 'matching_pair'): ('d(i)', 6), ('p3.exponential_functions', 'addition_rules'): ('d(ii)', 5), ('p3.areas', 'power_curves'): ('d(i)', 5),
         ('p3.areas', 'parabola_segments'): ('d(i)', 6), ('p3.areas', 'long_horn'): ('d', 5), ('p3.plane_geometry', 'triangle_circles'): ('c(ii)', 4),
         ('p3.complex_geometry', 'spirals'): ('d', 3), ('p3.complex_geometry', 'rotations'): ('c(iii)', 3), ('p3.space', 'tetrahedra'): ('c(iv)', 3),
         ('p3.chance_models', 'spin_again'): ('c(iii)', 5)}


class Slot:
    __slots__ = ('family', 'route', 'marks', 'stop', 'section', 'level', 'codes', 'topic', 'share', 'uses')

    def __init__(self, f, route, marks, stop, uses):
        self.family, self.route, self.marks, self.stop, self.section = f.id, route, marks, stop, f.section
        self.level, self.codes = f.difficulty[route], f.topics[route]
        ts = [c.lstrip('SAHL')[0] for c in self.codes]
        self.topic = ts[0]
        w = [2] + [1] * (len(ts) - 1)
        self.share = {t: marks * sum(x for x, y in zip(w, ts) if y == t) / sum(w) for t in set(ts)}
        self.uses = 9 * min(4, sum(n for (a, _), n in uses.items() if a == f.id)) + 5 * min(4, uses.get((f.id, route), 0))

    def plan(self):
        return [self.family, self.route, self.marks, self.stop]


def slots(paper, uses, hidden=()):
    out = []
    for f in FAMILIES.values():
        for r in f.routes:
            if paper not in f.paper or (f.id, r) in hidden:
                continue
            for m in MARKS[f.id][r]:
                out.append(Slot(f, r, m, '', uses))
                if (f.id, r) in STOPS:
                    lab, off = STOPS[f.id, r]
                    out.append(Slot(f, r, m - off, lab, uses))
    return out


def shares(qs):
    s = dict.fromkeys(TARGET, 0.)
    for q in qs:
        for t, m in q.share.items():
            s[t] += m
    n = sum(s.values()) or 1
    return {t: v / n for t, v in s.items()}


def faults(paper, qs, before=()):
    F, out = FORMAT['papers'][str(paper)], []
    if sum(q.marks for q in qs) != F['marks']:
        out.append('total marks')
    if len({q.family for q in qs}) < len(qs) or {q.family for q in qs} & {q.family for q in before}:
        out.append('a type is repeated')
    if paper == 3:
        return out + (['number of questions'] if len(qs) != 2 else []) + (['order'] if qs[0].level > qs[1].level else [])
    a, b = [q for q in qs if q.section == 'A'], [q for q in qs if q.section == 'B']
    if qs != a + b or any(x.level > y.level for s in (a, b) for x, y in zip(s, s[1:])):
        out.append('order')
    if not F['A'][0] <= len(a) <= F['A'][1] or len(b) != F['B']:
        out.append('number of questions')
    if not all(F['split'][0] <= sum(q.marks for q in s) <= F['split'][1] for s in (a, b)):
        out.append('marks in each section')
    if len({q.codes[0] for q in qs}) < len(qs):
        out.append('two questions on one subtopic')
    s = shares(qs)
    if min(s.values()) < .06 or max(s.values()) > .42:
        out.append('topic balance')
    if sum(q.level <= 2 for q in a) < 1 or sum(q.level >= 4 for q in a) < 1:
        out.append('range of difficulty')
    return out


def cost(paper, a, b, before):
    F = FORMAT['papers'][str(paper)]
    qs = a + b
    ma, mb = sum(q.marks for q in a), sum(q.marks for q in b)
    c = 12 * abs(ma + mb - F['marks']) + sum(6 * max(0, F['split'][0] - m, m - F['split'][1]) for m in (ma, mb)) + sum(q.uses for q in qs)
    seen, codes = {q.family for q in before}, {}
    for q in qs:
        if q.family in seen:
            c += 80
        seen.add(q.family)
        for i, k in enumerate(q.codes):
            if k in codes:
                c += 60 if not i and codes[k] else 2
            codes[k] = codes.get(k) or not i
    main = {q.codes[0] for q in before}
    c += 3 * sum(q.codes[0] in main for q in qs)
    both = [q for q in before if q.section != '3']
    for s, w in ((shares(qs), 1), (shares(qs + both), 2 if both else 0)):
        c += w * sum(500 * max(0, abs(s[t] - TARGET[t]) - .03) ** 2 for t in TARGET)
        c += w * 200 * (max(0, .07 - min(s.values())) + max(0, max(s.values()) - .4))
    lv = [q.level for q in a]
    c += 10 * max(0, 2 - sum(x <= 2 for x in lv)) + 10 * max(0, 2 - sum(x >= 4 for x in lv)) + 8 * max(0, abs(sum(lv) / len(lv) - 3) - .2)
    return c


def order(qs, rnd):
    left, out = sorted(qs, key=lambda q: (q.level, rnd.random())), []
    while left:
        tie = [q for q in left if q.level == left[0].level]
        q = next((x for x in tie if not out or x.topic != out[-1].topic), tie[0])
        left.remove(q)
        out.append(q)
    return out


def paper(n, rnd, uses=None, hidden=(), before=(), tries=14):
    pool = slots(n, uses or {}, hidden)
    if n == 3:
        return _paper3(pool, rnd, before)
    F, A, B = FORMAT['papers'][str(n)], [s for s in pool if s.section == 'A'], [s for s in pool if s.section == 'B']
    best = None
    if len({s.family for s in A}) < F['A'][0] or len({s.family for s in B}) < F['B']:
        return None
    for _ in range(tries):
        k = rnd.choice([8, 8, *range(F['A'][0], F['A'][1] + 1)])
        qs = [rnd.choice(A) for _ in range(k)] + [rnd.choice(B) for _ in range(F['B'])]
        now = cost(n, qs[:k], qs[k:], before)
        better = True
        while better:
            better = False
            for i in rnd.sample(range(len(qs)), len(qs)):
                old, pick = qs[i], None
                for s in rnd.sample(A if i < k else B, len(A if i < k else B)):
                    qs[i] = s
                    c = cost(n, qs[:k], qs[k:], before)
                    if c < now - 1e-9:
                        now, pick, better = c, s, True
                qs[i] = pick or old
        done = order(qs[:k], rnd) + order(qs[k:], rnd)
        if not faults(n, done, before) and (best is None or now < best[0]):
            best = now, done
    return best and best[1]


def _paper3(pool, rnd, before):
    gone, best = {q.family for q in before}, None
    total = FORMAT['papers']['3']['marks']
    for a in pool:
        for b in pool:
            if a.family == b.family or a.marks + b.marks != total or a.level > b.level or {a.family, b.family} & gone:
                continue
            c = a.uses + b.uses + 6 * (a.topic == b.topic) + 2 * len(set(a.codes) & set(b.codes)) + 5 * rnd.random()
            if best is None or c < best[0]:
                best = c, [a, b]
    return best and best[1]


def replacement(plan, i, uses, hidden=()):
    fid, route, marks = plan[i][:3]
    f = FAMILIES[fid]
    others = {p[0] for k, p in enumerate(plan) if k != i}
    codes = {FAMILIES[p[0]].topics[p[1]][0] for k, p in enumerate(plan) if k != i}
    fit = [s for s in slots(f.paper[0], uses, hidden) if s.section == f.section and s.marks == marks and s.family not in others and (s.family, s.route) != (fid, route)]
    return [s.plan() for s in sorted(fit, key=lambda s: (s.codes[0] in codes, abs(s.level - f.difficulty[route]) * 6 + s.uses + 4 * (s.topic != f.topics[route][0].lstrip('SAHL')[0])))]
