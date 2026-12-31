import re
import mpmath as mp
import sympy as sp
from ..core import MATH, TAG
from ..verify.lines import CALC, pieces
from ..verify.rules import read
from . import reader as rd
from .check import boxes, figures, number_ok, places

NUM = re.compile(r'(\\frac\{\d+\}\{\d+\})|(?<![\d.])(\d+(?:\\,\d{3})*(?:\.\d+)?)(\\ldots)?')


def real(v):
    try:
        c = complex(sp.N(v, 18)) if isinstance(v, sp.Basic) else complex(v)
        return c.real if abs(c.imag) < 1e-12 and abs(c.real) < 1e15 else None
    except Exception:
        return None


def put(tex, changes):
    out, last, hit = '', 0, False
    for m in NUM.finditer(tex):
        if m[1]:
            a, b = re.findall(r'\d+', m[1])
            v, tol = int(a) / int(b) if int(b) else 0, 1e-12
        else:
            t = m[2].replace(r'\,', '')
            v, d = float(t), len(t.split('.')[1]) if '.' in t else 0
            tol = 1.01 * 10.0 ** -d if d and len(t.replace('.', '').lstrip('0')) >= 3 else 1e-12
        before = tex[last:m.start()].rstrip()
        minus = before.endswith('-')
        new = next((n for o, n in changes if abs(o - v) <= tol), None)
        if new is None and minus:
            new = next((n for o, n in changes if abs(o + v) <= tol), None)
            if new is not None:
                before = before[:-1] + ('' if re.search(r'(^|[=({,&]|\\left\(|\\times)\s*$', before[:-1]) else '+')
        if new is None:
            continue
        out += before + rf'\left({mp.nstr(mp.mpf(new), 17, min_fixed=-30, max_fixed=30)}\right)'
        last, hit = m.end(), True
    return out + tex[last:] if hit else None


def redo(q, part, changes):
    funs = {}
    best = []
    for _, steps in part.methods:
        now = list(changes)
        old = None
        for s in steps:
            if s.text.startswith('<i>'):
                continue
            for n, m in enumerate(MATH.findall(TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>'))):
                ps = pieces(m[1:-1])
                pair = old if n == 0 and not ps[0][1].strip() else None
                for rel, t in ps:
                    c = CALC.match(t)
                    t = c[2] if c else t
                    v = read(t, funs)
                    a = None if v is None or v[0].free_symbols else real(v[0])
                    if a is None:
                        pair = None if t.strip() else pair
                        continue
                    if rel not in ('=', r'\approx'):
                        pair = None
                    new = put(t, now)
                    w = read(new, funs) if new else None
                    b = None if w is None else real(w[0])
                    plain = re.fullmatch(r'\s*-?\s*[\d.]+(\\ldots)?\s*', t)
                    if b is not None and not plain and abs(a - b) > 1e-12 * max(1, abs(a)):
                        pair = (a, b)
                    elif pair and abs(pair[0] - a) <= max(2 * v[1], 1e-9 * abs(a), 6e-3 * abs(a) if plain else 0):
                        pair = (a if not plain or len(t.strip()) > 6 else pair[0], pair[1])
                    else:
                        pair = None
                    if pair and not any(abs(o - pair[0]) <= 1e-12 * max(1, abs(o)) for o, _ in now):
                        now.append(pair)
                old = pair
        best.append(now[len(changes):])
    return best


def follow(q, part, box, text, earlier):
    a = part.answers[box['ans']]
    if box['kind'] != 'value':
        return ''
    want = real(a.value if box['idx'] is None else a.value[box['idx']])
    try:
        node, typed = rd.number(rd.tidy(text))
        got = real(node.v)
    except Exception:
        return ''
    if want is None or got is None:
        return ''
    chance = 0 <= want <= 1 and re.search('probability|proportion', part.text)
    sets = [[e] for e in earlier] + ([earlier] if len(earlier) > 1 else [])
    for es in sets:
        news = []
        for shift in (0, .5, -.5):
            ch = []
            for o, v, t, _ in es:
                n = figures(t)
                ch.append((o, v + (shift * 10.0 ** -places(t) if n and '.' in t and n >= 3 else 0)))
            news.append([p[1] for now in redo(q, part, ch) for p in now if abs(p[0] - want) <= 2e-3 * abs(want) + 1e-12])
        for i, mid in enumerate(news[0]):
            around = [x[i] for x in news if len(x) == len(news[0])]
            if chance and not 0 <= mid <= 1 or want > 0 > mid:
                continue
            if number_ok(sp.Float(got, 17), typed, mp.mpf(mid), True, mp.mpf(mid)) in ('right', 'band') or min(around) <= got <= max(around) and (figures(typed) or 9) >= 3:
                return es[-1][3] if len(es) == 1 else ' and '.join(e[3] for e in es)
    return ''


def follow_all(q, answers, results):
    wrong, out = [], {}
    for p in q.parts:
        bs, rs = boxes(p), results.get(p.label, {}).get('boxes') or []
        typed = answers.get(p.label, [])
        if not bs or len(rs) != len(bs):
            continue
        if results[p.label]['overall'] == 'wrong' and wrong:
            bad = [i for i, r in enumerate(rs) if r['status'] == 'wrong']
            hits = [follow(q, p, bs[i], str(typed[i]), wrong) for i in bad] if all(r['status'] in ('right', 'wrong') for r in rs) else []
            if hits and all(hits):
                out[p.label] = hits[0]
        for b, r, t in zip(bs, rs, typed):
            if r['status'] == 'wrong' and b['kind'] == 'value':
                a = p.answers[b['ans']]
                o = real(a.value if b['idx'] is None else a.value[b['idx']])
                try:
                    node, tx_ = rd.number(rd.tidy(str(t)))
                    n = real(node.v)
                except Exception:
                    n = None
                if o is not None and n is not None:
                    wrong.append((o, n, tx_, p.label))
    return out
