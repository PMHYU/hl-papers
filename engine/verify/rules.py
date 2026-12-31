import json, math, os, re, zlib
import mpmath as mp
import sympy as sp
from ..core import MATH, TAG
from ..tex import parse
from .lines import pieces, value, CALC

FILE = os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'line_rules.json')
_rules = None


def rules():
    global _rules
    if _rules is None:
        _rules = json.load(open(FILE, encoding='utf-8')) if os.path.exists(FILE) else {}
    return _rules


def point(name, k):
    h = zlib.crc32(f'{name}|{k}'.encode())
    return sp.Float('0.%06d' % (h % 900000 + 60000), 25) + (h >> 24) % 3


def sample(v, prec=0.0):
    if isinstance(v, (mp.mpf, mp.mpc, float, int)):
        c = complex(v)
        return (c, c, c), prec
    v = sp.sympify(v)
    fs = v.free_symbols
    if len(fs) > 4:
        return None
    out = []
    for k in range(3 if fs else 1):
        w = sp.N(v.subs({s: point(s.name, k) for s in fs}), 18)
        if not w.is_number or w.has(sp.nan, sp.zoo, sp.oo):
            return None
        out.append(complex(w))
    return tuple(out * (1 if fs else 3)), prec


def eq(a, b, sign=1):
    if a is None or b is None:
        return False
    for x, y in zip(a[0], b[0]):
        if abs(x - sign * y) > max(1e-9 * max(abs(x), abs(y)), 1.1 * (a[1] + b[1]), 1e-12):
            return False
    return True


NUM = r'(?:-?\s*[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})'
INT = re.compile(rf'^(.*?)\\(?:displaystyle\s*)?int_({NUM})\^({NUM})(.*?)(?:\\,)?\\mathrm\{{d\}}([a-zA-Z])(?:\\;?.*)?$', re.S)
BRK = re.compile(rf'^(.*?)\\left\[(.*)\\right\]_({NUM})\^({NUM})$', re.S)
FUN = re.compile(r"^([a-zA-Z])('{0,2})(?:\\left)?\((.*?)(?:\\right)?\)$", re.S)


def prepare(t):
    t = re.sub(r'\\binom\{(\d+)\}\{(\d+)\}', lambda m: rf'\left({math.comb(int(m[1]), int(m[2]))}\right)', t)
    t = re.sub(r'\\ln\\left\|(.*?)\\right\|', r'\\ln\\left(\\sqrt{\\left(\1\\right)^2}\\right)', t)
    t = re.sub(r'(\d)\\ldots\+', r'\1\\ldots +', t)
    if re.search(r'\\(sin|cos|tan)', t):
        t = re.sub(r'(\d+(?:\.\d+)?(?:\\ldots)?)\^\\circ', r'\\left(\1\\times\\frac{\\pi}{180}\\right)', t)
    t = re.sub(r'(\\;|\s)*\(\\text\{[^}]*\}(\^\{?-?\d\}?)?\)$', '', t)
    return re.sub(r'(\\[;, ]|&nbsp;|\s)+$', '', t)


def read(t, funs):
    t = prepare(t.strip()).rstrip('.,;').strip()
    strip = lambda s: s[1:-1] if s[:1] == '{' else s
    m = INT.match(t)
    try:
        if m and not re.search(r'\\int', m[1] + m[4]):
            a, b = value(strip(m[2])), value(strip(m[3]))
            k = value(m[1]) if m[1].strip() else (sp.Integer(1), 0)
            f = value(m[4]) if m[4].strip() else (sp.Integer(1), 0)
            x = sp.Symbol(m[5])
            if not (a and b and k and f) or (f[0].free_symbols | k[0].free_symbols | a[0].free_symbols | b[0].free_symbols) - {x} or a[0].free_symbols | b[0].free_symbols:
                return None
            a, b = [mp.mpf(str(sp.N(v[0], 20))) for v in (a, b)]
            F = sp.lambdify(x, f[0], 'mpmath')
            with mp.workdps(18):
                return sp.Float(str(mp.re(mp.quad(F, mp.linspace(a, b, 5))))) * sp.N(k[0], 20), 1e-7
        m = BRK.match(t)
        if m:
            k, F, a, b = value(m[1]) if m[1].strip() else (sp.Integer(1), 0), value(m[2]), value(strip(m[3])), value(strip(m[4]))
            if not (k and F and a and b) or len(F[0].free_symbols) != 1:
                return None
            x = next(iter(F[0].free_symbols))
            return k[0] * (F[0].subs(x, b[0]) - F[0].subs(x, a[0])), 0
        m = FUN.match(t)
        if m and m[1] in funs:
            f, a = funs[m[1]], value(m[3])
            if a is None:
                return None
            x = next(iter(f.free_symbols))
            return sp.diff(f, x, len(m[2])).subs(x, a[0]), 0
        return value(re.sub(r'\+\\ldots$', '', re.sub(r'\^\\circ|\\%', '', t)))
    except Exception:
        return None


def pool(q, g, sol):
    out = {}
    def add(k, v, d=0):
        if isinstance(v, bool) or v is None or hasattr(v, 'agrees_with'):
            return
        if isinstance(v, (tuple, list)):
            if d < 3:
                for i, w in enumerate(v[:12]):
                    add(f'{k}.{i}', w, d + 1)
            return
        try:
            if sp.sympify(v).is_infinite:
                return
            s = sample(v)
        except Exception:
            return
        if s:
            out[k] = s
    for k, v in g.items():
        add('given ' + k, v)
    for p in q.parts:
        for i, a in enumerate(p.answers):
            if a.kind != 'proof':
                add(f'answer {p.label} {i}', a.value)
        add(f'solver {p.label}', sol.get(p.label))
    return out


def multiple(a, b):
    if a is None or b is None or any(abs(x) < 1e-9 for x in b[0]) or any(abs(x) < 1e-9 for x in a[0]):
        return False
    if max(b[0], key=abs) == min(b[0], key=abs):
        return False
    r = [x / y for x, y in zip(a[0], b[0])]
    return all(abs(x - r[0]) <= 1e-8 * abs(r[0]) + 2 * a[1] for x in r)


def expansion(f, t):
    fs = f.free_symbols | t.free_symbols
    if len(fs) != 1:
        return False
    x = next(iter(fs))
    n = sp.degree(t, x) if t.is_polynomial(x) else -1
    if n < 1:
        return False
    try:
        c = mp.taylor(sp.lambdify(x, f, 'mpmath'), 0, int(n))
    except Exception:
        return False
    return all(abs(u - mp.mpmathify(sp.N(t.coeff(x, i) if i else t.subs(x, 0), 20))) < 1e-7 * max(1, abs(u)) for i, u in enumerate(c))


def named(q):
    known = {}
    for p in q.parts:
        for a in p.answers:
            if a.kind == 'value':
                for m in re.finditer(r'([a-zA-Z]|\\theta|\\lambda|\\mu|\\alpha|\\beta)=', a.tex):
                    known.setdefault(m[1].strip('\\'), [a.value])
            if a.kind in ('value', 'set'):
                vals = [a.value] if a.kind == 'value' else list(a.value)
                for _, steps in p.methods:
                    for s in reversed(steps):
                        m = 'A' in s.marks and re.match(r'(?:.*[a-z] )?\$([a-zA-Z]|\\theta|\\lambda|\\mu)(=|\\approx)', s.text)
                        if m:
                            known.setdefault(m[1].strip('\\'), [v * sp.pi / 180 for v in vals] if a.tex.endswith(r'^\circ') else vals)
                            break
            if a.kind == 'tuple' and a.names:
                for n, v in zip(a.names, a.value):
                    if re.fullmatch(r'[a-zA-Z]|\\[a-z]+', n):
                        known.setdefault(n.strip('\\'), [v])
            if a.kind in ('interval', 'region'):
                m = re.search(r'(?<![a-zA-Z\\])([a-zA-Z])(?![a-zA-Z(])', a.tex.replace('&lt;', '<'))
                ends = [w for t in ([a.value] if a.kind == 'interval' else a.value) for w in t if not sp.sympify(w).is_infinite]
                if m and ends:
                    known.setdefault(m[1], ends)
    return {k: [sp.Float(str(x), 25) if isinstance(x, mp.mpf) else sp.sympify(x) for x in v] for k, v in known.items() if v and not any(isinstance(x, (tuple, list)) for x in v)}


def facts(q, g, sol):
    P, names = pool(q, g, sol), named(q)
    funs = {k: v for k, v in g.items() if len(k) == 1 and isinstance(v, sp.Basic) and len(v.free_symbols) == 1}
    n = max([len(v) for v in names.values()] or [0])
    envs = [{sp.Symbol(k): v[i % len(v)] for k, v in names.items()} for i in range(n)]
    out = {}
    for p in q.parts:
        for mi, (_, steps) in enumerate(p.methods):
            for si, s in enumerate(steps):
                if s.text.startswith('<i>'):
                    continue
                here = dict(P)
                for ci, c in enumerate(s.claims):
                    if isinstance(c, tuple):
                        for j, w in enumerate(c):
                            try:
                                z = sample(w)
                            except Exception:
                                z = None
                            if z:
                                here[f'claim {ci}.{j}'] = z
                body = TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>')
                for gi, m in enumerate(MATH.findall(body)):
                    seg = m[1:-1]
                    shape = zlib.crc32(re.sub(r'[\d\s+\-.]|\\[,;]', '', seg).encode()) % 100000
                    ps = pieces(seg)
                    vals, level = [], []
                    for k, (rel, t) in enumerate(ps):
                        c = CALC.match(t)
                        v = read(c[2] if c else t, funs)
                        z = None
                        if v is not None:
                            try:
                                z = sample(*v)
                            except Exception:
                                z = None
                        vals.append((rel, v, z))
                        key = f'{p.label}|{mi}|{si}|{gi}|{k}|{shape}'
                        have = out.setdefault(key, set())
                        level.append((key, have))
                        if z:
                            fs = sp.sympify(v[0]).free_symbols
                            if len(fs) in (1, 2) and not isinstance(v[0], (mp.mpf, mp.mpc)):
                                for x in fs:
                                    try:
                                        dz = sample(sp.diff(v[0], x))
                                    except Exception:
                                        continue
                                    if any(abs(w) > 1e-9 for w in dz[0]) if dz else False:
                                        have.update(f'its {x} derivative is {w}' for w, u in here.items() if eq(dz, u))
                            if fs and envs and {str(w) for w in fs} & set(names):
                                hits = [set() for _ in envs]
                                for h, e in zip(hits, envs):
                                    try:
                                        ez = sample(sp.sympify(v[0]).subs(e), v[1])
                                    except Exception:
                                        continue
                                    h.update('at the answer is ' + w for w, u in here.items() if eq(ez, u))
                                have.update(set.intersection(*hits))
                            have.update('is ' + w for w, u in here.items() if eq(z, u))
                            have.update('minus ' + w for w, u in here.items() if eq(z, u, -1))
                        elif v is None and re.match(r'^\\left\(.*,.*\\right\)$', t.strip()):
                            try:
                                tup = parse(t)
                                for j, w in enumerate(tup):
                                    zz = sample(w)
                                    have.update(f'part {j} is {n_}' for n_, u in here.items() if eq(zz, u))
                            except Exception:
                                pass
                        if k and rel in ('=', '<', '>', '\\leq', '\\geq') and z and vals[k - 1][2]:
                            y = vals[k - 1]
                            if rel == '=':
                                if eq(y[2], z):
                                    have.add('identity')
                                elif t.rstrip().endswith('ldots') and expansion(sp.sympify(y[1][0]), sp.sympify(v[0])):
                                    have.add('series')
                                if v[0].free_symbols | y[1][0].free_symbols:
                                    try:
                                        dz = sample(sp.sympify(y[1][0]) - v[0], v[1] + y[1][1])
                                    except Exception:
                                        dz = None
                                    have.update('same equation as ' + w for w, u in here.items() if multiple(dz, u))
                            elif not (v[0].free_symbols | y[1][0].free_symbols):
                                a, b = y[2][0][0].real, z[0][0].real
                                if (a < b + 1e-12) == ('<' in rel or 'leq' in rel) or abs(a - b) < 1e-12:
                                    have.add('true')
                            fs = v[0].free_symbols | y[1][0].free_symbols
                            if fs and envs and {str(w) for w in fs} & set(names) and rel in ('=', '<', '>', '\\leq', '\\geq'):
                                for e in envs:
                                    try:
                                        d = [sample(w[0].subs(e), w[1]) for w in (v, y[1])]
                                    except Exception:
                                        continue
                                    tol = (tuple(d[0][0]), d[0][1] + 1e-8 * max(1, abs(d[0][0][0]))) if d[0] and d[1] else None
                                    if tol and eq(tol, d[1]):
                                        have.add('holds at the answer' if rel == '=' else 'equality at an end point')
                                        break
                    for key, have in level:
                        out[key.rsplit('|', 1)[0] + '|*'] = set(have)
    return out


def rule_faults(q, g, sol):
    want = rules().get(f'{q.family}/{q.route}')
    if not want:
        return []
    bad = []
    for key, have in facts(q, g, sol).items():
        for w in want.get(key, ()):
            if w not in have:
                bad.append(f'({key.split("|")[0]}) markscheme line {int(key.split("|")[2]) + 1} no longer satisfies: {w}')
                break
    return bad
