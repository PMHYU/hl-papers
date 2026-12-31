import gzip, json, math, os, re, zlib
from fractions import Fraction
import mpmath as mp
import sympy as sp
from ..core import MATH, TAG

FILE = os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'number_rules.json.gz')
ONE = re.compile(r'(^|[-+=({\[$<>,|])(?=[a-zA-Z(]|\\(?:sqrt|pi|ln|sin|cos|tan|theta|lambda|mu|mathrm\{[ei]\}))')
LONG = re.compile(r'\d+\.\d+\\ldots')
D = r'\d+(?:\.\d+)?'
VALUE = re.compile(rf'\\frac\{{(?P<rk>{D})?\\sqrt\{{(?P<rn>\d+)\}}\}}\{{(?P<rd>{D})(?P<re>)\}}|(?P<sk>(?<![\d.]){D})?\\sqrt\{{(?P<sn>\d+)(?P<se>)\}}(?P<none>x{{99}})?'
                   rf'|\\frac\{{(?P<fn>\d+)\}}\{{(?P<fd>\d+)\}}|(?P<n>(?<![\d.])\d+(?:\.\d+)?(?!\d|\.\d|\\ldots))')
_rules = None


def rules():
    global _rules
    if _rules is None:
        _rules = json.loads(gzip.open(FILE).read()) if os.path.exists(FILE) else {}
    return _rules


def tokens(tex):
    t = re.sub(r'(?<=\d)\\,(?=\d{3})', '', tex.replace('{,}', ''))
    t = re.sub(r'\s|\\[,;]|\\left|\\right|\\displaystyle', '', t.replace('\\dfrac', '\\frac').replace('$ $', '$|$'))
    t = ONE.sub(r'\g<1>1', t)
    t = LONG.sub('%', t)
    got = []

    def one(m):
        neg = -1 if m.start() and t[m.start() - 1] == '-' else 1
        k = 'n' if m['n'] else 'fd' if m['fd'] else 're' if m['rd'] else 'se'
        if k == 'n':
            got.append(neg * Fraction(m['n']))
            return '#'
        if k == 'fd':
            got.append(neg * Fraction(int(m['fn']), int(m['fd'])) if int(m['fd']) else Fraction(0))
            return '#'
        a, b, c = [Fraction(m[i] or 1) for i in (('rk', 'rn', 'rd') if k == 're' else ('sk', 'sn', 'none'))]
        got.append(a * a * b / (c * c) if c else Fraction(0))
        return '!'
    t = VALUE.sub(one, t)
    t = re.sub(r'(?<![a-zA-Z\\])[a-zA-Z](?![a-zA-Z])', '@', t)
    t = re.sub(r'(?<=[=({\[$~<>,|\\])~|(?<=pmatrix})~', '', re.sub(r'[+-]', '~', t))
    return got, t


def exact(v):
    if isinstance(v, bool):
        return None
    if isinstance(v, (mp.mpf, float)):
        return float(v) if mp.isfinite(v) else None
    try:
        v = sp.sympify(v)
        if v.is_Rational:
            return Fraction(int(v.p), int(v.q))
        if v.is_number and v.is_real and not v.is_infinite:
            return float(sp.N(v, 17))
    except Exception:
        pass
    return None


VEC = re.compile(r'\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}', re.S)


def vectors(tex):
    out = []
    for m in VEC.finditer(tex):
        c = [re.sub(r'\s|\\left|\\right', '', w) for w in m[1].split('\\\\')]
        c = [re.sub(r'\\d?frac\{(-?\d+)\}\{(\d+)\}', r'\1/\2', w) for w in c]
        if len(c) == 3 and all(re.fullmatch(r'-?\d+(\.\d+)?|-?\d+/[1-9]\d*', w) for w in c):
            out.append(tuple(map(Fraction, c)))
    return out


def products(tag, V):
    out = {}
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))
    for i, u in enumerate(V):
        out[f'{tag}{i}s'] = dot(u, u)
        for j, v in enumerate(V[:i]):
            out[f'{tag}{j}.{i}d'] = dot(u, v)
            w = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
            for k in range(3):
                out[f'{tag}{j}.{i}x{k}'], out[f'{tag}{j}.{i}m{k}'] = w[k], u[k] - v[k]
            out[f'{tag}{j}.{i}y'] = dot(w, w)
    return out


def named_vectors(q, g):
    out, vec, line = {}, {}, {}
    rational = lambda v: all(isinstance(c, Fraction) for c in v)

    def put(k, c):
        out[k] = c
        if c.denominator > 1:
            out[k + 'p'], out[k + 'q'] = Fraction(c.numerator), Fraction(c.denominator)
    free = {}
    for k, v in g.items():
        if isinstance(v, (tuple, list)) and len(v) == 3:
            w = tuple(map(exact, v))
            if rational(w):
                vec[k] = line[k] = w
            elif len(set().union(*[sp.sympify(c).free_symbols for c in v])) == 1:
                free[k] = [sp.sympify(c) for c in v]
        elif isinstance(v, sp.Basic) and v.free_symbols and {str(c) for c in v.free_symbols} <= set('xyz') and v.is_polynomial() and sp.Poly(v).total_degree() == 1:
            w = tuple(exact(v.coeff(c)) for c in sp.symbols('x y z'))
            if rational(w):
                vec[k] = w
                for i, c in enumerate(w):
                    put(f's {k}:{i}', c)
    scalars = [('g ' + k, v) for k, v in g.items() if not k.startswith('_') and isinstance(exact(v), Fraction)][:3]
    for p in q.parts:
        for i, a in enumerate(p.answers):
            if a.kind == 'tuple' and len(a.value) == 3 and rational(tuple(map(exact, a.value))):
                vec[f'{p.label}{i}'] = tuple(map(exact, a.value))
            elif a.kind == 'value' and isinstance(exact(a.value), Fraction):
                scalars.append((f'{p.label}{i}', a.value))
    for k, v in list(free.items())[:3]:
        for n, c in scalars[:5]:
            w = tuple(exact(e.subs(next(iter(e.free_symbols)), c)) if e.free_symbols else exact(e) for e in v)
            if rational(w):
                vec[f'{k}({n})'] = w
    names = list(vec)[:9]
    for i, k in enumerate(names):
        u = vec[k]
        put(f's {k}', sum(c * c for c in u))
        for m in names[:i]:
            put(f's {m}.{k}', sum(x * y for x, y in zip(u, vec[m])))
            put(f'l {m}.{k}', sum((x - y) ** 2 for x, y in zip(u, vec[m])))
        for A in list(line)[:5]:
            for d in list(line)[:5]:
                w = [x - y for x, y in zip(u, line[A])]
                if k != A and d not in (A, k) and any(line[d]):
                    c = next(x / y for x, y in zip(w, line[d]) if y)
                    if all(x == c * y for x, y in zip(w, line[d])):
                        put(f'k {k}.{A}.{d}', c)
    return out


def quantities(q, g):
    out = {}

    def add(k, v, d=0):
        if isinstance(v, (tuple, list)):
            if d < 2:
                for i, w in enumerate(v[:8]):
                    add(f'{k}.{i}', w, d + 1)
            return
        n = exact(v)
        if n is not None:
            out[k] = n
            if isinstance(n, Fraction) and n.denominator > 1:
                out[k + 'p'], out[k + 'q'] = Fraction(n.numerator), Fraction(n.denominator)
            elif isinstance(n, float) and isinstance(v, sp.Basic):
                r = sp.expand(v ** 2) if v.has(sp.Pow) and not v.has(sp.Function) else None
                if r is not None and r.is_Rational:
                    out[k + 's'] = Fraction(int(r.p), int(r.q))
            return
        if isinstance(v, sp.Basic) and len(v.free_symbols) == 1:
            x = next(iter(v.free_symbols))
            try:
                if v.is_polynomial(x) and sp.degree(v, x) < 7:
                    for i in range(int(sp.degree(v, x)) + 1):
                        c = exact(sp.expand(v).coeff(x, i))
                        if c is not None:
                            out[f'{k}^{i}'] = c
            except Exception:
                pass

    def read(k, tex):
        for i, n in enumerate(tokens(TAG.sub(r'\2', tex))[0][:8]):
            out.setdefault(f'{k}#{i}', n)
    tags = dict((a, b) for a, b in TAG.findall(q.printed()) if a != '!')
    for k, v in g.items():
        if not k.startswith('_'):
            add('g ' + k, v)
            if k in tags and exact(v) is None:
                read('g ' + k, tags[k])
    vs = []
    for k, v in g.items():
        if isinstance(v, (tuple, list)) and len(v) == 3 and all(isinstance(exact(w), Fraction) for w in v):
            vs.append(tuple(map(exact, v)))
        elif isinstance(v, sp.Basic) and len(v.free_symbols) == 3 and v.is_polynomial() and sp.Poly(v).total_degree() == 1:
            c = [exact(v.coeff(x)) for x in sorted(v.free_symbols, key=str)]
            if all(isinstance(w, Fraction) for w in c):
                vs.append(tuple(c))
                out[f'g {k} 0'] = exact(v.subs({x: 0 for x in v.free_symbols}))
    for p in q.parts:
        for a in p.answers:
            for v in ([a.value] if a.kind == 'tuple' else a.value if a.kind == 'line' else []):
                if len(v) == 3 and all(isinstance(exact(w), Fraction) for w in v):
                    vs.append(tuple(map(exact, v)))
    out.update(products('v ', vs[:5]))
    out.update(named_vectors(q, g))
    table = {}
    for k, v in g.items():
        m = re.fullmatch(r'([a-zA-Z]+)(\d+)', k)
        if m and isinstance(exact(v), Fraction):
            table.setdefault(m[1], {})[int(m[2])] = exact(v)
    table = {k: c for k, c in table.items() if len(c) > 2}
    for k, c in table.items():
        out[f's {k}'], out[f's {k}{k}'] = sum(c.values()), sum(x * x for x in c.values())
        for m, e in table.items():
            if m > k and set(m) != set(k) and set(e) == set(c):
                out[f's {k}*{m}'] = sum(c[i] * e[i] for i in c)
    for i, u in enumerate(vs[:4]):
        for j, v in enumerate(vs[:i]):
            d = tuple(a - b for a, b in zip(u, v))
            for m, w in enumerate(vs[:5]):
                if m not in (i, j):
                    e = tuple(a - b for a, b in zip(w, v))
                    c = (d[1] * e[2] - d[2] * e[1], d[2] * e[0] - d[0] * e[2], d[0] * e[1] - d[1] * e[0])
                    out[f'u {j}.{i}.{m}'] = sum(a * b for a, b in zip(d, w))
                    out[f'u {j}.{i}.{m}y'] = sum(a * a for a in c)
                    out.update({f'u {j}.{i}.{m}x{h}': a for h, a in enumerate(c)})
    for p in q.parts:
        for i, a in enumerate(p.answers):
            if a.kind != 'proof':
                add(f'a {p.label} {i}', a.value)
                if exact(a.value) is None:
                    read(f'a {p.label} {i}', a.tex)
    return out


PROSE, HTML = re.compile(r'(?<![\w.,])\d+(?:\.\d+)?(?![\w])'), re.compile(r'<[^>]*>|&#?\w+;')


def lines(q):
    out = {}
    for p in q.parts:
        for mi, (_, steps) in enumerate(p.methods):
            seen = []
            for s in steps:
                body = TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>')
                bare = PROSE.findall(HTML.sub('', MATH.sub(' ', body)))
                seen.append(tokens(' '.join(MATH.findall(body) + [f' ; {n}' for n in bare])))
            for si, s in enumerate(steps):
                nums, shape = seen[si]
                if not nums or s.text.startswith('<i>'):
                    continue
                near = products('w ', [v for d in (-2, -1, 0) if si + d >= 0 for v in vectors(TAG.sub(r'\2', steps[si + d].text))][-4:]) if 'pmatrix' in s.text or si and 'pmatrix' in steps[si - 1].text else {}
                for i, n in enumerate(nums):
                    near[f't{i}'] = n
                    if n.denominator > 1:
                        near[f't{i}p'], near[f't{i}q'] = Fraction(n.numerator), Fraction(n.denominator)
                for d in (-1, 1, -2):
                    if 0 <= si + d < len(seen):
                        near.update({f'n{d}.{i}': n for i, n in enumerate(seen[si + d][0][:10])})
                for ci, c in enumerate(s.claims):
                    for j, w in enumerate(c if isinstance(c, tuple) else ()):
                        n = exact(w)
                        if n is not None:
                            near[f'c{ci}.{j}'] = n
                            if isinstance(n, Fraction) and n.denominator > 1:
                                near[f'c{ci}.{j}p'], near[f'c{ci}.{j}q'] = Fraction(n.numerator), Fraction(n.denominator)
                out[f'{p.label}|{mi}|{si}|{zlib.crc32(shape.encode()) % 1000003}'] = nums, near
    return out


def op(o, a, b):
    if o == '+':
        return a + b
    if o == '-':
        return a - b
    if o == '*':
        return a * b
    if o == '/':
        return a / b if b else None
    if o in 'pq':
        if not b or not isinstance(a, Fraction) or not isinstance(b, Fraction):
            return None
        f = a / b
        return Fraction(f.numerator if o == 'p' else f.denominator)
    whole = isinstance(a, Fraction) and isinstance(b, Fraction) and a.denominator == b.denominator == 1
    if o == '^':
        return a ** int(b) if whole and 0 <= b <= 12 and abs(a) <= 10**4 else None
    if o == 'C':
        return Fraction(math.comb(int(a), int(b))) if whole and 0 <= b <= a <= 120 else None


def alike(a, b):
    if a is None or b is None:
        return False
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return abs(a) == abs(b)
    return abs(abs(float(a)) - abs(float(b))) <= 1e-9 * max(1, abs(float(a)))


def evaluate(f, env):
    get = lambda k: Fraction(k[1:]) if k[0] == '=' else env.get(k)
    a = get(f[1])
    if a is None:
        return None
    if len(f) == 2:
        return a
    b = get(f[2])
    a = None if b is None else op(f[0], a, b)
    if len(f) == 3 or a is None:
        return a
    c = get(f[4])
    if c is None:
        return None
    return (c / a if a else None) if f[3] == '\\' else op(f[3], a, c)


def number_faults(q, g):
    want = rules().get(f'{q.family}/{q.route}')
    if not want:
        return []
    bad, base = [], quantities(q, g)
    for place, (nums, near) in lines(q).items():
        fs = want.get(place)
        if not fs:
            continue
        env = {**base, **near}
        for n, f in zip(nums, fs):
            if f and (str(abs(n)) not in f[1] if f[0] == 'in' else not alike(n, evaluate(f, env))):
                p, _, si, _ = place.split('|')
                bad.append(f'({p}) markscheme line {int(si) + 1}: the number {n} does not follow its formula {f}')
                break
    return bad
