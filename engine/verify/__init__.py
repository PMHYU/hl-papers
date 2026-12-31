import importlib, pkgutil, re
import mpmath as mp
import sympy as sp
from html.parser import HTMLParser
from ..core import MATH, TAG, VERIFIERS, html_safe, num
from ..tex import parse, ParseError

COMMANDS = ('Find', ' find ', ' solve ', ' sketch ', 'Show that', 'Hence', 'Prove', 'Write down', 'Sketch', 'Solve', 'Determine', 'Calculate', 'State',
            'Express', 'Explain', 'Justify', 'Deduce', 'Verify', 'Use', 'Given', 'By ', 'Describe', 'Suggest', 'Estimate',
            'Comment', 'Interpret', 'Investigate', 'Without', 'Conjecture', 'Differentiate', 'Expand')
SECTION_MARKS = {'A': (4, 9), 'B': (13, 23), '3': (22, 32)}
MARK = re.compile(r'\(?(?:([MAR])(\d)|AG)\)?')


def load():
    for pk in ('engine.families', 'engine.verify'):
        for m in pkgutil.walk_packages(importlib.import_module(pk).__path__, pk + '.'):
            importlib.import_module(m.name)


def close(a, b, tol=1e-9):
    a, b = mp.mpmathify(num(a)), mp.mpmathify(num(b))
    return abs(a - b) <= tol * max(1, abs(a), abs(b))


def plain(e):
    return e.xreplace({s: sp.Symbol(s.name) for s in e.free_symbols})


def _grid(vals, pos=False):
    syms = sorted({s for v in vals for s in getattr(v, 'free_symbols', ())}, key=str)
    base = [0.37, 1.13, 1.91, 2.63, 0.71, 3.37] + ([4.19] if pos else [-0.43, -1.57])
    for k, b in enumerate(base):
        yield {s: sp.Rational(str(round(b * (1 + (.17, .43, .29, .61)[i % 4] * ((3 * k + 2 * i) % 3) * (i > 0)) + .013 * i * k, 6))) for i, s in enumerate(syms)}


def same(kind, a, b):
    if hasattr(b, 'agrees_with'):
        return bool(b.agrees_with(sp.sympify(a)))
    if kind == 'value':
        return close(a, b)
    if kind in ('tuple', 'interval'):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if kind == 'region':
        end = lambda u, v: (sp.sympify(u) == sp.sympify(v)) if sp.sympify(u).is_infinite or sp.sympify(v).is_infinite else close(u, v)
        return len(a) == len(b) and all(end(p[0], r[0]) and end(p[1], r[1]) for p, r in zip(sorted(a, key=lambda t: float(t[0])), sorted(b, key=lambda t: float(t[0]))))
    if kind == 'set':
        left = list(b)
        for x in a:
            hit = next((i for i, y in enumerate(left) if close(x, y)), None)
            if hit is None:
                return False
            left.pop(hit)
        return not left
    if kind in ('expr', 'eqn'):
        a, b = sp.sympify(a), sp.sympify(b)
        pos = any(s.is_positive for s in a.free_symbols | b.free_symbols)
        a, b = plain(a), plain(b)
        ok, ratio = 0, None
        for pt in _grid([a, b], pos):
            x, y = sp.N(a.subs(pt), 20), sp.N(b.subs(pt), 20)
            if not (x.is_number and y.is_number) or x.has(sp.nan, sp.zoo, sp.oo) or y.has(sp.nan, sp.zoo, sp.oo):
                continue
            if kind == 'expr':
                if not close(x, y):
                    return False
                ok += 1
            elif abs(y) > 1e-9:
                r = x / y
                if ratio is not None and not close(r, ratio):
                    return False
                ratio, ok = r, ok + 1
            elif abs(x) > 1e-9:
                return False
        return ok >= 3
    if kind in ('deriv', 'antideriv'):
        F, f = (b, a) if kind == 'deriv' else (a, b)
        v = sorted(sp.sympify(F).free_symbols | sp.sympify(f).free_symbols, key=str)[0]
        F, f, ok = sp.lambdify(v, F, 'mpmath'), sp.lambdify(v, f, 'mpmath'), 0
        for t in map(mp.mpf, ('0.21', '0.37', '0.83', '1.37', '2.3', '3.7')):
            try:
                p, r = f(t), mp.diff(F, t)
            except (ZeroDivisionError, ValueError):
                continue
            if abs(mp.im(p)) + abs(mp.im(r)) > 1e-9:
                continue
            if abs(p - r) > 1e-9 * max(1, abs(p)):
                return False
            ok += 1
        return ok >= 2
    if kind == 'line':
        (p, d), (p2, d2) = a, b
        cr = lambda u, v: (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
        zero = lambda v: all(abs(num(x)) < 1e-9 for x in v)
        return zero(cr(d, d2)) and zero(cr([x - y for x, y in zip(p, p2)], d)) and not zero(d)
    raise ValueError(kind)


class Givens(dict):
    def __getattr__(self, k):
        if k in self:
            return self[k]
        raise AttributeError(k)


def read_givens(text):
    g = Givens()
    for name, latex in TAG.findall(text):
        if name == '!':
            continue
        v = parse(latex)
        if name in g and str(g[name]) != str(v):
            raise ParseError(f'{name} printed with two values')
        g[name] = v
    return g


def total(marks):
    return sum(int(n) for _, n in MARK.findall(marks) if n)


class _Visible(HTMLParser):
    def __init__(self, s):
        super().__init__()
        self.text = ''
        self.feed(s)
        self.close()

    def handle_data(self, d):
        self.text += d


def page_faults(q):
    from html import unescape
    from .. import render
    bad = []
    for what, blocks, src in (('question', render.question(q, 1), [q.stem] + [p.text for p in q.parts]),
                              ('markscheme', render.markscheme(q, 1), [s.text for p in q.parts for _, st in p.methods for s in st])):
        seen = _Visible(''.join(blocks)).text
        want = sum(1 for s in src for m in MATH.findall(unescape(render.clean(s, q.points))))
        got = MATH.findall(seen)
        if len(got) != want or seen.count('$') % 2:
            bad.append(f'{what} page shows {len(got)} of {want} formulas')
        for s in src:
            for m in MATH.findall(unescape(render.clean(s, q.points))):
                if m not in seen:
                    bad.append(f'{what} page lost {m[:50]}')
        if re.search(r'⟦|⟧|{FIG}|\bNone\b|\bnan\b', MATH.sub('', seen)):
            bad.append(f'{what} page shows internal text')
    return bad


from .lines import line_faults
from .rules import rule_faults
from .numbers import number_faults

USE_RULES = True
USE_NUMBERS = True


def givens(q):
    text = q.printed()
    g = read_givens(text)
    g._words = {p.label: re.sub(r'<[^>]*>', '', html_safe(TAG.sub('', p.text))) for p in q.parts}
    g._full = re.sub(r'<[^>]*>', '', html_safe(TAG.sub(r'\2', text)))
    g._asked = {p.label: re.sub(r'<[^>]*>', '', html_safe(TAG.sub(r'\2', p.text))) for p in q.parts}
    g._text = re.sub(r'<[^>]*>', '', html_safe(TAG.sub('', text)))
    return g


def check(q, trust_print=False):
    bad = page_faults(q)
    text = q.printed()
    plain = re.sub(r'<[^>]*>', '', html_safe(TAG.sub('', text)))
    if re.search(r'\d', plain):
        bad.append('untagged number in text: ' + re.search(r'.{0,25}\d.{0,15}', plain).group())
    if TAG.sub(r'\2', text).count('$') % 2 or text.count('{') != text.count('}'):
        bad.append('unbalanced maths')
    for p in q.parts:
        t = re.sub(r'<[^>]*>', ' ', html_safe(p.text)).strip()
        if not any(c in t for c in COMMANDS):
            bad.append(f'({p.label}) has no command term')
    for p in q.parts:
        for a in p.answers:
            if a.sf and any(isinstance(v, mp.mpf) and abs(v) < 1e-9 for v in (a.value if isinstance(a.value, (tuple, list)) else [a.value])):
                bad.append(f'({p.label}) numerical answer is zero')
    try:
        g = givens(q)
    except (ParseError, IndexError, TypeError) as e:
        return bad + [f'cannot read printed givens: {e}']
    if not trust_print:
        for k, v in q.given.items():
            a = v if isinstance(v, (tuple, list)) else (v,)
            b = g[k] if isinstance(g[k], tuple) else (g[k],)
            if len(a) != len(b) or not all(same('expr', x, y) if getattr(sp.sympify(x), 'free_symbols', 0) else close(x, y) for x, y in zip(a, b)):
                bad.append(f'given {k} printed wrongly')
    try:
        sol = VERIFIERS[q.family](g, q.route)
    except Exception as e:
        import traceback
        where = traceback.extract_tb(e.__traceback__)[-1]
        return bad + [f'independent solver failed: {type(e).__name__} {e} ({where.name}:{where.lineno})']
    for p in q.parts:
        if p.label not in sol:
            bad.append(f'({p.label}) not independently solved')
            continue
        got = sol[p.label]
        got = got if isinstance(got, list) else [got]
        if not p.answers:
            bad.append(f'({p.label}) has no answer')
        if len(got) != len(p.answers):
            bad.append(f'({p.label}) answer count differs')
        for a, v in zip(p.answers, got):
            try:
                ok = v is True if a.kind == 'proof' else same(a.kind, a.value, v)
            except Exception as e:
                ok = False
            if not ok:
                bad.append(f'({p.label}) disagreement: {a.tex or "statement"} vs {v}')
    for p in q.parts:
        bad += [f'({p.label}) {m}' for m in line_faults(p)[0]]
        for name, steps in p.methods:
            got = total(''.join(s.marks for s in steps))
            if got != p.marks:
                bad.append(f'({p.label}){name} marks add to {got}, not {p.marks}')
            body = re.sub(r'\s', '', ''.join(TAG.sub(r'\2', s.text) for s in steps))
            for a in p.answers:
                if a.kind != 'proof' and re.sub(r'\s', '', a.tex) not in body:
                    bad.append(f'({p.label}){name} never states {a.tex}')
            for s in steps:
                if re.search(r'\\(?:ldots|dots|cdots|pi|circ|times|ln|sin|cos|mu|theta|lambda|int)[A-Za-z]', re.sub(r'\\(?:times|circ|pi|int|sin|cos|sinh|cosh|dotsc?|intercal|circle\w*)\b', '', s.text)):
                    bad.append(f'({p.label}){name} command runs into a letter')
                if s.text.count('$') % 2 or s.text.count('{') != s.text.count('}'):
                    bad.append(f'({p.label}){name} unbalanced maths in markscheme')
                for c in s.claims:
                    try:
                        ok = c() if callable(c) else (bool(c) if not isinstance(c, tuple) else same('expr', *c) if
                             any(getattr(sp.sympify(x), 'free_symbols', 0) for x in c) else close(*c))
                    except Exception as e:
                        ok = False
                    if not ok:
                        bad.append(f'({p.label}){name} false step: {s.text[:70]}')
        for a in p.answers:
            if a.kind == 'value':
                try:
                    v = parse(re.sub(r'\^\\circ$|\\%$', '', a.tex.split('=')[-1]))
                    if not close(v, a.value, 5.1e-3 if a.sf else 1e-9):
                        bad.append(f'({p.label}) answer printed wrongly: {a.tex}')
                except ParseError as e:
                    bad.append(f'({p.label}) unreadable answer {a.tex}: {e}')
            if q.paper == 1 and (a.sf or sp.sympify(a.value if a.kind != 'proof' and not isinstance(a.value, (tuple, list)) else 0).has(sp.Float)):
                bad.append(f'({p.label}) Paper 1 answer is not exact')
    if USE_RULES and not bad:
        bad += rule_faults(q, g, sol)
    if USE_RULES and USE_NUMBERS and not bad:
        bad += number_faults(q, g)
    lo, hi = SECTION_MARKS[q.section]
    if not lo <= q.marks <= hi:
        bad.append(f'{q.marks} marks is outside section {q.section} range')
    return bad
