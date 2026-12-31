import re
import mpmath as mp
import sympy as sp
from ..core import MATH, TAG, num
from ..tex import parse, ParseError

DEC = re.compile(r'\d*\.\d+')
CALC = re.compile(r'^(.*?)\\;\\;\((-?[\d.]+(?:\\ldots)?)(?:\^\\circ|\\%)?\)(.*)$', re.S)


def pieces(tex):
    out, d, cur, rel, i = [], 0, '', '', 0
    while i < len(tex):
        m = re.match(r'\\left[(\[|.{]|\\left\\[{|]|\\right[)\].}|]|\\right\\[}|]|\\(leq|geq|approx|neq|Rightarrow|pm|in|times)(?![a-z])', tex[i:])
        t = m.group() if m else tex[i]
        d += t.startswith('\\left') and not t.startswith('\\leq') or t in '({['
        d -= t.startswith('\\right') or t in ')}]'
        if d == 0 and t in ('=', '<', '>', '\\leq', '\\geq', '\\approx', '\\neq', '\\in'):
            out.append((rel, cur))
            rel, cur = t, ''
        else:
            cur += t
        i += len(t)
    return out + [(rel, cur)]


def value(t, env=None):
    env = env or {}
    t = re.sub(r'\\[,;:!]|\\\s|&nbsp;', lambda m: m.group() if m.group() == r'\,' else ' ', t).strip().rstrip('.,;').strip()
    t = re.sub(r'\\;?\((\\text\{[^}]*\}(\^\{?-?\d\}?)?|\\%|\+c)\)$|\\text\{[^}]*\}(\^\{?-?\d\}?)?$', '', t).strip()
    t = re.sub(r'\\log_(\d)', r'\\log_{\1}', t)
    if not t or re.search(r'\\(text|pm|ldots\+|sum|int|lim|overrightarrow|boldsymbol|begin|cdots|hat|mathbb|mid)|,(?!\d{3})|(?<![a-z])[A-Za-z]_|\^\\circ|\\%|\\left\[|;', t.replace(r'\,', '')):
        return None
    if re.search(r"(?<![a-z\\])[fghsvdLEMPST]'*(_\w|_\{[^}]*\})?\s*(\\left)?\(", t):
        return None
    try:
        ev = lambda s: (lambda w: w if isinstance(w, (tuple, list)) or not env else sp.sympify(w).subs(env))(parse(s.replace(r'\ldots', ' ')))
        v = ev(t)
        prec = 0.0
        if not isinstance(v, (tuple, list)) and not sp.sympify(v).free_symbols:
            for m in DEC.finditer(t):
                x = m.group()
                if t.startswith(r'\ldots', m.end()) or len(x.replace('.', '').lstrip('0')) > 2:
                    y = f'{float(x) + 10.0 ** -len(x.split(".")[1]):.{len(x.split(".")[1])}f}'
                    prec += abs(complex(num(ev(t[:m.start()] + y + t[m.end():]) - v)))
    except (ParseError, IndexError, TypeError, ValueError, KeyError, ZeroDivisionError):
        return None
    if isinstance(v, (tuple, list)) or v is None or sp.sympify(v).has(sp.zoo, sp.nan, sp.oo):
        return None
    return sp.sympify(v), prec


def agree(a, b):
    (x, p), (y, q) = a, b
    if x.free_symbols or y.free_symbols:
        return None
    x, y = complex(num(x)), complex(num(y))
    big = max(abs(x), abs(y))
    return abs(x - y) <= max(1e-9 * big, 1.1 * (p + q), 1e-12)


def line_faults(part):
    from . import same
    bad, seen = [], 0
    for _, steps in part.methods:
        last = None
        for s in steps:
            if s.text.startswith('<i>'):
                continue
            segs = [m[1:-1] for m in MATH.findall(TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>'))]
            for n, seg in enumerate(segs):
                if re.search(r'\\d?frac\{0\}\{0*[1-9]\d*\}|\\d?frac\{0*[1-9]\d*\}\{0\}', seg):
                    bad.append(f'fraction with one zero: {seg[:60]}')
                ps = pieces(seg)
                prev = last if n == 0 and ps[0][1].strip() == '' and ps[0][0] == '' and s.text.lstrip().startswith('$') else None
                chain = prev is not None
                for rel, t in (ps[1:] if ps[0][1].strip() == '' else ps):
                    c = CALC.match(t)
                    if c:
                        t = c[2]
                        a, b = value(c[1]), value(t.replace(r'\ldots', ''))
                        if a and b and not a[0].free_symbols:
                            seen += 1
                            whole = c[1].split('=')[-1].split('approx')[-1].replace(r'\,', '').strip(' -')
                            whole = whole if whole.isdigit() else ''
                            if len(whole) > 3 and whole[3:].strip('0') and c[2].endswith('ldots'):
                                bad.append(f'not three significant figures: {seg[:60]}')
                            if abs(a[0] - b[0]) > sp.Rational(51, 100) * sp.Integer(10) ** (-len(c[1].split('.')[1].strip(' \\,')) if '.' in c[1] else len(c[2].replace(r'\ldots', '').lstrip('-').split('.')[0]) - 3):
                                bad.append(f'rounding: {seg[:60]}')
                    v = value(t)
                    if rel in ('=', '\\approx') and prev and v:
                        ok = agree(prev, v)
                        if ok is None and chain and rel == '=' and prev[0].free_symbols == v[0].free_symbols and not prev[1] and not v[1]:
                            ok = same('expr', prev[0], v[0])
                        if ok is not None:
                            seen += 1
                            if not ok:
                                bad.append(f'arithmetic: {seg[:80]}')
                    prev = v
                last = prev
            if not re.search(r'\$(\s|&nbsp;)*$', s.text):
                last = None
    more, k = with_solution(part)
    vec, m = vector_lines(part)
    par, n = parameter_lines(part)
    return bad + more + vec + par, seen + k + m + n


PM = r'\\begin\{pmatrix\}(?:(?!\\begin).)*?\\end\{pmatrix\}'


def vector_lines(part):
    def read(t):
        t = t.strip()
        m = re.fullmatch(rf'({PM})\s*(?:\\times\s*({PM}))?', t, re.S)
        if not m:
            return None
        try:
            v = [[sp.sympify(c) for c in parse(w)] for w in m.groups() if w]
        except (ParseError, IndexError, TypeError, ValueError, KeyError, ZeroDivisionError):
            return None
        if any(len(w) != 3 for w in v):
            return None
        if len(v) == 1:
            return v[0]
        a, b = v
        return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]
    bad, seen = [], 0
    for _, steps in part.methods:
        last = None
        for s in steps:
            if s.text.startswith('<i>'):
                continue
            segs = MATH.findall(TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>'))
            now = None
            for n, seg in enumerate(segs):
                sides = re.split(r'(?<!\\)=(?![^{]*\\end\{pmatrix\})', seg[1:-1])
                prev = last if n == 0 and not sides[0].strip() and s.text.lstrip().startswith('$=') else None
                for t in sides:
                    v = read(t) if t.strip() else prev
                    if v and prev and t.strip():
                        seen += 1
                        if any(abs(complex(num(d.subs({x: sp.Rational(37 + 11*i, 29) for i, x in enumerate(sorted(d.free_symbols, key=str))})))) > 0.006 for d in map(lambda x, y: sp.expand(x - y), v, prev)):
                            bad.append(f'vectors: {seg[:80]}')
                    prev = v
                now = prev
            last = now
    return bad, seen


def parameter_lines(part):
    bad, seen = [], 0
    names = {'lambda': sp.Symbol('lambda'), 'mu': sp.Symbol('mu')}
    for _, steps in part.methods:
        rows, found = [], []
        for s in steps:
            segs = [] if s.text.startswith('<i>') else [m[1:-1] for m in MATH.findall(TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>'))]
            got, eqs = {}, []
            for seg in segs:
                m = re.fullmatch(r'\\(lambda|mu)\s*=(.*)', seg.strip(), re.S)
                c = m and CALC.match(m[2])
                v = value(c[2].replace(r'\ldots', '') if c else m[2]) if m else None
                if v and not v[0].free_symbols:
                    got.setdefault(names[m[1]], []).append(v[0])
                elif '=' in seg:
                    eqs.append(seg)
            rows.append(eqs)
            found.append(got)
        for i, eqs in enumerate(rows):
            env = next((g for g in found[i:] if g), {})
            for seg in eqs:
                ps = pieces(seg)
                if 'pmatrix' in seg:
                    sides = re.split(r'(?<!\\)=(?![^{]*\\end\{pmatrix\})', seg)
                    if len(sides) != 2 or seg.count(r'\begin') < 3 or re.search(r'\\(times|cdot|boldsymbol|overrightarrow)', seg):
                        continue
                    for k in range(3):
                        cut = [re.sub(PM, lambda m: r'\left(' + re.sub(r'\\(begin|end)\{pmatrix\}', '', m.group()).split('\\\\')[k] + r'\right)' if m.group().count('\\\\') == 2 else ';', t, flags=re.S) for t in sides]
                        a, b = value(cut[0]), value(cut[1])
                        ok = agree(a, b) if a and b else None
                        if ok is not None:
                            seen += 1
                            if not ok:
                                bad.append(f'sum of vectors: {seg[:80]}')
                                break
                    continue
                if len(ps) != 2 or ps[1][0] != '=' or CALC.match(ps[1][1]):
                    continue
                a, b = value(ps[0][1]), value(ps[1][1])
                free = (a[0].free_symbols | b[0].free_symbols) if a and b else set()
                if not free or not free <= set(env):
                    continue
                envs = [{}]
                for x in free:
                    envs = [{**e, x: v} for e in envs for v in env[x]]
                hits = [agree((sp.sympify(a[0]).subs(e), a[1]), (sp.sympify(b[0]).subs(e), b[1])) for e in envs]
                seen += 1
                if not any(h or h is None for h in hits) and not any(abs(complex(num((a[0] - b[0]).subs(e)))) < 1e-4 * (1 + abs(complex(num(a[0].subs(e))))) for e in envs):
                    bad.append(f'does not hold at the printed parameter: {seg[:80]}')
    return bad, seen


def with_solution(part):
    known = {}
    for a in part.answers:
        if a.kind == 'value':
            m = re.match(r'\\(sin|cos|tan) (x|\\theta)=', a.tex)
            if m:
                known.setdefault(m[2], [{'sin': sp.asin, 'cos': sp.acos, 'tan': sp.atan}[m[1]](a.value)])
                continue
            for m in re.finditer(r'([a-zA-Z]|\\theta|\\lambda|\\mu)=', a.tex):
                known.setdefault(m[1], [a.value])
        if a.kind in ('value', 'set'):
            vals = [a.value] if a.kind == 'value' else list(a.value)
            for _, steps in part.methods:
                last = next((s for s in reversed(steps) if s.marks and 'A' in s.marks), None)
                m = last and re.match(r'(?:.*[a-z] )?\$([a-zA-Z]|\\theta|\\lambda|\\mu)(=|\\approx)', last.text)
                if m:
                    known.setdefault(m[1], [v * sp.pi / 180 for v in vals] if a.tex.endswith(r'^\circ') else vals)
        if a.kind == 'tuple' and a.names:
            for n, v in zip(a.names, a.value):
                if len(n) == 1:
                    known.setdefault(n, [v])
    if not known or len(part.answers) > 1:
        return [], 0
    bad, seen = [], 0
    names = list(known)
    envs = [{sp.Symbol(n.strip('\\')): sp.sympify(known[n][i % len(known[n])]) if not isinstance(known[n][i % len(known[n])], mp.mpf) else sp.Float(str(known[n][i % len(known[n])]), 30)
             for n in names} for i in range(max(len(known[n]) for n in names))]
    for _, steps in part.methods:
        for s in steps:
            if s.text.startswith('<i>') or re.search('reject|not possible|no solution|discard|differentiat|formula| or |interval|assum', s.text):
                continue
            for m in MATH.findall(TAG.sub(r'\2', s.text).replace('&lt;', '<').replace('&gt;', '>')):
                ps = pieces(m[1:-1])
                for (_, l), (rel, t) in zip(ps, ps[1:]):
                    if rel != '=' or CALC.match(t) or ',' in t.replace(r'\,', '') or r'\;' in l + t or r'\mathrm{d}' in l + t:
                        continue
                    raw = value(l), value(t)
                    if not all(raw) or not (raw[0][0].free_symbols | raw[1][0].free_symbols) or not (raw[0][0].free_symbols | raw[1][0].free_symbols) <= set(envs[0]):
                        continue
                    hits = []
                    for e in envs:
                        a, b = value(l, e), value(t, e)
                        ok = agree(a, b) if a and b else None
                        if ok is not None:
                            hits.append(ok)
                    if hits:
                        seen += 1
                        if not any(hits):
                            bad.append(f'does not hold at the answer: {m[:80]}')
    return bad, seen
