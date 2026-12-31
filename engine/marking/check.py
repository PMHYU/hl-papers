import re
import mpmath as mp
import sympy as sp
from ..core import TAG, sf3
from ..verify import _grid, close, plain, same
from . import reader as rd
from .reader import Unreadable

UNICODE = {**rd.GREEK}


def spoken(label):
    s = re.sub(r'\\bar\{?([a-zA-Z])\}?', lambda m: m[1] + '\u0304', label)
    s = re.sub(r'\\(?:mathrm|text|operatorname)\{([^}]*)\}', r'\1', s)
    s = re.sub(r'\\([a-zA-Z]+)', lambda m: UNICODE.get(m[1], m[1]), s)
    s = re.sub(r'\^\{?(\d)\}?', lambda m: '⁰¹²³⁴⁵⁶⁷⁸⁹'[int(m[1])], s)
    return re.sub(r'_\{?(\d)\}?', lambda m: '₀₁₂₃₄₅₆₇₈₉'[int(m[1])], s)


def boxes(part):
    out = []
    shown = [a for a in part.answers if a.kind != 'proof' and not a.shown]
    for i, a in enumerate(part.answers):
        if a.kind == 'proof' or a.shown:
            continue
        if a.kind == 'tuple' and len(a.names) == len(a.value) > 1:
            out += [dict(ans=i, idx=j, label=f'{n} =', kind='value', hint='') for j, n in enumerate(a.names)]
            continue
        if a.kind == 'line' and not any(a.value[0]):
            out.append(dict(ans=i, idx=1, label='', kind='dir', hint='(x, y, z)'))
            continue
        if a.kind == 'line':
            out += [dict(ans=i, idx=0, label='r =', kind='vec', hint='(x, y, z)'), dict(ans=i, idx=1, label='+ λ', kind='vec', hint='(x, y, z)')]
            continue
        m = re.match(r"([A-Za-z]'?|\\[a-z]+)(=|\()", a.tex)
        lab = ''
        if a.names:
            lab = a.names[0]
        elif m and not re.match(r'\\(frac|sqrt|ln|log|sin|cos|tan|left|arc|pi|mathrm|boldsymbol|begin)', m[1]):
            lab = m[1].lstrip('\\') + (' =' if m[2] == '=' and a.kind != 'eqn' else '')
            lab = UNICODE.get(lab.split(' ')[0], lab.split(' ')[0]) + lab[len(lab.split(' ')[0]):]
        if a.kind == 'eqn':
            lab = ''
        hint = {'set': 'separate values with commas', 'interval': 'like 1 < x < 5', 'region': 'like x < 1 or 2 < x < 5', 'eqn': 'an equation',
                'tuple': '(x, y)' if a.kind == 'tuple' and len(a.value) == 2 else '(x, y, z)', 'expr': '', 'deriv': '', 'antideriv': ''}.get(a.kind, '')
        if a.kind == 'value' and lab == '' and len(shown) > 1:
            lab = f'Answer {len(out) + 1}'
        out.append(dict(ans=i, idx=None, label=lab, kind=a.kind, hint=hint))
    for b in out:
        b['label'] = spoken(b['label'])
    if len(out) > 1:
        for k, b in enumerate(out):
            if not b['label']:
                b['label'] = f'Answer {k + 1}'
    return out


def figures(t):
    t = re.sub(r'\s*\*?\s*10\s*\^\s*(\(\s*-?\d+\s*\)|-?\d+)\s*$', '', t)
    m = re.fullmatch(r'[-+]?(\d*)\.?(\d*)', t.replace(' ', ''))
    if not m or not (m[1] or m[2]):
        return None
    d = (m[1] + m[2]).lstrip('0')
    return len(d) or 1


def places(t):
    return len(t.split('.')[1]) if '.' in t else 0


def percent(t):
    d = places(t)
    n = t.replace('.', '').lstrip('+-').zfill(d + 3)
    return ('-' if t[:1] == '-' else '') + n[:-(d + 2)] + '.' + n[-(d + 2):]


def f_(v):
    return mp.mpmathify(sp.N(v, 30)) if isinstance(v, sp.Basic) else mp.mpmathify(v)


def rounded(part, a, v):
    if a.sf:
        return True
    e = sp.sympify(v)
    return getattr(part, 'gdc_paper', False) and not re.search('exact|in terms of', part.text) and not e.free_symbols and not e.is_integer


def number_ok(x, typed, want, sf, band=None):
    pw = re.search(r'\d\s*\*?\s*10\s*\^\s*\(?\s*(-?\d+)\s*\)?\s*$', typed)
    if pw and re.match(r'\s*[-+]?[\d.]+\s*\*', typed):
        k = mp.mpf(10) ** int(pw[1])
        return number_ok(f_(x) / k, typed.split('*')[0].strip(), f_(want) / k, sf, None if band is None else f_(band) / k)
    a, b = f_(x), f_(want)
    if abs(a - b) <= mp.mpf('1e-12') * max(1, abs(b)):
        return 'right'
    dec = bool(re.search(r'\d*\.\d', typed))
    if mp.im(a) or mp.im(b):
        return ''
    n = figures(typed)
    if not sf:
        if dec and b and abs(a - b) <= mp.mpf('.006') * abs(b) and (n is None or n >= 2):
            return 'decimal'
        return ''
    def near(v):
        r3 = mp.mpf(sf3(v).replace(r'\,', ''))
        if n is None:
            return dec and abs(a - v) <= mp.mpf('.0005') * abs(v)
        if abs(a - r3) < mp.mpf('1e-15') * max(1, abs(r3)) and n >= 3:
            return True
        z = len(typed) - len(typed.rstrip('0')) if re.fullmatch(r'[-+]?\d+', typed) else 0
        if z and n - z > 3:
            return abs(a - v) <= mp.mpf(10) ** z
        return n > 3 and abs(a - v) <= mp.mpf(10) ** -places(typed) * mp.mpf('1.0000001')
    if near(b):
        return 'right'
    if band is not None:
        lo, hi = sorted((b, f_(band)))
        if near(f_(band)) or (n is not None and n >= 3 and lo <= a <= hi):
            return 'band'
    if n is not None and n <= 3:
        unit = mp.mpf(10) ** -places(typed) if '.' in typed else mp.mpf(10) ** (len(typed.strip('-+')) - len(typed.strip('-+').rstrip('0')))
        r3 = mp.mpf(sf3(b).replace(r'\,', ''))
        if abs(a - r3) < mp.mpf('1e-15') or (n < 3 and abs(a - b) <= unit / 2):
            return 'figures'
    return ''


SAY = {'figures': 'Your value is right, but it needs three significant figures. An examiner would not give the accuracy mark.',
       'decimal': 'This looks like the right value as a decimal, but the question needs an exact answer.',
       'band': 'Accepted. It differs slightly because an earlier value was rounded. Keep unrounded values in your calculator.'}


def generic(x, want, sf):
    a, b = f_(x), f_(want)
    if mp.im(a) or mp.im(b) or not b or not a:
        return ''
    tol = mp.mpf('.006') if sf else mp.mpf('1e-9')
    hit = lambda v: abs(a - v) <= tol * abs(v)
    if hit(-b):
        return 'The size is right but the sign is wrong.'
    if hit(1 / b) and abs(abs(b) - 1) > .01:
        return 'You have the reciprocal of the answer. Check which way up your fraction is.'
    if sf and (hit(b * 180 / mp.pi) or hit(b * mp.pi / 180)):
        return 'Your answer is in degrees where radians are needed, or the other way round. Check the angle unit.'
    if sf and any(hit(b * mp.mpf(10) ** k) for k in (-3, -2, -1, 1, 2, 3)):
        return 'The digits are right but the decimal point is in the wrong place.'
    if sf and abs(a - b) <= mp.mpf('.02') * abs(b):
        return 'You are very close, so this is probably rounding too early. Keep unrounded values until the last step.'
    return ''


def slip_hit(part, a, got, idx=None):
    for v, why in part.slips:
        try:
            if a.kind == 'value' and not isinstance(v, (tuple, list)):
                if number_ok(got[0], got[1], v, a.sf) in ('right', 'figures'):
                    return why
            elif a.kind in ('tuple', 'set', 'interval') and isinstance(v, (tuple, list)) and got and len(got) == len(v):
                if a.kind == 'set':
                    left = list(v)
                    for x, t in got:
                        k = next((y for y in left if number_ok(x, t, y, a.sf) in ('right', 'figures')), None)
                        if k is None:
                            break
                        left.remove(k)
                    else:
                        return why
                elif all(number_ok(x, t, y, a.sf) in ('right', 'figures') for (x, t), y in zip(got, v)):
                    return why
            elif a.kind in ('expr', 'eqn', 'deriv', 'antideriv') and not isinstance(v, (tuple, list)):
                if same('eqn' if a.kind == 'eqn' else 'expr', got, v):
                    return why
        except Exception:
            continue
    return ''


def agree_expr(kind, got, want):
    got, want = plain(sp.sympify(got)), plain(sp.sympify(want))
    if kind == 'antideriv':
        got = got.subs({sp.Symbol('C'): 0, sp.Symbol('c'): 0})
    if not got.free_symbols <= want.free_symbols and kind != 'eqn':
        return False
    if kind == 'eqn':
        return same('eqn', got, want)
    pos = want.has(sp.log) or any(p.exp.is_Rational and not p.exp.is_Integer for p in want.atoms(sp.Pow))
    diffs, cplx = [], want.has(sp.I)
    more = [{s: sp.Rational(b) + sp.Rational(i, 17) for i, s in enumerate(sorted(want.free_symbols, key=str))} for b in ('0.03', '0.07', '-0.04', '-0.09', '0.13', '0.58', '-0.29', '6.3', '9.7', '14.9', '31.3', '77.7', '-5.3', '-12.1')]
    whole = any(p.base.is_number and sp.re(p.base) < 0 and p.exp.free_symbols for p in want.atoms(sp.Pow))
    for pt in [{s: sp.Integer(j + i) for i, s in enumerate(sorted(want.free_symbols, key=str))} for j in range(1, 9)] if whole else list(_grid([want], pos)) + ([] if pos and not want.has(sp.log, sp.Pow) else more):
        a, b = sp.N(got.subs(pt), 20), sp.N(want.subs(pt), 20)
        if not (a.is_number and b.is_number) or a.has(sp.nan, sp.zoo, sp.oo) or b.has(sp.nan, sp.zoo, sp.oo) or (abs(sp.im(b)) > 1e-9 and not cplx):
            continue
        diffs.append(sp.Abs(a - b) if cplx else sp.re(a) - b if abs(sp.im(a)) < 1e-9 else sp.I)
    if not want.free_symbols:
        return bool(diffs) and abs(diffs[0]) < 1e-9
    if len(diffs) < 3 or sp.I in diffs:
        return False
    base = diffs[0] if kind == 'antideriv' else 0
    return all(abs(d - base) < 1e-9 * max(1, abs(d)) for d in diffs)


def res(status, tex='', note=''):
    return dict(status=status, tex=tex, note=note)


def one(part, box, text, wide=False):
    a = part.answers[box['ans']]
    s = rd.tidy(text)
    if not s:
        return res('blank')
    kind = box['kind']
    lead = re.compile(r"^\s*[A-Za-z]'?\s*(?==)")
    if kind == 'value':
        n, t = rd.number(s, wide)
        if s.endswith('%') and '%' not in part.text and figures(t):
            n.v, t = n.v / 100, percent(t)
        i = box['idx']
        want = a.value if i is None else a.value[i]
        r = number_ok(n.v, t, want, rounded(part, a, want), a.band if i is None else (a.band[i] if isinstance(a.band, (tuple, list)) else None))
        if r in ('right', 'band'):
            if 'in the form' in part.text and len(n.v.atoms(sp.log)) > len(sp.sympify(want).atoms(sp.log)):
                return res('form', n.t, 'The value is right, but the question asks for a single logarithm.')
            return res('right', n.t, SAY.get(r, ''))
        if r:
            return res('form', n.t, SAY[r])
        why = ''
        if i is None:
            why = slip_hit(part, a, (n.v, t))
        return res('wrong', n.t, why or generic(n.v, want, a.sf))
    if kind == 'dir':
        v = rd.coords(s, 3, wide)
        tex = r'\begin{pmatrix}' + r'\\'.join(n.t for n, _ in v) + r'\end{pmatrix}'
        return res('right', tex, 'Any non-zero multiple of this vector is correct.') if parallel([n.v for n, _ in v], a.value[1]) else res('wrong', tex)
    if kind == 'vec':
        v = rd.coords(s, 3, wide)
        return dict(res('read', r'\begin{pmatrix}' + r'\\'.join(n.t for n, _ in v) + r'\end{pmatrix}'), vals=[n.v for n, _ in v])
    if kind == 'set':
        v = rd.numbers(s, wide)
        tex = r',\;'.join(n.t for n, _ in v)
        left, bad, forms = list(a.value), [], []
        for n, t in v:
            hit = next(((k, r) for r_ok in (('right', 'band'), ('figures', 'decimal')) for k, y in enumerate(left) for r in [number_ok(n.v, t, y, rounded(part, a, y))] if r in r_ok), None)
            if hit:
                left.pop(hit[0])
                forms.append(hit[1])
            else:
                bad.append(n)
        if not left and not bad:
            f = next((r for r in forms if r in ('figures', 'decimal')), None)
            return res('form', tex, SAY[f]) if f else res('right', tex)
        why = slip_hit(part, a, [(n.v, t) for n, t in v])
        good = len(a.value) - len(left)
        if not why and good:
            why = f'{good} of your values {"is" if good == 1 else "are"} right.' + (f' {len(left)} {"is" if len(left) == 1 else "are"} missing.' if left and not bad else '') + (
                ' The rest should not be there. Check them against the original equation and the domain.' if bad and not left else '')
        return res('wrong', tex, why)
    if kind == 'tuple':
        v = rd.coords(s, len(a.value), wide)
        vec = 'pmatrix' in a.tex
        tex = r'\begin{pmatrix}' + r'\\'.join(n.t for n, _ in v) + r'\end{pmatrix}' if vec else r'\left(' + r',\,'.join(n.t for n, _ in v) + r'\right)'
        rs = [number_ok(n.v, t, y, rounded(part, a, y)) for (n, t), y in zip(v, a.value)]
        if all(r in ('right', 'band') for r in rs):
            return res('right', tex)
        if 'perpendicular to both' in part.text and parallel([n.v for n, _ in v], a.value):
            return res('right', tex, 'Any non-zero multiple of this vector is correct.')
        if all(rs):
            return res('form', tex, SAY[next(r for r in rs if r in ('figures', 'decimal'))])
        why = slip_hit(part, a, [(n.v, t) for n, t in v])
        ok = sum(r in ('right', 'band') for r in rs)
        return res('wrong', tex, why or (f'{ok} of the {len(rs)} numbers {"is" if ok == 1 else "are"} right.' if ok else ''))
    if kind == 'interval':
        lo, hi, il, ih, tex, (tl, th) = rd.interval(s, wide)
        x, y = number_ok(lo, tl, a.value[0], rounded(part, a, a.value[0])), number_ok(hi, th, a.value[1], rounded(part, a, a.value[1]))
        body = a.tex.replace('&lt;', '<')
        signs = re.findall(r'\\leq|\\geq|<|>', body)
        wl, wh = signs[0] != '<', signs[-1] != '<'
        if re.search('increasing|decreasing|concave', part.text):
            wl, wh = il, ih
        if x == y == 'right':
            if (il, ih) == (wl, wh):
                return res('right', tex)
            return res('wrong', tex, 'Your end points are right, but check whether each one is included (< or ≤).')
        if x and y and (il, ih) == (wl, wh):
            return res('form', tex, SAY[x if x != 'right' else y])
        why = slip_hit(part, a, [(lo, tl), (hi, th)])
        return res('wrong', tex, why or ('One of your end points is right.' if 'right' in (x, y) else ''))
    if kind == 'region':
        got, tex = rd.region(s, wide)
        num = lambda v: float(sp.N(v))
        got, want = sorted(got, key=lambda t: num(t[0])), sorted(a.value, key=lambda t: num(t[0]))
        shut, also = 'leq' in a.tex or 'geq' in a.tex, ()
        match = lambda: len(got) == len(want) and all(end(p[0], r[0], p[4][0]) and end(p[1], r[1], p[4][1]) for p, r in zip(got, want))
        def end(u, v, t='e'):
            u, v = sp.sympify(u), sp.sympify(v)
            return u == v if u.is_infinite or v.is_infinite else number_ok(u, t, v, a.sf) in ('right', *also)
        if match():
            flags = [f for (u, v, i, j, _) in got for w, f in ((u, i), (v, j)) if not sp.sympify(w).is_infinite]
            if all(f == shut for f in flags):
                return res('right', tex)
            return res('wrong', tex, 'Your end points are right, but check whether each one is included (< or ≤).')
        also = ('figures', 'decimal')
        if match():
            return res('form', tex, SAY['figures' if a.sf else 'decimal'])
        w_ = [w for t in want for w in t if not sp.sympify(w).is_infinite]
        g_ = [(w, t) for p in got for w, t in zip(p[:2], p[4]) if not sp.sympify(w).is_infinite]
        also = ()
        if len(g_) == len(w_) and all(any(end(u, v, t) for v in w_) for u, t in g_):
            return res('wrong', tex, 'Your critical values are right, but you chose the wrong regions. Test one value from each region.')
        return res('wrong', tex, 'Some of your end points are right.' if any(end(u, v, t) for u, t in g_ for v in w_) else '')
    if kind == 'eqn':
        n = rd.equation(s, wide)
        if agree_expr('eqn', n.v, a.value):
            if 'integer coefficients' in part.text:
                e = sp.expand(n.v)
                cs = sp.Poly(e, *sorted(e.free_symbols, key=str)).coeffs()
                if not all(c.is_Integer for c in cs):
                    return res('form', n.t, 'The equation is right, but the question asks for integer coefficients. Multiply through by the denominator.')
            return res('right', n.t)
        return res('wrong', n.t, slip_hit(part, a, n.v))
    n = rd.expr(rd.rhs(s), wide)
    if agree_expr(kind, n.v, a.value):
        if 'partial fractions' in part.text and not (n.v.is_Add and all(sp.degree(sp.denom(sp.together(x))) == 1 for x in n.v.args)):
            return res('form', n.t, 'This equals f(x), but it is not split into partial fractions yet.')
        return res('right', n.t)
    allowed = sp.sympify(a.value).free_symbols
    extra = {str(x) for x in n.v.free_symbols} - {str(x) for x in allowed} - ({'C', 'c'} if kind == 'antideriv' else set())
    why = slip_hit(part, a, n.v)
    if not why and extra:
        why = 'Your answer contains ' + ', '.join(sorted(extra)) + ', which should not be there.' if len(extra) < 4 else ''
    if not why:
        try:
            if agree_expr(kind, -n.v, a.value):
                why = 'The size is right but the sign is wrong.'
            elif allowed and kind != 'antideriv' and agree_expr('antideriv', n.v, a.value):
                why = 'Your answer differs from the correct one only by a constant.'
        except Exception:
            pass
    return res('wrong', n.t, why)


def parallel(u, v):
    if not any(x != 0 for x in u):
        return False
    m = sp.Matrix([list(map(sp.sympify, u)), list(map(sp.sympify, v))])
    return m.rank(simplify=True) == 1


def safe(part, box, text):
    try:
        r = one(part, box, text)
    except Unreadable as e:
        return res('unread', '', str(e))
    except (RecursionError, ValueError, TypeError, ZeroDivisionError, OverflowError, sp.PolynomialError, NotImplementedError, AttributeError):
        return res('unread', '', 'I can’t read this answer. Check the brackets and try again.')
    if r['status'] == 'wrong':
        try:
            w = one(part, box, text, wide=True)
            if w['status'] == 'right' and w['tex'] != r['tex']:
                return res('unread', r['tex'], 'Add brackets to show exactly what the function or power applies to, for example ln(9/2) or e^(2x).')
        except Exception:
            pass
    return r


def judge(part, texts):
    bs = boxes(part)
    out = [safe(part, b, t) for b, t in zip(bs, texts)]
    for i, b in enumerate(bs):
        if b['kind'] == 'vec' and b['idx'] == 0 and i + 1 < len(bs):
            p, d = out[i], out[i + 1]
            if p['status'] == d['status'] == 'read':
                point, direction = part.answers[b['ans']].value
                dv = parallel(d['vals'], direction)
                gap = [x - y for x, y in zip(p['vals'], point)]
                pv = all(sp.simplify(g) == 0 for g in gap) or parallel(gap, direction)
                out[i], out[i + 1] = res('right' if pv else 'wrong', p['tex'], '' if pv else 'This point is not on the line.'), res(
                    'right' if dv else 'wrong', d['tex'], '' if dv else 'This is not the direction of the line.')
            else:
                for j in (i, i + 1):
                    if out[j]['status'] == 'read':
                        out[j] = res('unread', out[j]['tex'], 'Fill in both vectors.')
    free = [i for i, b in enumerate(bs) if b['idx'] is None and not part.answers[b['ans']].names and b['label'].startswith('Answer')]
    if len(free) > 1 and any(out[i]['status'] == 'wrong' for i in free):
        import itertools
        kinds = {bs[i]['kind'] for i in free}
        if len(kinds) == 1 and len(free) <= 3:
            for perm in itertools.permutations(free):
                alt = [safe(part, bs[j], texts[i]) for i, j in zip(free, perm)]
                if all(r['status'] in ('right', 'form') for r in alt):
                    for i, r in zip(free, alt):
                        out[i] = r
                    break
    return bs, out
