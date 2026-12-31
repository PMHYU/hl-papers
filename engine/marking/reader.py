import re
import sympy as sp

GREEK = {'alpha': 'α', 'beta': 'β', 'gamma': 'γ', 'delta': 'δ', 'theta': 'θ', 'lambda': 'λ', 'mu': 'μ', 'sigma': 'σ', 'phi': 'φ', 'omega': 'ω', 'rho': 'ρ'}
UNGREEK = {v: k for k, v in GREEK.items()}
cosec = sp.csc
FN = {'arcsin': sp.asin, 'arccos': sp.acos, 'arctan': sp.atan, 'asin': sp.asin, 'acos': sp.acos, 'atan': sp.atan, 'cosec': cosec, 'csc': cosec,
      'sin': sp.sin, 'cos': sp.cos, 'tan': sp.tan, 'sec': sp.sec, 'cot': sp.cot, 'ln': sp.log, 'log': None, 'exp': sp.exp, 'sqrt': sp.sqrt, 'cbrt': sp.cbrt, 'abs': sp.Abs}
FNTEX = {'arcsin': r'\arcsin', 'arccos': r'\arccos', 'arctan': r'\arctan', 'asin': r'\arcsin', 'acos': r'\arccos', 'atan': r'\arctan',
         'cosec': r'\operatorname{cosec}', 'csc': r'\operatorname{cosec}', 'sin': r'\sin', 'cos': r'\cos', 'tan': r'\tan', 'sec': r'\sec', 'cot': r'\cot', 'ln': r'\ln', 'log': r'\log'}
INVERSE = {'sin': 'arcsin', 'cos': 'arccos', 'tan': 'arctan'}
WORDS = sorted(list(FN) + list(GREEK) + ['pi'], key=len, reverse=True)
SUP = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁻ⁿˣ', '0123456789-nx')


class Unreadable(ValueError):
    pass


def tidy(s):
    s = (s or '').strip()
    if len(s) > 300:
        raise Unreadable('This answer is too long to read.')
    s = re.sub('[⁰¹²³⁴⁵⁶⁷⁸⁹⁻ⁿˣ]+', lambda m: '^(' + m.group().translate(SUP) + ')', s)
    for a, b in (('−', '-'), ('–', '-'), ('×', '*'), ('·', '*'), ('÷', '/'), ('≤', '<='), ('≥', '>='), ('⩽', '<='), ('⩾', '>='), ('π', ' pi '), ('√', ' sqrt '), ('**', '^'), ('+-', '±'), ('+/-', '±'),
                 ('’', "'"), ('{', '('), ('}', ')'), ('\n', ' '), ('…', ''), ('...', '')):
        s = s.replace(a, b)
    s = re.sub(r'(?<=\d)\s*[xX]\s*(?=10\s*\^)', '*', s)
    s = re.sub(r'(?<=\d)\s*[Eᴇ]\s*([+-]?\d+)(?![\d.])', lambda m: f'*10^({int(m[1])})', s)
    return re.sub(r'(?<![\d.])(\d{1,3})((?: \d{3})+)(?![\d])', lambda m: m[1] + m[2].replace(' ', ''), s)


class Node:
    __slots__ = ('v', 't', 'p', 'in_')

    def __init__(self, v, t, p, in_=None):
        self.v, self.t, self.p, self.in_ = v, t, p, in_ or t

    def at(self, p):
        return self.t if self.p >= p else rf'\left({self.t}\right)'


class Typed:
    TOK = re.compile(r"\s*(?:(\d+(?:\.\d*)?|\.\d+)|([A-Za-zα-ωΑ-Ω]+)|(.))")

    def __init__(self, s, wide=False):
        self.wide, self.bars, self.t, self.i = wide, 0, [], 0
        for num, word, ch in self.TOK.findall(s):
            if num:
                self.t.append(('n', num))
            elif word:
                while word:
                    w = next((w for w in WORDS if word.lower().startswith(w)), None)
                    if w:
                        self.t.append(('f', w) if w in FN else ('v', w))
                        word = word[len(w):]
                    else:
                        self.t.append(('v', UNGREEK.get(word[0], word[0])))
                        word = word[1:]
            elif ch.strip():
                self.t.append(('o', ch))

    def pk(self, v=None):
        t = self.t[self.i] if self.i < len(self.t) else (None, None)
        return t if v is None else t[0] == 'o' and t[1] == v

    def eat(self, v):
        if not self.pk(v):
            raise Unreadable(f'A closing “{v}” is missing.' if v in ')|]' else f'Expected “{v}”.')
        self.i += 1

    def whole(self):
        if not self.t:
            raise Unreadable('Type an answer first.')
        e = self.sum()
        if self.i < len(self.t):
            c = self.pk()[1]
            raise Unreadable('There is a closing bracket without an opening one.' if c in ')]' else f'I can’t read this from “{c}” onwards.')
        return e

    def sum(self):
        neg = False
        while self.pk('-') or self.pk('+'):
            neg ^= self.pk()[1] == '-'
            self.i += 1
        a = self.prod()
        if neg:
            a = Node(-a.v, '-' + a.at(2), 1)
        while self.pk('+') or self.pk('-'):
            op = self.pk()[1]
            self.i += 1
            neg = op == '-'
            while self.pk('-') or self.pk('+'):
                neg ^= self.pk()[1] == '-'
                self.i += 1
            b = self.prod()
            a = Node(a.v - b.v if neg else a.v + b.v, a.t + ('-' if neg else '+') + b.at(2), 1)
        return a

    def starts(self):
        k, v = self.pk()
        return k in ('n', 'v', 'f') or (k == 'o' and (v in '([' or (v == '|' and not self.bars)))

    def prod(self):
        a = self.power()
        while True:
            if self.pk('*') or self.pk('/'):
                op = self.pk()[1]
                self.i += 1
                sg = self.pk('-')
                if sg:
                    self.i += 1
                b = self.power()
                if sg:
                    b = Node(-b.v, '-' + b.t, 1)
                if op == '*':
                    a = Node(a.v * b.v, a.at(2) + r'\times ' + b.at(2), 2)
                else:
                    if b.v == 0:
                        raise Unreadable('This divides by zero.')
                    a = Node(a.v / b.v, rf'\frac{{{a.in_}}}{{{b.in_}}}', 2)
            elif self.starts():
                num = self.pk()[0] == 'n'
                b = self.power()
                a = Node(a.v * b.v, a.at(2) + (r'\times ' if num else ' ') + b.at(2), 2)
            else:
                return a

    def power(self):
        a = self.atom()
        while self.pk('!'):
            self.i += 1
            if a.v.is_Integer and not 0 <= a.v <= 300:
                raise Unreadable('This factorial is too large.')
            a = Node(sp.factorial(a.v), a.at(4) + '!', 4)
        if self.pk('^'):
            self.i += 1
            b = self.exponent()
            a = Node(raised(a.v, b.v), a.at(4) + '^{' + b.in_ + '}', 3)
        return a

    def exponent(self):
        neg = False
        while self.pk('-') or self.pk('+'):
            neg ^= self.pk()[1] == '-'
            self.i += 1
        b = self.chain() if self.wide else self.power()
        return Node(-b.v, '-' + b.at(2), 1) if neg else b

    def chain(self, slash=False):
        a = self.power()
        while True:
            if slash and self.pk('/'):
                self.i += 1
                b = self.power()
                a = Node(a.v / b.v, rf'\frac{{{a.in_}}}{{{b.in_}}}', 2)
            elif self.starts() and not (self.pk()[0] == 'f' and self.pk()[1] != 'sqrt'):
                num = self.pk()[0] == 'n'
                b = self.power()
                a = Node(a.v * b.v, a.at(2) + (r'\times ' if num else ' ') + b.at(2), 2)
            else:
                return a

    def bracket(self, a, b):
        self.eat(a)
        keep, self.bars = self.bars, 0
        e = self.sum()
        self.eat(b)
        self.bars = keep
        return e

    def atom(self):
        k, v = self.pk()
        if k is None:
            raise Unreadable('This answer looks unfinished.')
        if k == 'n':
            self.i += 1
            return Node(sp.Rational(v) if '.' in v and v.strip('.') else sp.Integer(v), v, 4)
        if k == 'v':
            self.i += 1
            if v == 'pi':
                return Node(sp.pi, r'\pi', 4)
            if v == 'e':
                return Node(sp.E, r'\mathrm{e}', 4)
            if v == 'i':
                return Node(sp.I, r'\mathrm{i}', 4)
            return Node(sp.Symbol(v), '\\' + v if v in GREEK else v, 4)
        if k == 'f':
            self.i += 1
            return self.func(v)
        if v in '([':
            e = self.bracket(v, ')' if v == '(' else ']')
            return Node(e.v, rf'\left({e.in_}\right)', 4, e.in_)
        if v == '|':
            self.i += 1
            keep, self.bars = self.bars, 1
            e = self.sum()
            self.eat('|')
            self.bars = keep
            return Node(sp.Abs(e.v), rf'\left|{e.in_}\right|', 4)
        raise Unreadable(f'I can’t read “{v}” here.')

    def func(self, f):
        base = pw = None
        if f == 'log':
            if self.pk('_'):
                self.i += 1
                base = self.bracket('(', ')') if self.pk('(') else self.atom()
            elif self.pk()[0] == 'n' and self.i + 1 < len(self.t) and self.t[self.i + 1] == ('o', '('):
                base = self.atom()
        if self.pk('^') and f not in ('sqrt', 'cbrt', 'abs', 'exp'):
            self.i += 1
            neg = self.pk('-')
            if neg:
                self.i += 1
            pw = self.bracket('(', ')') if self.pk('(') else self.atom()
            if neg:
                pw = Node(-pw.v, '-' + pw.t, 1)
        if self.pk('('):
            x = self.bracket('(', ')')
            arg = rf'\left({x.in_}\right)'
        else:
            x = self.atom() if f in ('sqrt', 'cbrt') else self.chain(self.wide)
            arg = ' ' + x.at(2)
        if pw is not None and pw.v == -1 and f in INVERSE:
            f, pw = INVERSE[f], None
        if f == 'sqrt':
            return Node(sp.sqrt(x.v), rf'\sqrt{{{x.in_}}}', 4)
        if f == 'cbrt':
            return Node(sp.cbrt(x.v), rf'\sqrt[3]{{{x.in_}}}', 4)
        if f == 'abs':
            return Node(sp.Abs(x.v), rf'\left|{x.in_}\right|', 4)
        if f == 'exp':
            return Node(raised(sp.E, x.v), rf'\mathrm{{e}}^{{{x.in_}}}', 3)
        if f in ('ln', 'log') and x.v == 0:
            raise Unreadable('The logarithm of 0 is not defined.')
        if f == 'log':
            b = base.v if base else sp.Integer(10)
            if b in (0, 1):
                raise Unreadable('This logarithm has an impossible base.')
            v, name = sp.log(x.v) / sp.log(b), r'\log' + (f'_{{{base.in_}}}' if base else '')
        else:
            v, name = FN[f](x.v), FNTEX[f]
        if v.has(sp.zoo, sp.nan, sp.oo):
            raise Unreadable('This value is not defined.')
        if pw is not None:
            return Node(v ** pw.v, f'{name}^{{{pw.in_}}}{arg}', 3)
        return Node(v, name + arg, 3)


def raised(a, b):
    if a.is_number and b.is_number:
        x, y = abs(sp.N(a, 8)), abs(sp.N(b, 8))
        if y > 400 or (x > 1 and y * sp.N(sp.log(x), 8) > 700) or (x != 0 and x < 1 and y * -sp.N(sp.log(x), 8) > 700):
            raise Unreadable('This power is too large.')
        if a == 0 and not b.is_positive:
            raise Unreadable('This value is not defined.')
    return a ** b


UNIT = re.compile(r'(?<=[\d.)])\s*(?:cm|mm|km|m|kg|g|grams?|metres?|meters?|litres?|months?|years?|minutes?|seconds?|s|°|deg(?:rees)?|rad(?:ians)?)(?:\s*(?:\^?\(?-?\d\)?|/\s*s\^?\(?2?\)?|s\s*\^?\(?-?\d?\)?))*\s*$', re.I)


def expr(s, wide=False):
    return Typed(s, wide).whole()


def split(s, seps=',;'):
    out, d, cur = [], 0, ''
    for ch in s:
        d += (ch in '([') - (ch in ')]')
        if ch in seps and d <= 0:
            out.append(cur)
            cur = ''
        else:
            cur += ch
    return [x for x in (y.strip() for y in out + [cur]) if x]


def rhs(s):
    return s.split('=')[-1] if '=' in s and '<' not in s and '>' not in s else s


def number(s, wide=False):
    s = rhs(s).strip().rstrip('%').strip()
    if re.fullmatch(r'[-+]?\d+,\d+', s):
        s = s.replace(',', '.')
    if len(split(s)) > 1:
        raise Unreadable('Type one value here.')
    try:
        n = expr(s, wide)
    except Unreadable:
        n = None
    if n is None or n.v.free_symbols:
        t = UNIT.sub('', s).strip()
        if t and t != s:
            s, n = t, expr(t, wide)
        elif n is None:
            n = expr(s, wide)
    if n.v.free_symbols:
        raise Unreadable('This needs a number, but “' + ', '.join(sorted(map(str, n.v.free_symbols))) + '” is a letter.')
    return n, s


def numbers(s, wide=False):
    s = re.sub(r'(?<![a-z])(?:or|and)(?![a-z])', ',', s, flags=re.I)
    s = s.strip()
    if s[:1] in '([' and s[-1:] in ')]' and len(split(s)) == 1 and len(split(s[1:-1])) > 1:
        s = s[1:-1]
    items = split(s)
    if len(items) == 2 and all(re.fullmatch(r'[-+]?\d+', x) for x in items) and ' ' not in s and ';' not in s:
        pass
    out = []
    for it in items:
        if '±' in it:
            out += [number(it.replace('±', '+'), wide), number(it.replace('±', '-'), wide)]
        else:
            out.append(number(it, wide))
    if not out:
        raise Unreadable('Type an answer first.')
    return out


def coords(s, n, wide=False):
    s = s.strip()
    s = re.sub(r"^[A-Za-z]'?\s*(?==|\()", '', s).lstrip('= ')
    if s[:1] in '([<' and s[-1:] in ')]>':
        s = s[1:-1]
    v = split(s)
    if len(v) != n:
        raise Unreadable(f'Type {n} numbers separated by commas, like ({", ".join("1 -2 3".split()[:n])}).')
    return [number(x, wide) for x in v]


def equation(s, wide=False):
    p = s.split('=')
    if len(p) != 2 or not all(x.strip() for x in p):
        raise Unreadable('Type an equation with one equals sign.')
    a, b = expr(p[0], wide), expr(p[1], wide)
    return Node(a.v - b.v, a.t + '=' + b.t, 1)


def region(s, wide=False):
    s = re.sub(r'(?<![a-z])or(?![a-z])|∪|(?<=[\])\s])U(?=[\[(\s])', ';', s, flags=re.I)
    items = split(s, ';')
    if len(items) == 1 and re.search('[<>]', s):
        items = split(s, ';,')
    out, tex = [], []
    for it in items:
        if len(re.findall('<=?|>=?', it)) != 1 or '&' in it or re.search(r'\band\b', it):
            a, b, ia, ib, t, ty = interval(re.sub(r'(?:oo|∞|infinity|inf)', '10^99', it), wide)
            t = t.replace(r'10^{99}', r'\infty')
            a, b = -sp.oo if a <= -10**90 else a, sp.oo if b >= 10**90 else b
            out.append((a, b, ia, ib, ty))
        else:
            m = re.fullmatch(r'(.*?)(<=|>=|<|>)(.*)', it)
            l, r = expr(m[1], wide), expr(m[3], wide)
            up, shut = '<' in m[2], '=' in m[2]
            if not l.v.free_symbols:
                n, up, ty = l, not up, m[1].strip()
            else:
                n, ty = r, m[3].strip()
            if n.v.free_symbols or not (l.v.free_symbols or r.v.free_symbols):
                raise Unreadable('Each inequality needs a letter on one side and a number on the other.')
            out.append((-sp.oo, n.v, False, shut, ('', ty)) if up else (n.v, sp.oo, shut, False, (ty, '')))
            t = l.t + REL[m[2]] + r.t
        tex.append(t)
    if not out:
        raise Unreadable('Type an answer first.')
    return out, r'\text{ or }'.join(tex)


REL = {'<': '<', '<=': r'\leq ', '>': '>', '>=': r'\geq '}


def interval(s, wide=False):
    s = re.sub(r'\s(?:and|∩)\s', ' & ', s)
    m = re.fullmatch(r'\s*(?:[a-z](?:\([a-z]\))?\s*(?:∈|=|in)\s*)?([\[\]\(])(.*)([\[\]\)])\s*', s, re.S)
    if m and not re.search('[<>]', s):
        v = split(m[2])
        if len(v) != 2:
            raise Unreadable('Type two end points, or an inequality like 1 < x < 5.')
        (a, ta), (b, tb) = number(v[0], wide), number(v[1], wide)
        ia, ib = m[1] == '[', m[3] == ']'
        return a.v, b.v, ia, ib, ('[' if ia else ']') + f'{a.t},\\,{b.t}' + (']' if ib else '['), (ta, tb)
    if '&' in s or len(split(s)) == 2:
        two = [x for x in (s.split('&') if '&' in s else split(s)) if x.strip()]
        if len(two) != 2:
            raise Unreadable('Type one inequality, like 1 < x < 5.')
        lo = hi = None
        for h in two:
            m = re.fullmatch(r'(.*?)(<=|>=|<|>)(.*)', h)
            if not m:
                raise Unreadable('Type an inequality, like 1 < x < 5.')
            l, r = expr(m[1], wide), expr(m[3], wide)
            up = '<' in m[2]
            if l.v.free_symbols:
                n, up, ty = r, not up, m[3].strip()
            else:
                n, ty = l, m[1].strip()
            if n.v.free_symbols:
                raise Unreadable('Each inequality needs a number on one side.')
            if up:
                lo = (n, '=' in m[2], ty)
            else:
                hi = (n, '=' in m[2], ty)
        if not lo or not hi:
            raise Unreadable('Give both a lower and an upper limit.')
        return lo[0].v, hi[0].v, lo[1], hi[1], f'{lo[0].t}{REL["<=" if lo[1] else "<"]}x{REL["<=" if hi[1] else "<"]}{hi[0].t}', (lo[2], hi[2])
    m = re.fullmatch(r'([^<>]*)(<=|>=|<|>)([^<>]*)(<=|>=|<|>)([^<>]*)', s.replace('=<', '<=').replace('=>', '>='))
    if not m:
        raise Unreadable('Type an inequality with both limits, like 1 < x < 5.')
    (a, ta), mid, (b, tb) = number(m[1], wide), expr(m[3], wide) if '(' not in m[3] else None, number(m[5], wide)
    if ('<' in m[2]) != ('<' in m[4]):
        raise Unreadable('The two inequality signs should point the same way.')
    t = f'{a.t}{REL[m[2]]}{mid.t if mid else m[3].strip()}{REL[m[4]]}{b.t}'
    if '<' in m[2]:
        return a.v, b.v, '=' in m[2], '=' in m[4], t, (ta, tb)
    return b.v, a.v, '=' in m[4], '=' in m[2], t, (tb, ta)
