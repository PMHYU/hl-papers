import re
import sympy as sp
from sympy.printing.latex import LatexPrinter

FN = {'sin': sp.sin, 'cos': sp.cos, 'tan': sp.tan, 'sec': sp.sec, 'csc': sp.csc, 'cosec': sp.csc, 'cot': sp.cot,
      'ln': sp.log, 'arcsin': sp.asin, 'arccos': sp.acos, 'arctan': sp.atan, 'exp': sp.exp, 'log': None}
_OUT = {'sin': r'\sin', 'cos': r'\cos', 'tan': r'\tan', 'sec': r'\sec', 'csc': r'\operatorname{cosec}', 'cot': r'\cot',
        'log': r'\ln', 'asin': r'\arcsin', 'acos': r'\arccos', 'atan': r'\arctan'}


class P(LatexPrinter):
    def _arg(self, a):
        s = self._print(a)
        simple = a.is_Symbol or (a.is_number and a.is_nonnegative and not a.is_Add) or \
            (a.is_Mul and not a.could_extract_minus_sign() and all(f.is_Symbol or f.is_number or
             (f.is_Pow and f.exp == -1 and f.base.is_number) for f in a.args) and not any(f.is_Add for f in a.args))
        return ' ' + s if simple else r'\left(' + s + r'\right)'

    def _print_Function(self, e, exp=None):
        n = e.func.__name__
        if n in _OUT:
            return _OUT[n] + (f'^{{{exp}}}' if exp is not None else '') + self._arg(e.args[0])
        return super()._print_Function(e, exp)
    _print_log = lambda self, e, exp=None: P._print_Function(self, e, exp)

    def _print_ExpBase(self, e, exp=None):
        s = rf'\mathrm{{e}}^{{{self._print(e.args[0])}}}'
        return rf'\left({s}\right)^{{{exp}}}' if exp is not None else s
    _print_exp = _print_ExpBase

    def _print(self, e, **kw):
        if e is sp.E:
            return r'\mathrm{e}' + (f"^{{{kw['exp']}}}" if kw.get('exp') is not None else '')
        return super()._print(e, **kw)


_p = P({'fold_short_frac': False, 'mul_symbol': None, 'root_notation': True, 'imaginary_unit': 'ri'})


def tx(e, order=None):
    if isinstance(e, str):
        return e
    if isinstance(e, (tuple, list)):
        return r'\begin{pmatrix}' + r'\\'.join(tx(x) for x in e) + r'\end{pmatrix}'
    e = sp.sympify(e)
    if order:
        return P({'order': order, 'root_notation': True, 'imaginary_unit': 'ri'}).doprint(e)
    return _p.doprint(e)


def signed(e):
    s = tx(e)
    return s if s.startswith('-') else '+' + s


def lin(terms):
    out = ''
    for c, v in terms:
        c = sp.sympify(c)
        if c == 0:
            continue
        neg = c.could_extract_minus_sign()
        a = -c if neg else c
        s = v if (a == 1 and v) else tx(a) + v
        out += ('-' if neg else ('+' if out else '')) + s
    return out or '0'


TOK = re.compile(r'''\s*(?:
 (?P<num>\d+(?:\.\d+)?|\.\d+)|(?P<cmd>\\[a-zA-Z]+|\\[,;:!\\{}|])|(?P<name>[a-zA-Zπθαβλμσ])|(?P<op>\*\*|[-+*/^_(){}\[\]|=<>&!])|(?P<bad>.))''', re.X)
CONST = {'pi': sp.pi, 'π': sp.pi}
GREEK = {'alpha', 'beta', 'gamma', 'theta', 'lambda', 'mu', 'sigma', 'phi', 'omega', 'Pi'}


class ParseError(ValueError):
    pass


def _clean(s):
    s = re.sub(r'\\(left|right|displaystyle|quad|qquad)(?![a-zA-Z])|\\[,;:!]', ' ', s)
    s = s.replace(r'\mathrm{e}', r'\E ').replace(r'\mathrm{i}', r'\I ').replace(r'\operatorname{cosec}', r'\cosec ')
    s = s.replace(r'\dfrac', r'\frac').replace(r'\tfrac', r'\frac').replace(r'\cdot', '*').replace(r'\times', '*')
    s = s.replace('−', '-').replace('×', '*').replace('·', '*').replace('²', '^2').replace('³', '^3')
    return re.sub(r'(?<=\d)\\?[ \u00a0\u202f~](?=\d{3}(?!\d))', '', s)


class Parser:
    def __init__(self, s, user=False):
        self.user = user
        s = _clean(s)
        if user:
            s = re.sub(r'√\s*(\d+|[a-z])', r'sqrt(\1)', s).replace('√', 'sqrt')
            s = re.sub(r'(arcsin|arccos|arctan|cosec|sqrt|sin|cos|tan|sec|csc|cot|ln|log|exp|pi)', r' \\\1 ', s)
            s = re.sub(r'\\(arc) *\\', r'\\\1', s)
        self.t = []
        for m in TOK.finditer(s):
            k = m.lastgroup
            if k == 'bad':
                if m.group(k).strip():
                    raise ParseError(f'unexpected {m.group(k)!r}')
                continue
            if k:
                self.t.append((k, m.group(k)))
        self.i = 0

    def peek(self, n=0):
        return self.t[self.i + n] if self.i + n < len(self.t) else (None, None)

    def take(self, v=None):
        k = self.peek()
        if v is not None and k[1] != v:
            raise ParseError(f'expected {v}, got {k[1]}')
        self.i += 1
        return k

    def whole(self):
        e = self.sum()
        if self.i != len(self.t):
            raise ParseError(f'unexpected {self.peek()[1]!r}')
        return e

    def sum(self):
        neg = False
        while self.peek()[1] in ('-', '+'):
            neg ^= self.take()[1] == '-'
        e = self.prod()
        e = -e if neg else e
        while self.peek()[1] in ('+', '-'):
            op = self.take()[1]
            sgn = 1
            while self.peek()[1] in ('-', '+'):
                sgn *= -1 if self.take()[1] == '-' else 1
            r = self.prod() * sgn
            e = e + r if op == '+' else e - r
        return e

    def starts(self):
        k, v = self.peek()
        return k in ('num', 'name') or (k == 'cmd' and v not in (r'\\', r'\}', r'\end', r'\right', r'\leq', r'\geq')) \
            or v in ('(', '{', '[') or (v == '|' and not self.bars)

    bars = 0

    def prod(self):
        e = self.power()
        while True:
            if self.peek()[1] in ('*', '/'):
                op = self.take()[1]
                s = -1 if self.peek()[1] == '-' and self.take() else 1
                r = self.power()
                e = e * r * s if op == '*' else e / r * s
            elif self.starts():
                e = e * self.power()
            else:
                return e

    def power(self):
        b = self.atom()
        while self.peek()[1] == '!':
            self.take()
            b = sp.factorial(b)
        if self.peek()[1] in ('^', '**'):
            self.take()
            s = -1 if self.peek()[1] == '-' and self.take() else 1
            return b ** (s * self.expo())
        return b

    def expo(self):
        if self.peek()[1] == '{':
            return self.group('{', '}')
        k, v = self.peek()
        if not self.user and k == 'num' and len(v) > 1:
            self.t[self.i] = ('num', v[1:])
            return sp.Integer(v[0])
        return self.power() if self.user else self.atom()

    def group(self, a, b):
        self.take(a)
        save, self.bars = self.bars, 0
        e = self.sum()
        self.bars = save
        self.take(b)
        return e

    def arg(self):
        if self.peek()[1] in ('(', '{'):
            return self.group(self.peek()[1], {'(': ')', '{': '}'}[self.peek()[1]])
        e = None
        while True:
            k, v = self.peek()
            if k in ('num', 'name') or v in (r'\pi', r'\theta', r'\frac', r'\E', r'\sqrt', r'\alpha', r'\beta', r'\lambda'):
                f = self.power()
                e = f if e is None else e * f
                if self.user and self.peek()[1] == '/' and self.peek(1)[0] == 'num':
                    self.take()
                    e = e / self.power()
            else:
                break
        if e is None:
            raise ParseError('function without argument')
        return e

    def atom(self):
        k, v = self.take()
        if k == 'num':
            return sp.Rational(v) if '.' in v else sp.Integer(v)
        if k == 'name':
            if self.user and v in 'ei' or v == 'π':
                return {'e': sp.E, 'i': sp.I, 'π': sp.pi}[v]
            n = v
            if self.peek()[1] == '_':
                self.take()
                if self.peek()[1] == '{':
                    self.take()
                    sub = ''
                    while self.peek()[1] != '}':
                        sub += self.take()[1]
                    self.take()
                else:
                    sub = self.take()[1]
                n += '_' + sub
            return sp.Symbol(n)
        if v == '(':
            self.i -= 1
            return self.group('(', ')')
        if v == '{':
            self.i -= 1
            return self.group('{', '}')
        if v == '[':
            self.i -= 1
            return self.group('[', ']')
        if v == '|':
            self.bars += 1
            e = self.sum()
            self.take('|')
            self.bars -= 1
            return sp.Abs(e)
        if k == 'cmd':
            c = v[1:]
            if c in CONST:
                return CONST[c]
            if c == 'E':
                return sp.E
            if c == 'I':
                return sp.I
            if c in GREEK:
                return sp.Symbol(c)
            if c == 'frac':
                a = self.group('{', '}')
                return a / self.group('{', '}')
            if c == 'sqrt':
                n = 2
                if self.peek()[1] == '[':
                    n = self.group('[', ']')
                e = self.group(self.peek()[1], {'(': ')', '{': '}'}.get(self.peek()[1], '}'))
                return sp.root(e, n) if n != 2 else sp.sqrt(e)
            if c in FN:
                base = None
                if c == 'log':
                    base = sp.Integer(10)
                    if self.peek()[1] == '_':
                        self.take()
                        base = self.group('{', '}') if self.peek()[1] == '{' else self.atom()
                p = None
                if self.peek()[1] == '^':
                    self.take()
                    p = self.expo()
                a = self.arg()
                e = sp.log(a) / sp.log(base) if c == 'log' else FN[c](a)
                return e if p is None else e ** p
        raise ParseError(f'unexpected {v!r}')


def split_top(s):
    s = re.sub(r'\\(left|right)(?![a-zA-Z])|\\,', ' ', s).strip()
    if s[:1] in ('(', '[') and s[-1:] in (')', ']') and ',' in s:
        d = 0
        for i, c in enumerate(s):
            d += (c in '([{') - (c in ')]}')
            if d == 0:
                break
        if i == len(s) - 1:
            s = s[1:-1]
    out, d, cur = [], 0, ''
    for c in s:
        d += (c in '([{') - (c in ')]}')
        if c == ',' and d == 0:
            out.append(cur)
            cur = ''
        else:
            cur += c
    return out + [cur]


def parse(s, user=False):
    m = re.fullmatch(r'\s*(?:\\left)?\(?\\begin\{pmatrix\}(.*)\\end\{pmatrix\}\)?\s*', s, re.S)
    parts = m.group(1).split(r'\\') if m else split_top(s)
    if len(parts) > 1:
        return tuple(Parser(x, user).whole() for x in parts)
    return Parser(s, user).whole()
