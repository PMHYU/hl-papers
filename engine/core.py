import hashlib, random, re
from dataclasses import dataclass, field
import mpmath as mp
mp.mp.dps = 30
import sympy as sp
from .tex import tx

FAMILIES, VERIFIERS = {}, {}
TAG = re.compile('⟦([^¦⟧]*)¦([^⟧]*)⟧')


class Reject(Exception):
    pass


class Rng(random.Random):
    def nz(self, a, b, avoid=()):
        return self.choice([i for i in range(a, b + 1) if i != 0 and i not in avoid])

    def int(self, a, b, avoid=()):
        return self.choice([i for i in range(a, b + 1) if i not in avoid])


def need(cond):
    if not cond:
        raise Reject


@dataclass
class Family:
    id: str
    title: str
    topics: dict
    paper: tuple
    section: str
    build: object
    difficulty: dict
    points: str = ''

    @property
    def routes(self):
        return list(self.topics)


def family(id, title, topics, paper, section, difficulty, points=''):
    def deco(fn):
        FAMILIES[id] = Family(id, title, topics, paper if isinstance(paper, tuple) else (paper,), section, fn, difficulty, points)
        return fn
    return deco


def verifier(id):
    def deco(fn):
        VERIFIERS[id] = fn
        return fn
    return deco


@dataclass
class Answer:
    kind: str
    value: object
    tex: str
    sf: bool = False
    names: tuple = ()
    band: object = None
    shown: bool = False


@dataclass
class Step:
    text: str
    marks: str = ''
    claims: tuple = ()


@dataclass
class Part:
    label: str
    text: str
    marks: int
    answers: list = field(default_factory=list)
    methods: list = field(default_factory=lambda: [('', [])])
    slips: list = field(default_factory=list)
    tip: str = ''
    gdc: str = ''
    figure: str = ''
    space: int = 0

    def ans(self, kind, value, tex=None, **kw):
        if tex is None:
            tex = sf3(value) if kw.get('sf') and kind == 'value' else tx(value)
        self.answers.append(Answer(kind, value, tex, **kw))
        return self

    def proof(self):
        self.answers.append(Answer('proof', None, ''))
        return self

    def step(self, text, marks='', *claims):
        self.methods[-1][1].append(Step(text, marks, claims))
        return self

    def alt(self, name):
        self.methods.append((name, []))
        return self

    def slip(self, value, why):
        self.slips.append((value, why))
        return self

    def note(self, tip='', gdc=''):
        self.tip, self.gdc = tip or self.tip, gdc or self.gdc
        return self


class Question:
    def __init__(self, fam, route, paper):
        self.family, self.route, self.paper = fam.id, route, paper
        self.section, self.topics, self.difficulty = fam.section, fam.topics[route], fam.difficulty[route]
        self.stem, self.figure, self.parts, self.given = '', '', [], {}
        self._n, self.points = 0, fam.points

    def g(self, name, value, tex=None):
        if isinstance(value, str):
            tex, value = value, sp.Rational(value)
        if name in self.given and str(self.given[name]) != str(value):
            raise ValueError(f'{name} given twice with different values')
        self.given[name] = value
        return f'⟦{name}¦{tex or tx(value)}⟧'

    def part(self, text, marks, sub=None):
        if sub in (None, 'i'):
            self._n += 1
        letter = 'abcdefghijk'[self._n - 1]
        p = Part(letter + (f'({sub})' if sub else ''), text, marks)
        p.gdc_paper = self.paper != 1
        self.parts.append(p)
        return p

    def stop_before(self, label):
        k = [p.label for p in self.parts].index(label)
        self.parts = self.parts[:k]
        last = self.parts[-1]
        if last.label.endswith('(i)'):
            last.label = last.label[:-3]
        return self

    @property
    def marks(self):
        return sum(p.marks for p in self.parts)

    def printed(self):
        return self.stem + ' ' + ' '.join(p.text for p in self.parts)

    @property
    def key(self):
        t = re.sub(r'\s+', ' ', TAG.sub(r'\2', self.printed()))
        return hashlib.sha1(f'{self.family}|{t}'.encode()).hexdigest()[:16]


def S(t):
    return f'⟦!¦{t}⟧'


MATH = re.compile(r'\$[^$]*\$')


def html_safe(s):
    return MATH.sub(lambda m: re.sub(r'&(?!#?\w+;)', '&amp;', m.group()).replace('<', '&lt;').replace('>', '&gt;'), s)


def root(f, a, b, steps=130):
    a, b = mp.mpf(a), mp.mpf(b)
    fa = f(a)
    if fa * f(b) > 0:
        raise Reject
    for _ in range(steps):
        m = (a + b) / 2
        fm = f(m)
        if fm == 0 or b - a < mp.mpf(10) ** -29:
            return m
        a, b, fa = (m, b, fm) if fa * fm > 0 else (a, m, fa)
        if b - a < mp.mpf(10) ** -4:
            p, q, fp, fq = a, b, f(a), f(b)
            for _ in range(12):
                if fq == fp:
                    break
                p, q, fp = q, q - fq * (q - p) / (fq - fp), fq
                fq = f(q)
                if abs(q - p) < mp.mpf(10) ** -28:
                    break
            if a <= q <= b:
                return q
    return (a + b) / 2


def num(v, n=30):
    return sp.N(v, n) if not isinstance(v, (mp.mpf, mp.mpc, float, int)) else v


def sig(v, n=3):
    v = mp.mpf(str(num(v)))
    if v == 0:
        return '0'
    e = int(mp.floor(mp.log10(abs(v))))
    w = abs(v) / mp.mpf(10) ** (e - n + 1)
    r = (1 if v > 0 else -1) * mp.floor(w + mp.mpf('0.5') + w * mp.mpf(10) ** -20) * mp.mpf(10) ** (e - n + 1)
    if mp.floor(mp.log10(abs(r))) > e:
        e += 1
    d = n - 1 - e
    s = mp.nstr(r, max(n + 3, e + 3), strip_zeros=False, min_fixed=-30, max_fixed=30)
    q = sp.Integer(int(mp.nint(r * mp.mpf(10) ** max(d, 0))))
    if d <= 0:
        s = str(int(mp.nint(r)))
        return thousands(s)
    s = str(abs(q)).zfill(d + 1)
    return ('-' if r < 0 else '') + s[:-d] + '.' + s[-d:]


def thousands(s):
    neg, s = s.startswith('-'), s.lstrip('-')
    return ('-' if neg else '') + (re.sub(r'(?<=\d)(?=(\d{3})+$)', r'\\,', s) if len(s) > 4 else s)


def sf3(v):
    return sig(v, 3)


def band_text(a):
    if a.band is None or a.kind not in ('value', 'tuple'):
        return ''
    if a.kind == 'value':
        return sf3(a.band) if sf3(a.band) != sf3(a.value) else ''
    near = lambda v: tx(v) if isinstance(v, sp.Basic) and v.is_Integer else sf3(v) if num(v) else '0'
    return '(' + ', '.join(map(near, a.band)) + ')' if any(near(x) != near(y) for x, y in zip(a.band, a.value)) else ''


def dots(v, n=6):
    v = mp.mpf(str(num(v)))
    e = int(mp.floor(mp.log10(abs(v)))) if v else 0
    d = max(n - 1 - max(e, -9), 1)
    q = int(mp.floor(abs(v) * mp.mpf(10) ** d + mp.mpf(10) ** -12))
    s = str(q).zfill(d + 1)
    s = s[:-d] + '.' + s[-d:]
    if abs(abs(v) * mp.mpf(10) ** d - q) < mp.mpf(10) ** -14:
        s = s.rstrip('0').rstrip('.')
        return ('-' if v < 0 else '') + s
    return ('-' if v < 0 else '') + s + r'\ldots'


def approx(v, unit=''):
    s = sf3(v)
    exact = abs(mp.mpf(s.replace(r'\,', '')) - mp.mpf(str(num(v)))) < mp.mpf(10) ** -12
    return s + unit if exact else f'{s}{unit}\\;\\;({dots(v)}{unit})'


def generate(fid, seed, route=None, paper=None, tries=400):
    fam = FAMILIES[fid]
    rng = Rng(f'{fid}|{seed}')
    route = route or rng.choice(fam.routes)
    for _ in range(tries):
        q = Question(fam, route, paper or fam.paper[0])
        try:
            fam.build(q, rng, route)
        except Reject:
            continue
        q.seed = seed
        return q
    raise RuntimeError(f'{fid}/{route}: no suitable values found')
