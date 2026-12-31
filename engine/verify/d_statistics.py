import itertools, re
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import binom_table

x, k = sp.symbols('x k')
N = lambda v: mp.mpmathify(sp.N(v, 30))
Q = lambda v: Fr(int(sp.Rational(v).p), int(sp.Rational(v).q))
back = lambda f: sp.Rational(f.numerator, f.denominator)


def spread(v):
    m = sum(v)/len(v)
    return m, mp.sqrt(sum((a-m)**2 for a in v)/len(v))


@verifier('stat.data')
def data(g, route):
    if route == 'grouped':
        full = [(N(g[f'l{j}'])+N(g[f'l{j+1}']))/2 for j in range(5) for _ in range(int(g[f'f{j}']))]
        top = max(range(5), key=lambda j: g[f'f{j}'])
        t = g._words['c']
        s = 1 + N(g.pc)/100*(-1 if 'decreased' in t else 1)
        b = N(g.get('b', 0))
        return {'a': (g[f'l{top}'], g[f'l{top+1}']), 'b': spread(full), 'c': spread([s*v + b for v in full])}
    if route == 'outliers':
        v = sorted(int(g[f'v{j}']) for j in range(sum(re.fullmatch(r'v\d+', w) is not None for w in g)))
        m = len(v)
        med = lambda L: (sp.Integer(L[(len(L)-1)//2]) + L[len(L)//2])/2
        q1, q3 = med(v[:m//2]), med(v[(m+1)//2:])
        assert m % 4 == 3 and int(g.big) in v
        return {'a': med(v), 'b': q3-q1, 'c': True}
    a, b, c = sp.symbols('a b c')
    return {'a': sp.solve((g.n1+g.n2)*a - g.n1*g.m1 - g.n2*g.m2, a)[0], 'b': sp.solve(g.n1*(b - g.m1) - (g.new - g.old), b)[0], 'c': sp.solve((g.n2*g.m2 + c)/(g.n2+1) - g['T'], c)[0]}


def least_squares(X, Y):
    A = mp.matrix([[sum(u*u for u in X), sum(X)], [sum(X), len(X)]])
    s = mp.lu_solve(A, mp.matrix([sum(u*v for u, v in zip(X, Y)), sum(Y)]))
    return s[0], s[1]


@verifier('stat.regression')
def regression(g, route):
    idx = sorted(int(w[1:]) for w in g if re.fullmatch(r'x\d', w))
    assert len(idx) == int(g.N)
    X = [N(g[f'x{i}']) for i in idx]
    if route == 'missing_value':
        gap = [i for i in idx if f'y{i}' not in g]
        assert len(gap) == 1
        sign = -1 if re.search(r'x\s*-\s*\$|x-', g._text.split('has equation')[1][:12]) else 1
        ok = []
        for t in range(1, 1200):
            Y = [N(g[f'y{i}']) if i != gap[0] else mp.mpf(t) for i in idx]
            a, b = least_squares(X, Y)
            if abs(a - N(g.a)) <= mp.mpf('.005001') and abs(b*sign - N(g.b)) <= mp.mpf('.05001'):
                ok.append(t)
        assert len(ok) == 1, ok
        return {'a': sum(X)/len(X), 'b': ok[0], 'c': True}
    Y = [N(g[f'y{i}']) for i in idx]
    if route == 'predict':
        a, b = least_squares(X, Y)
        z = lambda V: [(v - spread(V)[0])/spread(V)[1] for v in V]
        r = sum(u*v for u, v in zip(z(X), z(Y)))/len(X)
        return {'a': r, 'b': (a, b), 'c': a*N(g.v) + b, 'd': N(g.far) > max(X)}
    c, d = least_squares(Y, X)
    return {'a': (c, d), 'b': c*N(g.v) + d, 'c': True}


@verifier('stat.events')
def events(g, route):
    if route == 'venn':
        both, a, b, none = sp.symbols('both a b none')
        s = sp.solve([both+a-g.A, both+b-g.B, a+b+both-g.U, a+b+both+none-1], [both, a, b, none])
        assert all(v >= 0 for v in s.values())
        return {'a': s[both], 'b': s[a]/(s[a]+s[none]), 'c': True}
    if route == 'independent':
        if 'a' in g:
            f = lambda b: 1 - (1-N(g.a))*(1-b) - N(g.U)
            b = bracket(f, mp.mpf(0), mp.mpf(1))
            return {'a': b, 'b': (1-N(g.a))*b}
        B = (lambda p: p*N(g.h)) if 'p$ and' in g._text and re.search(r'=\s*[\d ]+p\$', g._text) or g.h > 1 else (lambda p: p + N(g.h))
        s = [p for p in scan(lambda p: (1-p)*(1-B(p)) - (1-N(g.U)), 0, 1, 401) if B(p) <= 1]
        assert len(s) == 1
        return {'a': s[0], 'b': (1-s[0])*B(s[0])}
    if route == 'without_replacement':
        c1 = re.search(r'\$ (\w+) \w+ and', g._text)[1]
        items = ['w']*int(g.w) + ['b']*int(g.b)
        pairs = list(itertools.permutations(items, 2))
        same = [p for p in pairs if p[0] == p[1]]
        if 'same colour' in g._words['b'].split('find')[0]:
            assert re.search(f'both {c1}', g._words['b'])
            b = Fr(sum(p[0] == 'w' for p in same), len(same))
        else:
            sec = [p for p in pairs if p[1] == 'w']
            b = Fr(sum(p[0] == 'w' for p in sec), len(sec))
        m = [i for i in range(0, 60) if sp.Rational(int(g.w)+i, len(items)+i) == g.pr]
        assert len(m) == 1
        return {'a': back(Fr(len(same), len(pairs))), 'b': back(b), 'c': m[0]}
    a, b = N(g.a), N(g.b)
    alive, win, turns = mp.mpf(1), [mp.mpf(0)]*2, []
    for i in range(4000):
        p = b if i % 2 else a
        turns.append(alive*p)
        win[i % 2] += alive*p
        alive *= 1-p
        if alive < 1e-30:
            break
    return {'a': turns[2], 'b': win[0], 'c': win[1]}


@verifier('stat.discrete')
def discrete(g, route):
    if route == 'two_unknowns':
        a, b = sp.symbols('a b')
        gap = [i for i in range(4) if f'p{i}' not in g]
        p = [g.get(f'p{i}', a if i == gap[0] else b) for i in range(4)]
        xs = [g[f'x{i}'] for i in range(4)]
        s = sp.solve([sum(p)-1, sum(u*v for u, v in zip(xs, p)) - g.E], [a, b])
        p = [sp.sympify(v).subs(s) for v in p]
        assert all(0 <= v <= 1 for v in p)
        return {'a': (s[a], s[b]), 'b': sum(p[i]*p[j]*(xs[i]-xs[j])**2 for i in range(4) for j in range(4))/2}
    if route == 'fair_game':
        def total(lose):
            return sum([g.z1]*int(g.w1) + [g.z2]*int(g.w2) + [-lose]*int(g.N - g.w1 - g.w2))
        k = sp.Symbol('k')
        return {'a': sp.solve(sum([g.z1]*int(g.w1) + [g.z2]*int(g.w2)) - k*int(g.N-g.w1-g.w2), k)[0], 'b': total(g.K)*g.m/g.N}
    s = sp.sqrt(g.v)
    X = [(g.mu - s, sp.Rational(1, 2)), (g.mu + s, sp.Rational(1, 2))]
    E = lambda f: sp.simplify(sum(p*f(v) for v, p in X))
    if 'Y' in g:
        y = lambda v: g.Y.subs(sp.Symbol('X'), v)
        m = E(y)
        b = (m, E(lambda v: (y(v)-m)**2))
    else:
        a, c = sp.symbols('a c')
        w = [t for t in sp.solve([E(lambda v: a*v+c) - g.m2, sp.expand(E(lambda v: (a*v+c)**2) - g.m2**2) - g.v2], [a, c]) if t[0] > 0]
        assert len(w) == 1
        b = w[0]
    W = [(0, 1-g.pr), (g.m, g.pr)]
    return {'a': E(lambda v: v*v), 'b': b, 'c': sum(p*q*(u-v)**2 for u, p in W for v, q in W)/2}


@verifier('stat.bayes')
def bayes(g, route):
    M = 10**6
    if route == 'screening':
        ill = M*g.D/100
        tp, fp = ill*g.s, (M-ill)*g.f
        P = (tp+fp)/M
        return {'a': P, 'b': tp/(tp+fp), 'c': sum(binom_table(int(g.m), N(P))[1:])}
    if route == 'three_sources':
        w = [g.w0, g.w1, 100-g.w0-g.w1]
        bad = [M*u/100*v/100 for u, v in zip(w, (g.d0, g.d1, g.d2))]
        good = [M*u/100 - v for u, v in zip(w, bad)]
        i, j = [('$A$', '$B$', '$C$').index(re.search(r'\$[ABC]\$', g._words[c])[0]) for c in 'bc']
        return {'a': sum(bad)/M, 'b': bad[i]/sum(bad), 'c': good[j]/sum(good)}
    s, f = N(g.s), N(g.f)
    class Yes:
        def agrees_with(self, e):
            p = sp.Symbol('p')
            return all(abs(N(e.subs(p, sp.Rational(i, 7))) - (mp.mpf(i)/7*s + (1-mp.mpf(i)/7)*f)) < 1e-20 for i in range(8))
    yes = lambda p: p*s + (1-p)*f
    if 'P' in g:
        p = bracket(lambda p: yes(p) - N(g.P), mp.mpf(0), mp.mpf(1))
        return {'a': Yes(), 'b': p, 'c': p*s/yes(p)}
    p = bracket(lambda p: p*s - N(g.V)*yes(p), mp.mpf(0), mp.mpf(1))
    return {'a': Yes(), 'b': p, 'c': (1-p)*(1-f)/(1-yes(p))}


@verifier('stat.density')
def density(g, route):
    q = lambda f, a, b: mp.quad(f, mp.linspace(a, b, 5))
    if route == 'polynomial':
        f, a = sp.lambdify(x, g.g, 'mpmath'), N(g.a)
        K = 1/q(f, 0, a)
        E = K*q(lambda t: t*f(t), 0, a)
        if 'Write down' in g._words['b']:
            return {'a': K, 'b': E, 'c': K*q(f, 0, N(g.h))}
        m = [t for t in scan(lambda t: mp.diff(f, t), a/50, a*mp.mpf('.98'), 401)]
        assert len(m) == 1
        return {'a': K, 'b': m[0], 'c': E}
    if route == 'piecewise':
        a, c = N(g.a), N(g.c)
        f2 = sp.lambdify(x, g.f2.subs(k, 1), 'mpmath')
        f = lambda t: t if t <= a else f2(t)
        assert abs(f2(a) - a) < 1e-20 and abs(f2(c)) < 1e-20
        T = q(f, 0, a) + q(f, a, c)
        F = lambda m: (q(f, 0, m) if m <= a else q(f, 0, a) + q(f, a, m)) - T/2
        return {'a': True, 'b': 1/T, 'c': bracket(F, mp.mpf('.001'), c)}
    a, b = N(g.a), N(g.b)
    T = mp.quad(lambda t: 1/t, mp.linspace(a, b, 9))
    return {'a': 1/T, 'b': (b-a)/T, 'c': bracket(lambda m: mp.quad(lambda t: 1/t, mp.linspace(a, m, 7)) - T/2, a*mp.mpf('1.0001'), b)}


@verifier('stat.binomial')
def binomial(g, route):
    if route == 'least_trials':
        p = N(g.p)
        d = binom_table(int(g.N), p)
        none, m = mp.mpf(1), 0
        while 1 - none <= N(g.t):
            none, m = none*(1-p), m+1
        return {'a': d[int(g.j)], 'b': sum(d[int(g.j):]), 'c': m}
    if route == 'find_p':
        want = N(g.v) if 'none of them' in g._text else 1 - N(g.v)
        p = bracket(lambda p: binom_table(int(g.N), p)[0] - want, mp.mpf(0), mp.mpf(1))
        d = binom_table(int(g.N2), p)
        m = sum(i*v for i, v in enumerate(d))
        return {'a': p, 'b': (m, sum((i-m)**2*v for i, v in enumerate(d))), 'c': sum(v for i, v in enumerate(d) if i > m)}
    d = binom_table(int(g.N), N(g.p))
    ok = sum(d[:int(g.c)+1])
    return {'a': ok, 'b': sum(binom_table(int(g.M), ok)[int(g.j):]), 'c': d[0]/ok}
