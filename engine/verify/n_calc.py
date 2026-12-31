import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import area as phi
from .i_calculator import N, fn, dot, sub, size, simpson, angle
from .j_exact import rat

x, y, z, k, t = sp.symbols('x y z k t')
F = sp.Rational
dgr = mp.degrees


def taylor(e, m):
    f = sp.lambdify(x, e, 'mpmath')
    M, rho = 64, mp.mpf('0.1')
    v = [f(rho*mp.expjpi(mp.mpf(2)*j/M)) for j in range(M)]
    out = []
    for i in range(m+1):
        c = sum(v[j]*mp.expjpi(-mp.mpf(2)*i*j/M) for j in range(M))/M/rho**i
        out.append(rat(mp.re(c), 200))
    return out


@verifier('calc.series_calc')
def series_calc(g, route):
    if route == 'integral':
        c = taylor(g.f, 8)
        want = 2 if 'two non-zero' in g._full else 3
        ser, m = 0, 0
        for i, v in enumerate(c):
            if v and m < want:
                ser += v*x**i
                m += 1
        ap = simpson(fn(ser), 0, N(g.up))
        ex = simpson(fn(g.f), 0, N(g.up))
        return {'a': ser, 'b': ap, 'c': 100*abs(ap-ex)/ex}
    if route == 'solve':
        c = taylor(g.f, 2)
        ser = sum(v*x**i for i, v in enumerate(c))
        a, = scan(lambda s: fn(ser)(s)-N(g.c), 0, 1, 300)
        b, = scan(lambda s: fn(g.f)(s)-N(g.c), 0, 1, 300)
        return {'a': ser, 'b': a, 'c': (b, abs(a-b))}
    c = taylor(g.f, 3)
    ser = sum(v*x**i for i, v in enumerate(c))
    return {'a': ser, 'b': abs(fn(ser)(N(g.up))-fn(g.f)(N(g.up))), 'c': simpson(fn(g.f), 0, N(g.up))}


@verifier('func.rational_calc')
def rational_calc(g, route):
    if route == 'medicine':
        f = fn(g.f, t)
        m = max(range(1, 400), key=lambda i: f(mp.mpf(i)/20))
        T = bracket(lambda s: mp.diff(f, s), mp.mpf(m-1)/20+mp.mpf('1e-9'), mp.mpf(m+1)/20)
        r = scan(lambda s: f(s)-N(g.c), 0, 60, 1500)
        assert len(r) == 2
        return {'a': (f(T), T), 'b': r[1]-r[0], 'c': True}
    if route == 'mixture':
        P = lambda s: 100*(N(g.V0)*N(g.p0)/100 + s*N(g.ad)/100)/(N(g.V0)+s)
        ok = all(abs(P(s)-fn(g.f)(s)) < 1e-15 for s in map(mp.mpf, (0, 2, 9)))
        return {'a': ok, 'b': bracket(lambda s: P(s)-N(g.c), mp.mpf(0), mp.mpf(1000)), 'c': True}
    a = sp.limit(g.f/x, x, sp.oo)
    b = sp.limit(g.f-a*x, x, sp.oo)
    nu, de = sp.fraction(sp.together(g.f))
    d = sp.discriminant(sp.expand(nu - y*de), x)
    r = scan(fn(d, y), -90, 90, 3000)
    assert len(r) == 2
    return {'a': y-(a*x+b), 'b': [[(-sp.oo, r[0]), (r[1], sp.oo)]]}


class Undoes:
    def __init__(self, f):
        self.f = f

    def agrees_with(self, e):
        h = fn(e)
        return all(abs(h(self.f(s))-s) < 1e-15 for s in map(mp.mpf, ('-1.3', '0.4', '2.2')))


@verifier('func.inverse_calc')
def inverse_calc(g, route):
    f = fn(g.f)
    if route == 'meets_inverse':
        r = scan(lambda s: f(s)-s, -25, 25, 1000)
        assert len(r) == 2
        S = simpson(f, r[0], r[1])
        return {'a': Undoes(f), 'b': (r[0], r[0], r[1], r[1]), 'c': r[1]**2-r[0]**2-2*S}
    if route == 'restricted':
        T = bracket(lambda s: mp.diff(f, s), mp.mpf(-30), mp.mpf(30))
        inv = lambda v: bracket(lambda s: f(s)-v, T, T+80)
        m = [s for s in scan(lambda s: f(s)-s, T, T+50, 900)]
        assert len(m) == 1 and abs(inv(m[0])-m[0]) < 1e-12
        return {'a': rat(T), 'b': inv(N(g.v)), 'c': m[0]}
    inv = lambda v: bracket(lambda s: f(s)-v, mp.mpf('0.0001'), mp.mpf(30))
    return {'a': inv(N(g.v)), 'b': mp.diff(inv, N(g.v))}


@verifier('trig.ratios_calc')
def ratios_calc(g, route):
    if route == 'angle_sum':
        a = bracket(lambda s: mp.sin(s)-N(g.s), mp.pi/2, mp.pi)
        b = bracket(lambda s: mp.cos(s)-N(g.c), mp.pi/2, mp.pi)
        return {'a': mp.cos(a), 'b': mp.sin(a+b), 'c': 1/mp.cos(a)}
    if route == 'arctan':
        th = lambda s: angle([s, N(g.e)], [s, N(g.e)+N(g.h)])
        ok = all(abs(dgr(fn(g.f)(s))-th(s)) < 1e-12 for s in map(mp.mpf, (1, 3, 8)))
        lo, hi, q = mp.mpf('0.3'), mp.mpf(40), (mp.sqrt(5)-1)/2
        for _ in range(140):
            u, v = hi-q*(hi-lo), lo+q*(hi-lo)
            lo, hi = (lo, v) if th(u) > th(v) else (u, hi)
        X = (lo+hi)/2
        return {'a': ok, 'b': (X, th(X)), 'c': mp.tan(th(N(g.x1))*mp.pi/180)}
    w = g._full
    if 'sec' in w and 'cosec' not in w:
        L = lambda s: N(g.a)/mp.cos(s)**2 + N(g.b)*mp.tan(s) - N(g.c)
        poles = [mp.pi/2]
    else:
        L = lambda s: N(g.a)/mp.sin(s)**2 + N(g.b)*mp.cos(s)/mp.sin(s) - N(g.c)
        poles = []
    e = [mp.mpf('0.001')] + poles + [mp.pi-mp.mpf('0.001')]
    r = []
    for i in range(len(e)-1):
        r += scan(L, e[i]+mp.mpf('0.0003'), e[i+1]-mp.mpf('0.0003'), 1200)
    return {'a': g.a - g.c == g.e, 'b': [[dgr(s) for s in r]]}


def least(X, Y):
    a, b = sp.symbols('a b')
    S = sum((v-a*u-b)**2 for u, v in zip(X, Y))
    s = sp.solve([sp.diff(S, a), sp.diff(S, b)], [a, b])
    return s[a], s[b]


@verifier('stat.scatter_calc')
def scatter_calc(g, route):
    if route == 'two_phases':
        X = sp.solve(g.l1-g.l2, x)[0]
        f = lambda s: (g.l1 if s <= X else g.l2).subs(x, s)
        r = [s for s in (sp.solve(g.l1-g.y3, x)[0], sp.solve(g.l2-g.y3, x)[0])]
        ok = ([r[0]] if r[0] <= X else []) + ([r[1]] if r[1] > X else [])
        assert len(ok) == 1
        return {'a': X, 'b': True, 'c': f(g.x2), 'd': ok[0]}
    X = [g[f'x{i}'] for i in range(9) if f'x{i}' in g]
    Y = [g[f'y{i}'] for i in range(9) if f'y{i}' in g]
    a, b = least(X, Y)
    if route == 'units':
        c, d = least(Y, X)
        rr = mp.sign(N(a))*mp.sqrt(N(a*c))
        U = [v*F(9, 5)+32 for v in X] if 'F, where' in g._full or '1.8' in g._full else [v/F(12) for v in X] if 'years' in g._full else [1000*v for v in X]
        return {'a': rr, 'b': (N(a), N(b)), 'c': rr, 'd': N(least(U, Y)[0])}
    c, d = least(Y, X)
    return {'a': N(a*g.v+b), 'b': N(c*g.w+d), 'c': bool(g.far > max(X))}


@verifier('calc.volume_calc')
def volume_calc(g, route):
    f = fn(g.f)
    if route == 'vase':
        V = mp.pi*simpson(lambda s: f(s)**2, 0, N(g.H), 1200)
        m = [s for s in scan(lambda s: mp.diff(f, s), 0, N(g.H), 600)]
        top = max(m, key=f)
        first = next(s for s in m if abs(f(s)-f(top)) < 1e-12)
        return {'a': V, 'b': (f(first), first), 'c': V*N(g.den)/1000}
    if route == 'ring':
        h = fn(g.g)
        X, = scan(lambda s: f(s)-h(s), mp.mpf('0.05'), 60, 1500)
        q = lambda w: mp.quad(w, [0, X/8, X])
        return {'a': q(lambda s: f(s)-h(s)), 'b': mp.pi*q(lambda s: f(s)**2)-mp.pi*q(lambda s: h(s)**2)}
    top = bracket(lambda s: f(s)-N(g.H), mp.mpf(0), mp.mpf(200))
    vol = lambda L: 2*mp.pi*mp.quad(lambda s: s*(f(L)-f(s)), [0, L])
    X = bracket(lambda s: vol(s)-N(g.frac)/100*vol(top), mp.mpf('0.01'), top)
    return {'a': vol(top), 'b': f(X)}


@verifier('calc.tangent_calc')
def tangent_calc(g, route):
    if route == 'meets_again':
        f = fn(g.f)
        p = N(g.p)
        e = mp.mpf('1e-8')
        m = (f(p+e)-f(p-e))/(2*e)
        c = f(p)-m*p
        d = lambda s: (f(s)-m*s-c)/(s-p)**2
        lo, hi = N(g.lo), N(g.hi)
        r = scan(d, lo, p-mp.mpf('0.03'), 600) + scan(d, p+mp.mpf('0.03'), hi, 600)
        assert len(r) == 1
        a, b = sorted([p, r[0]])
        return {'a': (m, c), 'b': r[0], 'c': abs(simpson(lambda s: f(s)-m*s-c, a, b))}
    if route == 'implicit':
        G = sp.lambdify((x, y), g.G, 'mpmath')
        Y = lambda s, near=None: bracket(lambda v: G(s, v)-N(g.c), near-1 if near is not None else mp.mpf(-9), near+1 if near is not None else mp.mpf(9))
        X = N(g.X0)
        r = scan(lambda v: G(X, v)-N(g.c), -9, 9, 900)
        assert len(r) == 1
        loc = lambda s: mp.findroot(lambda v: G(s, v)-N(g.c), r[0])
        m = mp.diff(loc, X)
        assert abs(m-sp.lambdify((x, y), g.d, 'mpmath')(X, r[0])) < 1e-9
        return {'a': True, 'b': r[0], 'c': -1/m}
    f, h = fn(g.f), fn(g.g)
    X, = scan(lambda s: f(s)-h(s), mp.mpf('0.02'), 15, 1500)
    a = angle([1, mp.diff(f, X), 0], [1, mp.diff(h, X), 0])
    return {'a': (X, h(X)), 'b': min(a, 180-a)}


@verifier('stat.bayes_calc')
def bayes_calc(g, route):
    if route == 'two_tests':
        M = mp.mpf(10)**9
        ill = M*N(g.p)/100
        pp, fp = ill*N(g.s)/100, (M-ill)*N(g.f)/100
        p2, f2 = pp*N(g.s)/100, fp*N(g.f)/100
        return {'a': (pp+fp)/M, 'b': pp/(pp+fp), 'c': p2/(p2+f2)}
    if route == 'binomial_source':
        nn, c = int(g.nn), int(g.c) if 'c' in g else 1
        def exact(p):
            row = [mp.mpf(1)]
            for _ in range(nn):
                row = [(row[i] if i < len(row) else 0)*(1-p) + (row[i-1]*p if i else 0) for i in range(len(row)+1)]
            return row[c]
        a, b = exact(N(g.p1)), exact(N(g.p2))
        tot = N(g.w0)*a+(1-N(g.w0))*b
        return {'a': a, 'b': tot, 'c': N(g.w0)*a/tot}
    a, b = phi((N(g.c)-N(g.m1))/N(g.s1)), phi((N(g.c)-N(g.m2))/N(g.s2))
    u, v = N(g.sh)*a, (100-N(g.sh))*b
    tot = (u+v)/100
    miss = mp.mpf(1)
    for _ in range(int(g.nn)):
        miss *= 1-tot
    return {'a': tot, 'b': u/(u+v), 'c': 1-miss}


def heron(P, Q, S):
    a, b, c = size(sub(P, Q)), size(sub(Q, S)), size(sub(S, P))
    s = (a+b+c)/2
    return mp.sqrt(s*(s-a)*(s-b)*(s-c))


@verifier('vec.space_calc')
def space_calc(g, route):
    n_ = lambda P: [N(v) for v in P]
    if route == 'cuboid':
        M = tuple((a+b)/F(2) for a, b in zip(g.A, g.G))
        return {'a': M, 'b': angle(n_(g.G), n_(M)), 'c': heron(n_(g.B), n_(g.C), n_(M))}
    if route == 'point_to_line':
        at = lambda l: [N(a)+l*N(b) for a, b in zip(g.A, g.d)]
        d2 = lambda l: size(sub(at(l), n_(g.P)))**2
        a, b, c = d2(mp.mpf(0)), d2(mp.mpf(1)), d2(mp.mpf(2))
        L = (3*a-4*b+c)/(2*(a-2*b+c))
        return {'a': L, 'b': mp.sqrt(d2(L)), 'c': heron(at(mp.mpf(0)), at(N(g.k0)), n_(g.P))}
    u = sp.symbols('u v w')
    s = sp.solve([sum(a*b for a, b in zip(u, g.A)), sum(a*b for a, b in zip(u, g.B)), u[2]-1], u, dict=True)[0]
    w = [s[v] for v in u]
    A = heron([mp.mpf(0)]*3, n_(g.A), n_(g.B))
    det = sp.Matrix([list(g.A), list(g.B), w]).det()
    q = rat(2*A/size(n_(w)), 20)*(1 if det > 0 else -1)
    V = abs(sp.Matrix([list(g.A), list(g.B), list(g.C)]).det())/F(6)
    return {'a': tuple(q*c for c in w), 'b': A, 'c': 3*N(V)/A, 'd': V}
