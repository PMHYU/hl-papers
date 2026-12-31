from fractions import Fraction as Fr
import itertools
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket
from .a_short2 import binom_table
from .e_calculus import near, quad

x = sp.symbols('x')
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e: sp.lambdify(x, e, 'mpmath')
rat = lambda f: sp.Rational(f.numerator, f.denominator)
frac = lambda v: Fr(int(sp.Rational(v).p), int(sp.Rational(v).q))
dens = lambda u: mp.exp(-u*u/2)/mp.sqrt(2*mp.pi)


def left(z):
    z = mp.mpf(z)
    s = mp.quad(dens, mp.linspace(0, abs(z), 3 + int(abs(z))))
    return mp.mpf(1)/2 + (s if z > 0 else -s)


def zof(p):
    z = mp.mpf(0)
    for _ in range(60):
        d = (left(z) - p)/dens(z)
        z -= max(-1, min(1, d))
        if abs(d) < 1e-24:
            break
    return z


tail = lambda n, p, k: mp.fsum(binom_table(int(n), p)[int(k):])
pc = lambda v: N(v)/100


@verifier('stat.production')
def production(g, route):
    if route == 'grading':
        mu, sd, a = N(g.mu), N(g.sd), N(g.a)
        lo = left((a-mu)/sd)
        c = pc(g.p)/(1-lo)
        d = tail(g.N, c, g.k)
        return {'a': lo, 'b': mu + sd*zof(1-pc(g.p)), 'c': c, 'd': d, 'e': binom_table(int(g.M), d)[int(g.j)], 'f': a - sd*zof(pc(g.t))}
    if route == 'two_machines':
        ok = lambda m, s: left((N(g.hi)-N(m))/N(s)) - left((N(g.lo)-N(m))/N(s))
        A, B, w = ok(g.m1, g.s1), ok(g.m2, g.s2), pc(g.pa)
        bad = w*(1-A) + (1-w)*(1-B)
        T = binom_table(int(g.N), bad)
        m = mp.fsum(i*t for i, t in enumerate(T))
        v = mp.fsum((i-m)**2*t for i, t in enumerate(T))
        return {'a': A, 'b': 1-bad, 'c': w*(1-A)/bad, 'd': [m, mp.sqrt(v)], 'e': mp.fsum(T[int(g.k)+1:]), 'f': 100*bracket(lambda s: s*(1-A) + (1-s)*(1-B) - pc(g.tg), mp.mpf(0), mp.mpf(1))}
    u, w = zof(pc(g.p1)), zof(1-pc(g.p2))
    M = mp.lu_solve(mp.matrix([[1, u], [1, w]]), mp.matrix([N(g.a), N(g.b)]))
    mu, s = M[0], M[1]
    p = left((N(g.g)-mu)/s)
    E = lambda t: N(g.gain) - (N(g.gain) + N(g.loss))*t
    e = E(p)
    p3 = bracket(lambda t: E(t) - N(g.want), mp.mpf(0), mp.mpf(1))
    m3 = N(g.g) - s*zof(p3)
    assert m3 > mu
    return {'a': [mu, s], 'b': p, 'c': e, 'd': N(g.gain)*N(g.tgt)*(1-p) - N(g.loss)*N(g.tgt)*p, 'e': left((mu-N(g.b))/s)/(1-p), 'f': m3}


@verifier('stat.density_study')
def density_study(g, route):
    if route == 'sine':
        a, k = N(g.a), N(g.k)
        raw = fn(g.g.subs(sp.Symbol('k'), 1))
        f = lambda t: k*raw(t)
        P = lambda s, e: quad(f, s, e, 3)
        assert all(f(a*i/40) >= -1e-20 for i in range(41))
        top = max(range(1, 200), key=lambda i: f(a*i/200))
        h, h2 = P(N(g.h), a), P(N(g.h2), a)
        return {'a': near(P(0, a), 1), 'b': quad(lambda t: t*f(t), 0, a, 3), 'c': bracket(lambda t: P(0, t) - mp.mpf(1)/2, mp.mpf(0), a), 'd': bracket(lambda t: mp.diff(f, t), a*(top-1)/200, a*(top+1)/200), 'e': h, 'f': binom_table(int(g.N), h)[int(g.kk)], 'g': h2/h}
    if route == 'taxi':
        a, c, k = N(g.a), N(g.c), N(g.k)
        r2 = fn(g.f2.subs(sp.Symbol('k'), 1))
        f = lambda t: k*(t*t if t <= a else r2(t))
        I = lambda w, s=0, e=c: sum(quad(lambda t: w(t)*(k*t*t if hi <= a else k*r2(t)), lo, hi, 2) for lo, hi in ((mp.mpf(s), min(a, e)), (max(a, s), mp.mpf(e))) if hi > lo)
        one = lambda t: 1
        m = I(lambda t: t)
        v = I(lambda t: (t-m)**2)
        z = (N(g.lim) - N(g.fx))/N(g.rate)
        return {'a': near(I(one), 1), 'b': I(one, 0, a), 'c': bracket(lambda t: I(one, 0, t) - mp.mpf(1)/2, mp.mpf('.001'), c), 'd': [m, v], 'e': [N(g.fx) + N(g.rate)*m, N(g.rate)*mp.sqrt(v)], 'f': I(one, z, c)}
    c = g.c
    A, B = sp.symbols('a b')
    f = A + B*x**2
    tot = sp.integrate(f, (x, 0, c))
    s = sp.solve([tot - 1, sp.integrate(x*f, (x, 0, c)) - g.E], [A, B])
    h = fn(f.subs(s))
    C = N(c)
    assert min(h(C*i/50) for i in range(51)) > -1e-20
    m = N(g.E)
    sq = quad(lambda t: t*t*h(t), 0, C, 2)
    p = quad(h, m, C, 2)
    return {'a': sp.simplify(tot - g.e1) == 0, 'b': [N(s[A]), N(s[B])], 'c': quad(lambda t: (t-m)**2*h(t), 0, C, 2), 'd': bracket(lambda t: quad(h, 0, t, 2) - mp.mpf(3)/4, mp.mpf(0), C), 'e': mp.pi*sq, 'f': 1 - binom_table(int(g.N), p)[0]}


@verifier('stat.games')
def games(g, route):
    if route == 'taking_turns':
        p = Fr(int(g.u), int(g.w))
        def first(pa, pb, turns=4000):
            pa, pb = mp.mpf(pa.numerator)/pa.denominator if isinstance(pa, Fr) else pa, mp.mpf(pb.numerator)/pb.denominator if isinstance(pb, Fr) else pb
            alive, s = mp.mpf(1), mp.mpf(0)
            for _ in range(turns):
                s += alive*pa
                alive *= (1-pa)*(1-pb)
                if alive < 1e-28:
                    break
            return s
        W = first(p, p)
        P = mp.mpf(p.numerator)/p.denominator
        return {'a': (1-P)*(1-P)*P, 'b': near(W, N(g.win), 1e-20), 'c': P/W, 'd': tail(g.N, W, g.k), 'e': (1-W)*N(g.pay)/W, 'f': bracket(lambda b: first(P, b) - mp.mpf(1)/2, mp.mpf('.0001'), mp.mpf('.9999'))}
    if route == 'unknown_bag':
        r = int(g.red)
        ok = [n for n in range(r, 400) if n > 1 and Fr(r*(r-1), n*(n-1)) == frac(g.p2)]
        assert len(ok) == 1
        n = ok[0]
        cnt = [0, 0, 0]
        for i, j in itertools.permutations(range(n), 2):
            cnt[(i < r) + (j < r)] += 1
        T = [Fr(c, n*(n-1)) for c in cnt]
        E = T[1] + 2*T[2]
        V = sum((i-E)**2*t for i, t in enumerate(T))
        w = (frac(g.cost) - frac(g.v1)*T[1])/T[2]
        z = sp.Symbol('n')
        return {'a': all(sp.simplify((r*(r-1)/g.p2 - (k*k - k)) + (k*k - k - g.K)) == 0 for k in (5, 11)), 'b': sp.Integer(n), 'c': [N(rat(T[0])), N(rat(T[1]))], 'd': [N(rat(E)), N(rat(V))], 'e': N(rat(w)), 'f': tail(g.N, N(rat(T[2])), g.k)}
    s = int(g.s)
    t = g._text
    pick = (lambda a, b: abs(a-b)) if 'difference between' in t else max if 'is the greater' in t else min
    X = [pick(a, b) for a in range(1, s+1) for b in range(1, s+1)]
    P = lambda c: Fr(sum(1 for v in X if c(v)), len(X))
    E = Fr(sum(X), len(X))
    V = sum((v-E)**2 for v in X)/len(X)
    y = [int(g.Y.subs(sp.Symbol('X'), v)) for v in X]
    ym = Fr(sum(y), len(y))
    ys = mp.sqrt(N(rat(sum((v-ym)**2 for v in y)/len(y))))
    assert int(g.top) == max(X)
    pt = N(rat(P(lambda v: v == int(g.top))))
    n, none = 0, mp.mpf(1)
    while 1 - none <= N(g.cq):
        n, none = n+1, none*(1-pt)
    return {'a': P(lambda v: v == int(g.j0)) == frac(g.pj), 'b': [N(rat(E)), N(rat(V))], 'c': N(rat(P(lambda v: v >= int(g.t0) and v > int(g.c0))/P(lambda v: v > int(g.c0)))), 'd': [N(rat(ym)), ys], 'e': tail(g.N, pt, g.k), 'f': sp.Integer(n)}
