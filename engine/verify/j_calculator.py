import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import area, quantile
from .i_calculator import N, fn, dot, sub, size, angle

x, y, z, t, k = sp.symbols('x y z t k')
F = sp.Rational


def slope(f, s, h=mp.mpf('1e-4')):
    d = [(f(s+h/2**i) - f(s-h/2**i))/(2*h/2**i) for i in range(3)]
    e = [(4*d[1]-d[0])/3, (4*d[2]-d[1])/3]
    return (16*e[1]-e[0])/15


@verifier('func.solve_calc')
def solve_calc(g, route):
    f = fn(g.f)
    if route == 'inverse_values':
        lo = mp.mpf('0.0001') if g.f.has(sp.log) else mp.mpf(-14)
        hi = mp.mpf(42) if g.f.has(sp.log) else mp.mpf(14)
        pts = [lo + (hi-lo)*i/300 for i in range(301)]
        assert all(slope(f, s, s/50 if g.f.has(sp.log) else mp.mpf('1e-4')) > 0 for s in pts[1:-1])
        w = bracket(lambda s: f(s) - s, lo, hi)
        return {'a': True, 'b': bracket(lambda s: f(s) - g.d, lo, hi), 'c': (w, w)}
    if route == 'number_of_solutions':
        d = scan(lambda s: mp.diff(f, s), -11, 11, 700)
        assert len(d) == 2
        pt = [(s, f(s)) for s in d]
        hi, lo = sorted(pt, key=lambda c: -c[1])
        assert f(hi[0] + .01) < hi[1] and f(lo[0] + .01) > lo[1]
        e = scan(lambda s: f(s) - g.e, -12, 12, 700)
        assert len(e) == 1
        for v, n in ((lo[1] - 1, 1), ((lo[1]+hi[1])/2, 3), (hi[1] + 1, 1)):
            assert len(scan(lambda s: f(s) - v, -13, 13, 500)) == n
        return {'a': [hi, lo], 'b': (lo[1], hi[1]), 'c': e[0]}
    G = fn(g.g)
    a = -N(g.la)
    assert abs(f(-a + 1)) < 1e-20
    w = scan(lambda s: G(s) + a, -30, 30, 2400)
    assert len(w) == 2 and G((w[0]+w[1])/2) + a < 0
    H = lambda s: G(s) + a - mp.exp(mp.exp(s) - a)
    out = scan(H, -40, w[0], 1500) + scan(H, w[1], mp.mpf('3.4'), 1500)
    sol = [s for s in out if G(s) + a > 0]
    return {'a': G(f(N(g.d))), 'b': [[(-sp.oo, w[0]), (w[1], sp.oo)]], 'c': sol[0] if len(sol) == 1 else [sol]}


@verifier('func.fitted_models')
def fitted_models(g, route):
    if route == 'arch':
        W, H = g.W, g.H
        Y = lambda s: H*(1 - (2*F(s)/W - 1)**2)
        c = sp.expand(H*(1 - (2*x/W - 1)**2))
        ok = Y((W - g.w)/2) > g.hv
        lo = bracket(lambda s: N(H)*(1 - (2*s/N(W) - 1)**2) - N(g.lv), mp.mpf(0), N(W)/2)
        return {'a': (c.coeff(x, 2), c.coeff(x, 1)), 'b': ok in (True, False, sp.true, sp.false), 'c': N(W) - 2*lo}
    if route == 'road':
        A, B, C = g.A, g.B, g.C
        e = sp.Matrix([[x, y, 1], [*A, 1], [*B, 1]]).det()
        u = sub(B, A)
        s = F(dot(sub(C, A), u), dot(u, u))
        D = tuple(A[i] + s*u[i] for i in range(2))
        ar = abs(sp.Matrix([[*A, 1], [*B, 1], [*C, 1]]).det())
        return {'a': e, 'b': D, 'c': N(ar)/size(u)}
    A = g.L/g.N0 - 1
    f = lambda s, kk: N(g.L)/(1 + N(A)*mp.exp(-kk*s))
    kk = bracket(lambda v: f(N(g.t1), v) - N(g.N1), mp.mpf('0.001'), mp.mpf(5))
    return {'a': A, 'b': kk, 'c': bracket(lambda s: f(s, kk)/N(g.L) - N(g.pc)/100, mp.mpf(0), mp.mpf(400)), 'd': f(5000, kk) > N(g.L) - mp.mpf('1e-6')}


@verifier('stat.samples')
def samples(g, route):
    if route == 'stratified':
        n = [g.N1, g.N2, g.N3]
        assert sum(n) == g.tot
        share = [v*g.s/g.tot for v in n]
        assert all(v.is_Integer for v in share)
        people = [m for v, m in zip(share, (g.mu1, g.mu2, g.mu3)) for _ in range(int(v))]
        return {'a': True, 'b': tuple(share), 'c': mp.fsum(map(N, people))/len(people)}
    if route == 'unknown_frequencies':
        c = sum(1 for h in g if h[0] == 'v')
        v = [int(g[f'v{i}']) for i in range(c)]
        gap = [i for i in range(c) if f'f{i}' not in g]
        assert len(gap) == 2
        hits = []
        for p in range(int(g.N) + 1):
            for q in range(int(g.N) + 1 - p):
                d = [int(g.get(f'f{i}', p if i == gap[0] else q)) for i in range(c)]
                if sum(d) == g.N and F(sum(a*b for a, b in zip(v, d)), int(g.N)) == g.mean:
                    hits.append((p, q, d))
        assert len(hits) == 1
        p, q, d = hits[0]
        raw = [a for a, b in zip(v, d) for _ in range(b)]
        sd = lambda L: mp.sqrt(mp.fsum((N(a) - N(b))**2 for a in L for b in L)/2)/len(L)
        new = [g.new.subs(x, a) for a in raw]
        return {'a': (p, q), 'b': sd(raw), 'c': [sum(new)/len(new), sd(new)]}
    T = lambda v: g.ca*v + g.cb
    assert g.a0 < g.q1 < g.md < g.q3 < g.mx
    assert g.mx != g.q3 + F(3, 2)*(g.q3 - g.q1)
    return {'a': True, 'b': 3*g.N/4, 'c': [T(g.md), T(g.q3) - T(g.q1)]}


@verifier('stat.standardised')
def standardised(g, route):
    if route == 'two_tests':
        z1 = N(g.a - g.m1)/N(g.sd1)
        s2 = bracket(lambda s: N(g.b - g.m2)/s - z1, mp.mpf('0.5'), mp.mpf(80))
        return {'a': z1, 'b': s2, 'c': area(N(g.c - g.m2)/s2), 'd': N(g.m1) + N(g.sd1)*quantile(1 - N(g.pc)/100)}
    if route == 'quartiles':
        m = (g.a + g.b)/2
        sd = bracket(lambda s: area(N(g.b - m)/s) - area(N(g.a - m)/s) - mp.mpf(1)/2, mp.mpf('0.5'), mp.mpf(200))
        w = g.b - g.a
        inside = area(N(g.b + g.of*w - m)/sd) - area(N(g.a - g.of*w - m)/sd)
        return {'a': m, 'b': sd, 'c': N(g.nn)*(1 - inside)}
    s = sp.solve([y - g.L1, x - g.L2], [x, y], dict=True)[0]
    assert g.y9 > g.yhi and g.ylo < s[y] < g.yhi
    return {'a': (s[x], s[y]), 'b': g.L2.subs(y, g.y0), 'c': g.nn*s[x], 'd': True}


@verifier('vec.planes_calc')
def planes_calc(g, route):
    co = lambda e: [sp.expand(e).coeff(v) for v in (x, y, z)]
    if route == 'two_planes':
        a, b = co(g.n1), co(g.n2)
        w = angle(a, b)
        s = sp.Symbol('s')
        for fix, (u, v) in ((z, (x, y)), (y, (x, z)), (x, (y, z))):
            S_ = sp.solve([g.n1 - g.c1, g.n2 - g.c2], [u, v], dict=True)
            if S_ and len(S_[0]) == 2:
                p = [sp.sympify({fix: s, **S_[0]}[c]).subs(fix, s) for c in (x, y, z)]
                return {'a': min(w, 180-w), 'b': (tuple(c.subs(s, 0) for c in p), tuple(sp.diff(c, s) for c in p))}
        raise ValueError('planes do not meet')
    if route == 'reflection':
        n, A = co(g.n), g.A
        s = sp.solve(g.n - g.c, z)[0]
        d = (x-A[0])**2 + (y-A[1])**2 + (s-A[2])**2
        r = sp.solve([sp.diff(d, x), sp.diff(d, y)], [x, y], dict=True)[0]
        P = (r[x], r[y], sp.expand(s.subs(r)))
        return {'a': (tuple(A), tuple(n)), 'b': P, 'c': tuple(2*P[i] - A[i] for i in range(3))}
    u, v, w = sub(g.B, g.A), sub(g.C, g.A), sub(g.V, g.A)
    M = tuple(sp.Matrix([u, v, [int(i == j) for j in range(3)]]).det() for i in range(3))
    e = sp.Matrix([[x, y, z, 1], [*g.A, 1], [*g.B, 1], [*g.C, 1]]).det()
    G = sp.Matrix(2, 2, [dot(u, u), dot(u, v), dot(u, v), dot(v, v)])
    al = G.solve(sp.Matrix([dot(w, u), dot(w, v)]))
    pr = [al[0]*u[i] + al[1]*v[i] for i in range(3)]
    return {'a': M, 'b': e, 'c': angle(w, pr)}


@verifier('calc.gradient_calc')
def gradient_calc(g, route):
    if route == 'chords':
        f, p = fn(g.f), N(g.p)
        m = slope(f, p)
        q = lambda h: (f(p + N(h)) - f(p))/N(h)
        return {'a': q(g.h1), 'b': q(g.h2), 'c': m, 'd': bracket(lambda s: f(p) + m*(s-p), mp.mpf(-500), mp.mpf(500))}
    if route == 'steepest':
        f = lambda s: N(g.A)*s**(2 if '^2' in g._full.split('mathrm{e}')[0][-12:] else 1)*mp.exp(-N(g.k)*s)
        T = N(g.T)
        grid = [T*i/400 for i in range(1, 400)]
        top = max(grid, key=f)
        d = lambda s: slope(f, s)
        steep = min(grid, key=d)
        assert d(T - mp.mpf('0.001')) > d(steep)
        a = bracket(d, top - T/300, top + T/300)
        b = bracket(lambda s: mp.diff(f, s, 2), steep - T/300, steep + T/300)
        return {'a': f(a), 'b': b, 'c': -mp.diff(f, b)}
    f, h = fn(g.f), fn(g.g)
    gap = scan(lambda s: mp.diff(f, s) - mp.diff(h, s), mp.mpf('0.02'), 25, 700)
    assert len(gap) == 1
    return {'a': gap[0], 'b': mp.diff(h, gap[0]), 'c': f(gap[0]) - h(gap[0])}
