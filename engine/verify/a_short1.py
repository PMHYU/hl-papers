import mpmath as mp
import sympy as sp
from ..core import verifier

mp.mp.dps = 30
x, th = sp.symbols('x theta')


def fn(e, v=x):
    return sp.lambdify(v, e, 'mpmath')


def roots_of(coeffs):
    return mp.polyroots([mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in coeffs], maxsteps=300, extraprec=300)


def bracket(f, a, b):
    fa, fb, side = f(a), f(b), 0
    for _ in range(200):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if fc == 0 or abs(b - a) < mp.mpf(10)**-27:
            return c
        if fc * fb < 0:
            a, fa, side = b, fb, 0
        else:
            fa = fa / 2
        b, fb = c, fc
    return c


def scan(f, lo, hi, n=960):
    lo, hi = mp.mpf(lo), mp.mpf(hi)
    pts = [lo + (hi - lo) * i / n for i in range(n + 1)]
    def val(t):
        try:
            v = f(t)
            return v if mp.isfinite(v) and abs(mp.im(v)) < 1e-20 else None
        except (ZeroDivisionError, ValueError):
            return None
    vs = [val(t) for t in pts]
    out = []
    def add(t):
        if lo - mp.mpf('1e-12') <= t <= hi + mp.mpf('1e-12') and all(abs(t - o) > 1e-7 for o in out):
            out.append(t)
    for i in range(n + 1):
        if vs[i] is not None and abs(vs[i]) < mp.mpf('1e-22'):
            add(pts[i])
        if i < n and vs[i] is not None and vs[i+1] is not None and vs[i] * vs[i+1] < 0 and abs(vs[i] - vs[i+1]) < 1e3:
            t = bracket(f, pts[i], pts[i+1])
            if abs(f(t)) < 1e-15:
                add(t)
        if 0 < i < n and None not in vs[i-1:i+2] and abs(vs[i]) < 1e-4 and abs(vs[i]) <= min(abs(vs[i-1]), abs(vs[i+1])) and vs[i-1]*vs[i+1] > 0:
            t = mp.findroot(lambda s: mp.diff(f, s), pts[i], verify=False)
            if abs(f(t)) < 1e-18:
                add(t)
    return sorted(out)


@verifier('alg.poly_roots')
def poly_roots(g, route):
    if route == 'complex_root':
        w = sp.expand(g.root)
        re, im = sp.re(w), sp.im(w)
        a, b, c = sp.symbols('a b c')
        P = lambda t: t**3 + a*t**2 + b*t + c
        e = sp.expand(P(w))
        third = P(g.xint) if 'xint' in g else (P(0) - g.yint if 'yint' in g else a + g.sum)
        s = sp.solve([sp.re(e.subs({a: 0, b: 0, c: 0})) + sp.re(w**2)*a + re*b + c, sp.im(sp.expand(w**3)) + sp.im(sp.expand(w**2))*a + im*b, third], [a, b, c], dict=True)
        assert len(s) == 1
        s = s[0]
        rt = roots_of([1, s[a], s[b], s[c]])
        other = [t for t in rt if abs(mp.im(t)) > 1e-9 and abs(t - mp.mpmathify(sp.N(w, 30))) > 1e-9]
        assert len(other) == 1
        return {'a': other[0], 'b': (s[a], s[b], s[c])}
    if route == 'ap_roots':
        k = sp.Symbol('k')
        kv = sp.solve(2*g.b**3 - 9*g.b*k + 27*g.d, k)
        assert len(kv) == 1
        rt = roots_of([1, g.b, kv[0], g.d])
        mids = [t for i, t in enumerate(rt) if abs(2*t - sum(r for j, r in enumerate(rt) if j != i)) < 1e-12]
        assert len(mids) == 1 and min(abs(p - q) for i, p in enumerate(rt) for q in rt[:i]) > 1e-6
        return {'a': mids[0], 'b': kv[0], 'c': [t for t in rt if t is not mids[0]] and [[t for t in rt if t is not mids[0]]]}
    c = sp.Poly(g.f, x).all_coeffs()
    al, be = roots_of(c)
    new = [sp.lambdify(sp.symbols('alpha beta'), e, 'mpmath')(al, be) for e in (g.r1, g.r2)]
    N, T = mp.re(new[0] + new[1]), mp.re(new[0] * new[1])
    eq = x**2 - sp.nsimplify(sp.Float(str(N), 25), rational=True, tolerance=1e-15)*x + sp.nsimplify(sp.Float(str(T), 25), rational=True, tolerance=1e-15)
    return {'a': (al + be, al * be), 'b': al**2 + be**2, 'c': eq}


@verifier('calc.integration')
def integration(g, route):
    quad = lambda e, a, b: mp.quad(fn(e), mp.linspace(mp.mpmathify(sp.N(a, 30)), mp.mpmathify(sp.N(b, 30)), 9))
    if route == 'differentiate_then_hence':
        return {'a': g.F, 'b': quad(g.f, g.lo, g.hi)}
    if route == 'substitution':
        return {'a': quad(g.f, g.lo, g.hi)}
    hi = g.hi if 'hi' in g else sp.E
    lo = 0 if 'hi' in g else 1
    return {'a': g.p, 'b': mp.pi * quad(g.y**2, lo, hi)}


@verifier('trig.equations')
def trig(g, route):
    if route == 'quadratic_form':
        f = fn(g.lhs)
        sols = scan(f, sp.N(g.a, 30), sp.N(g.b, 30))
        q = fn(g.quad)
        ratios = {mp.nstr(f(t) / q(t), 12) for t in map(mp.mpf, ('0.31', '0.77', '1.9', '2.6', '4.4', '5.7'))}
        return {'a': len(ratios) == 1, 'b': [sols]}
    if route == 'identity_then_solve':
        l, r = fn(g.L), fn(g.Rhs)
        same = all(abs(l(t) - r(t)) < 1e-18 for t in map(mp.mpf, ('0.31', '0.77', '1.9', '2.6', '4.4')))
        L, Rr = fn(g.eqL), fn(g.eqR)
        e = mp.mpf('1e-6')
        s = scan(lambda t: L(t) - Rr(t), e, mp.pi - e, 959)
        return {'a': same, 'b': [s]}
    A = mp.pi - mp.asin(mp.mpmathify(sp.N(g.sA, 30)))
    B = mp.atan(mp.mpmathify(sp.N(g.tB, 30))) if 'tB' in g else mp.acos(1 / mp.mpmathify(sp.N(g.secB, 30)))
    return {'a': mp.cos(A), 'b': mp.sin(A + B), 'c': abs(A + B - mp.pi) > 1e-9}


@verifier('alg.logs_sequences')
def logs(g, route):
    if route == 'log_arithmetic':
        t1, t2, t3 = fn(g.t1), fn(g.t2), fn(g.t3)
        X = scan(lambda t: 2*t2(t) - t1(t) - t3(t), '0.05', 60, 1200)
        assert len(X) == 1
        d = t2(X[0]) - t1(X[0])
        goal, tot, hit = mp.mpmathify(sp.N(g.Sn, 30)), mp.mpf(0), []
        for n in range(1, 200):
            tot += t1(X[0]) + (n - 1) * d
            if abs(tot - n * goal) < 1e-18:
                hit.append(n)
        assert len(hit) == 1
        return {'a': X[0], 'b': d, 'c': hit[0]}
    if route == 'convergent_geometric':
        ratio = fn(g.u2 / g.a)
        lo0, hi0 = (mp.mpf('1e-9'), mp.mpf(10)**6) if g.u2.has(sp.log) else (mp.mpf(-40), mp.mpf(10))
        def at(v):
            a, b = lo0, hi0
            for _ in range(160):
                m = (a + b) / 2
                a, b = (m, b) if ratio(m) < v else (a, m)
            return (a + b) / 2
        S = mp.mpmathify(sp.N(g.S, 30))
        r = 1 - mp.mpf(int(g.a)) / S
        assert abs(r) < 1
        assert abs(sum(int(g.a) * r**n for n in range(2000)) - S) < 1e-9
        return {'a': (at(-1), at(1)), 'b': at(r)}
    a, h = fn(g.R), fn(g.half)
    pts = [t for t in ((2*k + 1) / mp.mpf('26.37') for k in range(-240, 240, 3)) if mp.im(h(t)) == 0]
    L = fn(g.L)
    real = lambda t: L(t) - a(t) if mp.im(L(t)) == 0 and mp.im(a(t)) == 0 else mp.nan
    s = scan(real, mp.mpf('0.0013'), 40, 1301)
    assert len(s) == 1
    return {'a': len(pts) > 3 and all(abs(a(t) - h(t) / 2) < 1e-18 for t in pts), 'b': s[0]}
