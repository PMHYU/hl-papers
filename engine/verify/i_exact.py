import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan, roots_of
from .i_calculator import N, fn, dot, sub, size, simpson

x, y, z, n, k, a_, b_ = sp.symbols('x y z n k a b')
F = sp.Rational


@verifier('alg.binomial_calc')
def binomial_calc(g, route):
    if route == 'one_term':
        two = {}
        for t in sp.Add.make_args(sp.expand(g.base)):
            c, e = t.as_coeff_exponent(x)
            two[e] = c
        d = {sp.Integer(0): sp.Integer(1)}
        for _ in range(int(g.N)):
            new = {}
            for e, c in d.items():
                for f, h in two.items():
                    new[e+f] = new.get(e+f, 0) + c*h
            d = new
        want = g.xm.as_coeff_exponent(x)[1] if 'xm' in g else sp.Integer(0)
        assert ('constant' in g._words['b']) == ('xm' not in g)
        return {'a': len(d), 'b': d[want]}
    if route == 'approximate':
        c = [sp.Integer(1), sp.Integer(0), sp.Integer(0)]
        m = g.base.coeff(x)
        for _ in range(int(g.N)):
            c = [c[0], c[1] + m*c[0], c[2] + m*c[1]]
        e = sum(v*x**i for i, v in enumerate(c))
        s, = sp.solve(g.base - g.v, x)
        ap, tv = e.subs(x, s), g.v**g.N
        assert abs(s*m) < F(1, 5)
        return {'a': e, 'b': ap, 'c': N(abs(ap-tv)/tv*100)}
    hits = []
    for m in range(2, 60):
        a = F(g.c1, m) if not hasattr(g.c1, 'p') else g.c1/m
        if F(m*(m-1), 2)*a*a == g.c2:
            hits.append((sp.Integer(m), a))
    assert len(hits) == 1
    m, a = hits[0]
    return {'a': (m, a), 'b': sp.expand((1 + a*x)**int(m)).coeff(x, 3)}


@verifier('trig.solve_calc')
def solve_calc(g, route):
    if route == 'ambiguous':
        A = mp.radians(N(g.A))
        bx, by = N(g.c)*mp.cos(A), N(g.c)*mp.sin(A)
        h = mp.sqrt(N(g.a)**2 - by**2)
        cs = [bx + h, bx - h]
        assert min(cs) > 0
        an = [mp.degrees(abs(mp.arg(mp.mpc(bx - c, by)/mp.mpc(-c, 0)))) for c in cs]
        return {'a': [an], 'b': cs[0] - cs[1]}
    if route == 'equation':
        f, e = fn(g.f), N(g.e)
        top = max(f(s) for s in scan(lambda s: mp.diff(f, s), 0, e))
        big = scan(lambda s: f(s) - N(g.d), 0, N(g.big), 2400)
        return {'a': max(top, f(mp.mpf(0))), 'b': [scan(lambda s: f(s) - N(g.d), 0, e)], 'c': len(big)}
    t, L, s = N(g.t), N(g.L), N(g.L - g.b)
    ar = simpson(lambda r: r*t, s, L)
    return {'a': ar, 'b': 2*N(g.b) + simpson(lambda r: L, 0, t) + simpson(lambda r: s, 0, t), 'c': t*N(g.big)/ar}


@verifier('func.practical_calc')
def practical_calc(g, route):
    if route == 'average_cost':
        C = lambda m: g.v + F(g.F, 1)/m
        assert abs(N(C(sp.Integer(10)**12)) - N(g.v)) < 1e-6
        lo, hi = 1, 1
        while C(hi) >= g.lim:
            hi *= 2
        while hi - lo > 1:
            m = (lo + hi)//2
            lo, hi = (m, hi) if C(m) >= g.lim else (lo, m)
        return {'a': N(C(g.N)), 'b': True, 'c': hi}
    if route == 'remainders':
        P = x**3 + a_*x**2 + b_*x + g.c
        rem = lambda s: sp.rem(P, x + s, x)
        sol = sp.solve([rem(g.s) - g.r1, rem(g.t) - g.r2], [a_, b_], dict=True)[0]
        real = scan(fn(P.subs(sol)), -40, 40, 4000)
        return {'a': (sol[a_], sol[b_]), 'b': [real] if len(real) > 1 else real[0]}
    L = lambda i: N(g.ten)*(mp.log(i)/mp.log(10) + N(g.pw))
    assert g.base == 10
    i0 = N(g.I)
    return {'a': L(i0), 'b': L(i0*N(g.k)), 'c': bracket(lambda r: L(r) - L(mp.mpf(1)) - N(g.d), mp.mpf(1), mp.mpf(1000))}


@verifier('vec.lines_exact')
def lines_exact(g, route):
    if route == 'find_constant':
        s, u = sp.symbols('s u')
        col = [g.get(f'b{i}', k) for i in range(3)]
        assert col.count(k) == 1
        sol, = sp.solve([g.a[i] + s*g.d[i] - col[i] - u*g.e[i] for i in range(3)], [s, u, k], dict=True)
        return {'a': sp.Matrix([list(g.d), list(g.e)]).rank() == 2, 'b': [sol[k], tuple(g.a[i] + sol[s]*g.d[i] for i in range(3))]}
    if route == 'foot':
        s = sp.Symbol('s')
        q = sp.expand(sum((g.a[i] + s*g.d[i] - g.A[i])**2 for i in range(3)))
        c2, c1, c0 = sp.Poly(q, s).all_coeffs()
        m = -c1/(2*c2)
        return {'a': tuple(g.a[i] + m*g.d[i] for i in range(3)), 'b': sp.sqrt(q.subs(s, m))}
    X = sp.symbols('x y z')
    e = sp.Matrix([[*X, 1], [*g.A, 1], [*g.B, 1], [*g.C, 1]]).det()
    cs = [e.coeff(v) for v in X]
    d = e.subs({v: 0 for v in X})
    return {'a': e, 'b': abs(d)/sp.sqrt(sum(c*c for c in cs))}


@verifier('calc.techniques')
def techniques(g, route):
    J = lambda f, a, b: mp.quad(lambda u: f(mp.mpf(a) + (b-a)*mp.sin(u)**2)*(b-a)*mp.sin(2*u), mp.linspace(0, mp.pi/2, 5))
    if route == 'parts_twice':
        return {'a': g.f, 'b': J(fn(g.f), 0, N(g.up))}
    if route == 'inverse_trig':
        return {'a': sp.diff(g.f, x), 'b': J(fn(g.f), 0, N(g.up))}
    v = sp.solve(sp.diff(g.Q, x), x)[0]
    return {'a': (x - v)**2 + g.Q.subs(x, v), 'b': J(fn(g.m/g.Q), N(g.lo), N(g.hi))}


@verifier('func.rational_exact')
def rational_exact(g, route):
    f = g.f
    if route == 'linear':
        nu, de = sp.fraction(sp.together(f))
        va = sp.solve(de, x)[0]
        assert va == g.va and nu.subs(x, va) != 0
        inv, = sp.solve(f - y, x)
        return {'a': [x - va, y - sp.limit(f, x, sp.oo)], 'b': inv.subs(y, x), 'c': True}
    nu, de = sp.fraction(sp.together(f))
    assert sp.solve(de, x) == [g.s] and nu.subs(x, g.s) != 0
    if route == 'oblique':
        m = sp.limit(f/x, x, sp.oo)
        c = sp.limit(f - m*x, x, sp.oo)
        return {'a': y - m*x - c, 'b': [sorted(sp.solve(sp.numer(sp.together(sp.diff(f, x))), x))]}
    poly = sp.expand(nu - g.L*de)
    q = sp.expand(g.quad)
    ok = sp.expand(q - poly) == 0 or sp.expand(q + poly) == 0
    h = sp.together(f - g.L.coeff(x)*x)
    lv = sorted((sp.simplify(h.subs(x, r)) for r in sp.solve(sp.numer(sp.together(sp.diff(h, x))), x)), key=lambda v: float(v))
    assert len(lv) == 2
    raw, pole, mid = fn(h), N(g.s), (N(lv[0]) + N(lv[1]))/2
    hl = lambda s: raw(s) if abs(s - pole) > 1e-25 else mp.mpf(10)**9
    assert not scan(lambda s: hl(s) - mid, -60, 60, 1500) and all(scan(lambda s: hl(s) - v, -60, 60, 1500) for v in (N(lv[0]) - 1, N(lv[1]) + 1))
    return {'a': bool(ok), 'b': (lv[0], lv[1])}
