import itertools
import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import area as phi, quantile, binom_table
from .i_calculator import N, fn, simpson
from .j_exact import agree, multiple, rat

x, y, n, k, a, b, c, p, q, t, v = sp.symbols('x y n k a b c p q t v')
F = sp.Rational


def plain(e):
    return sp.sympify(e)


@verifier('alg.arithmetic')
def arithmetic(g, route):
    if route == 'from_sum':
        S_ = lambda m: g.S.subs(n, m)
        u = [None] + [S_(m) - S_(m-1) for m in range(1, 60)]
        d = {u[i+1]-u[i] for i in range(1, 58)}
        assert len(d) == 1 and S_(0) == 0
        return {'a': u[1], 'b': sp.interpolate([(i, u[i]) for i in (1, 2, 3)], n), 'c': sum(u[int(g.lo):int(g.hi)+1])}
    if route == 'three_terms':
        hit = [i for i in range(-200, 201) if (g.t2 - g.t1 - g.t3 + g.t2).subs(k, i) == 0]
        assert len(hit) == 1
        T = [e.subs(k, hit[0]) for e in (g.t1, g.t2, g.t3)]
        d, tot, m = T[1]-T[0], 0, []
        for i in range(1, 400):
            tot += T[0] + (i-1)*d
            if tot == g.tot:
                m.append(i)
        assert len(m) == 1
        return {'a': hit[0], 'b': d, 'c': m[0]}
    L = [i for i in range(int(g.A)+1, int(g.B)) if i % g.m == 0]
    return {'a': len(L), 'b': sum(L), 'c': sum(i for i in L if i % g.M)}


@verifier('alg.infinite_series')
def infinite_series(g, route):
    if route == 'two_conditions':
        r = scan(lambda r: N(g.s)*(1-r)*(1+r) - N(g.two), 0, 1)
        assert len(r) == 1
        r = r[0]
        u = N(g.s)*(1-r)
        return {'a': r, 'b': u, 'c': mp.nsum(lambda i: (u*r**i)**2, [0, mp.inf])}
    if route == 'trig_ratio':
        term = sp.Add.make_args(g.ser)
        nm = sp.cos if g.ser.has(sp.cos) else sp.sin
        z = sp.Symbol('z')
        co = sp.Poly(g.ser.subs(nm(x), z), z).all_coeffs()[::-1]
        assert sp.simplify(co[1]**2 - co[0]*co[2]) == 0
        rat_ = co[1]/co[0]*nm(x)
        f = fn(rat_)
        lo, hi = N(g.lo), N(g.hi)
        cut = [w for s in (1, -1) for w in scan(lambda w: f(w) - s, lo, hi)]
        assert len(cut) == 2 and abs(f((cut[0]+cut[1])/2)) < 1 and abs(f(lo + mp.mpf('0.001'))) > 1 - 1e-2
        r = 1 - N(co[0])/N(g.tot)
        assert abs(r) < 1
        return {'a': rat_, 'b': tuple(sorted(cut)), 'c': r*N(co[0])/N(co[1])}
    f = lambda w: N(g.ser.coeff(sp.log(x), 1))/N(g.ser.subs(sp.log(x), 0))*mp.log(w)
    lo, hi = bracket(lambda w: f(w)+1, mp.mpf('0.2'), mp.mpf(1)), bracket(lambda w: f(w)-1, mp.mpf(1), mp.mpf(4))
    u = N(g.ser.subs(sp.log(x), 0))
    s = lambda w: mp.fsum(u*f(w)**i for i in range(700)) - N(g.tot)
    e = mp.mpf('1e-3')
    w = bracket(lambda w: u - N(g.tot)*(1-f(w)), lo, hi)
    assert lo < w < hi and abs(s(w)) < 1e-12
    return {'a': (lo, hi), 'b': w}


@verifier('alg.induction')
def induction(g, route):
    if route == 'nth_derivative':
        d = sp.diff(g.f, x)
        f = g.f
        for i in range(1, 7):
            f = sp.diff(f, x)
            for w in (F(3, 7), F(-5, 4)):
                assert abs(N(f.subs(x, w)) - N(g.F.subs({n: i, x: w}))) < 1e-15*(1 + abs(N(f.subs(x, w))))
        return {'a': d, 'b': True}
    if route == 'rule':
        u = [g.u1]
        for _ in range(30):
            u.append(g.p*u[-1] + g.c)
        assert all(u[i-1] == g.F.subs(n, i) for i in range(1, 31))
        return {'a': u[2], 'b': True}
    L, G = (lambda i: g.L.subs(n, i)), (lambda i: g.G.subs(n, i))
    assert not L(g.nb) > G(g.nb) and g.n0 == g.nb + 1 and all(L(i) > G(i) for i in range(int(g.n0), 60))
    return {'a': True, 'b': True}


@verifier('alg.complex_equations')
def complex_equations(g, route):
    if route == 'conjugate':
        w, r = N(g.w), N(g.rhs)
        kk = N(g.c)
        A = mp.matrix([[w, kk], [kk, mp.conj(w)]])
        s = mp.lu_solve(A, mp.matrix([r, mp.conj(r)]))
        assert abs(s[1] - mp.conj(s[0])) < 1e-20
        return {'a': s[0], 'b': mp.sqrt(mp.re(s[0]*s[1]))}
    if route == 'square_root':
        s = mp.sqrt(N(g.w))
        return {'a': [[s, -s]], 'b': [list(mp.polyroots([1, N(g.b), N(g.c)], maxsteps=200, extraprec=200))]}
    w = lambda s: (s + N(g.a)*1j)/N(g.d)
    line = lambda f: -f(mp.mpf(0))/(f(mp.mpf(1)) - f(mp.mpf(0)))
    k3 = line(lambda s: mp.re(w(s)) - mp.im(w(s)))
    assert mp.re(w(k3)) > 0
    return {'a': (k + g.a*sp.I)/g.d, 'b(i)': line(lambda s: mp.im(w(s))), 'b(ii)': line(lambda s: mp.re(w(s))), 'c': k3}


@verifier('calc.rules')
def rules(g, route):
    if route == 'table':
        X = [g.x0, g.x1, g.x2]
        T = {w: {X[i]: g[f'{w}{i}'] for i in range(3)} for w in ('fv', 'fd', 'gv', 'gd')}
        e = sp.Symbol('e')
        f = lambda at, h: T['fv'][at] + T['fd'][at]*h
        G = lambda at, h: T['gv'][at] + T['gd'][at]*h
        s = lambda E_: sp.diff(E_, e).subs(e, 0)
        inner = T['gv'][g.b]
        return {'a': s(f(g.a, e)*G(g.a, e)), 'b': s(f(inner, G(g.b, e) - inner)), 'c': s(f(g.c, e)/G(g.c, e))}
    if route == 'satisfies':
        f = fn(g.f)
        for w in (mp.mpf('0.3'), mp.mpf('-0.7'), mp.mpf('1.1')):
            assert abs(mp.diff(f, w, 2) + N(g.c1)*mp.diff(f, w) + N(g.c0)*f(w)) < 1e-12*(1 + abs(mp.diff(f, w, 2)))
        z = scan(lambda w: mp.diff(f, w), -2, 2.4, 500)[0]
        r = mp.diff(f, z, 2)/f(z)
        return {'a': Slope(f), 'b': True, 'c': r*sp.Symbol('y')}
    f = fn(g.f)
    for w in ('-0.4', '-2', '0.05'):
        w = mp.mpf(w)
        assert abs(mp.diff(f, w) - 1/(1+w*w)) < 1e-15 and abs(f(w) - mp.atan(w) - f(mp.mpf(0))) < 1e-20
    return {'a': True, 'b': f(mp.mpf(0))}


class Slope:
    def __init__(self, f, at=('0.21', '-0.6', '1.3')):
        self.f, self.at = f, [mp.mpf(i) for i in at]

    def agrees_with(self, e):
        h = fn(e)
        return all(abs(h(w) - mp.diff(self.f, w)) < 1e-12*(1 + abs(h(w))) for w in self.at)


@verifier('calc.area_exact')
def area_exact(g, route):
    if route == 'y_axis':
        f, h = fn(g.f), N(g.h)
        X = bracket(lambda s: f(s) - h, N(g.lo) + mp.mpf('1e-6'), mp.mpf(400))
        z = bracket(f, N(g.lo) + mp.mpf('1e-6'), mp.mpf(100))
        assert abs(X - N(g.X)) < 1e-18 and abs(z - N(g.x0)) < 1e-18
        under = simpson(f, z, X)
        s = sp.solve(sp.Eq(g.f, y), x)
        inv = s[0].subs(y, x)
        assert abs(f(N(inv.subs(x, F(2, 5)))) - mp.mpf(2)/5) < 1e-18
        return {'a': inv, 'b': X*h - under, 'c': under}
    if route == 'equal_areas':
        f = fn(g.f)
        z = [i for i in scan(f, 0, 60, 1200) if i > 1e-6]
        assert len(z) == 1
        A = -simpson(f, 0, z[0])
        assert A > 0 and abs(z[0] - N(g.a)) < 1e-12
        K = mp.findroot(lambda u: mp.quad(f, [z[0], u]) - A, z[0]*mp.mpf('1.4'))
        assert K > z[0]
        return {'a': z[0], 'b': A, 'c': K}
    f, h, X = fn(g.f), fn(g.g), N(g.X)
    z = scan(lambda s: f(s) - h(s), 0, X)
    assert len(z) == 1
    low = lambda s: min(f(s), h(s))
    return {'a': (z[0], f(z[0])), 'b': simpson(low, 0, z[0]) + simpson(low, z[0], X)}


@verifier('calc.volume_exact')
def volume_exact(g, route):
    if route == 'find_limit':
        f = fn(g.f)
        vol = lambda s: mp.pi*mp.quad(lambda u: f(u)**2, [0, s])
        top = mp.mpf('0.5')
        while vol(top) < N(g.V):
            top *= mp.mpf('1.3')
            assert top < 1000
        K = bracket(lambda s: vol(s) - N(g.V), mp.mpf('1e-6'), top)
        assert K > 0
        return {'a': Volume(f), 'b': K}
    f = fn(g.f)
    X = N(g.X)
    assert all(f(X*i/40) >= -1e-20 for i in range(41))
    V = mp.pi*simpson(lambda s: f(s)**2, 0, X)
    if route == 'trig':
        nm = sp.sin if g.f.has(sp.sin) else sp.cos
        return {'a': agree(nm(g.ang)**2, g.rhs, x), 'b': V}
    top = max(f(mp.mpf(i)/50) for i in range(-400, 401))
    assert top == f(mp.mpf(0))
    return {'a': top, 'b': V}


class Volume:
    def __init__(self, f):
        self.f = f

    def agrees_with(self, e):
        h = fn(e, k)
        return all(abs(h(s) - mp.pi*simpson(lambda u: self.f(u)**2, 0, s)) < 1e-9*(1 + abs(h(s))) for s in map(mp.mpf, ('0.4', '1.1', '1.7')))


class Solves:
    def __init__(self, rhs, x0, y0, at):
        self.rhs, self.x0, self.y0, self.at = sp.lambdify((x, y), rhs, 'mpmath'), N(x0), N(y0), [mp.mpf(i) for i in at]

    def agrees_with(self, e):
        h = fn(e)
        return abs(h(self.x0) - self.y0) < 1e-18 and all(abs(mp.diff(h, w) - self.rhs(w, h(w))) < 1e-10*(1 + abs(self.rhs(w, h(w)))) for w in self.at)


def march(rhs, x0, y0, x1, m=400):
    f = sp.lambdify((x, y), rhs, 'mpmath')
    def go(m):
        s, w, h = N(x0), N(y0), (N(x1)-N(x0))/m
        for _ in range(m):
            a1 = f(s, w); a2 = f(s+h/2, w+h*a1/2); a3 = f(s+h/2, w+h*a2/2); a4 = f(s+h, w+h*a3)
            s, w = s+h, w + h*(a1+2*a2+2*a3+a4)/6
        return w
    u, w = go(m), go(2*m)
    return w + (w-u)/15


@verifier('calc.de_exact')
def de_exact(g, route):
    if route == 'separable':
        return {'a': Solves(g.F, 0, g.y0, ('0.05', '0.11', '0.16')), 'b': mp_close(march(g.F, 0, g.y0, g.x1), g)}
    if route == 'homogeneous':
        for X in (F(3, 2), F(7, 5)):
            agree(g.F.subs({x: X, y: v*X}) - v, g.G, v)
        return {'a': True, 'b': Solves(g.F, 1, g.y1, ('1.01', '1.03', '1.06'))}
    x0 = 0 if 'X' in g else 1
    I = {True: 1/sp.cos(x)}.get('X' in g)
    if I is None:
        m = sp.simplify(g.P*x)
        I = x**m
        want = re.search(r'Show that \$(.*?)\$', g._asked['a']).group(1)
        assert want == ('x' if m == 1 else f'x^{m}') or want == f'x^{{{m}}}'
    f, P_ = fn(I), fn(g.P)
    assert all(abs(mp.diff(f, w) - P_(w)*f(w)) < 1e-12*(1 + f(w)) for w in map(mp.mpf, ('0.3', '0.9', '1.2')))
    at = ('0.2', '0.7', '1.1') if x0 == 0 else ('0.8', '1.3', '2.2')
    return {'a': True, 'b': Solves(g.Q - g.P*y, x0, g.y1, at)}


class mp_close:
    def __init__(self, v, g):
        self.v = v

    def agrees_with(self, e):
        return abs(N(e) - self.v) < 1e-6*(1 + abs(self.v))


@verifier('trig.identities')
def trig_identities(g, route):
    if route == 'double_angle':
        for i in range(1, 9):
            w = N(g.X0)*i/9
            assert abs(fn(g.L)(w) - fn(g.G)(w)) < 1e-18
        return {'a': True, 'b': N(g.E)}
    if route == 'shifted':
        z = scan(lambda w: fn(g.L)(w) - fn(g.Rr)(w), mp.mpf('-1.5707'), mp.mpf('1.5707'))
        assert len(z) == 1
        return {'a': mp.tan(z[0]), 'b': 1/mp.cos(z[0])**2}
    for w in (F(2, 5), F(7, 3), F(-9, 7)):
        assert abs(N(g.L.subs(x, w)) - N(g.Q.subs(x, w))) < 1e-15*(1 + abs(N(g.L.subs(x, w))))
    D = sp.cos(x)**2 if g.L.has(sp.tan) else sp.sin(x)**2
    E_ = sp.expand(sp.expand(g.L.rewrite(sp.cos) if False else g.L)*D)
    f0, d0 = fn(g.L), fn(D)
    f = lambda w: f0(w)*d0(w)
    e = mp.mpf('1e-4')
    z = scan(f, e/3, 2*mp.pi - e/3, 1500)
    z = [w for w in z if d0(w) > 1e-8]
    for w in (mp.mpf(0), 2*mp.pi):
        try:
            if d0(w) > 1e-8 and abs(f0(w)) < 1e-20:
                z.append(w)
        except ZeroDivisionError:
            pass
    return {'a': True, 'b': [z]}


@verifier('stat.exact_models')
def exact_models(g, route):
    if route == 'symmetry':
        sd = (N(g.lo) - N(g.mu))/quantile(N(g.p))
        P = lambda s: phi((N(s) - N(g.mu))/sd)
        mid = P(g.hi) - P(g.lo)
        return {'a': mid, 'b': mid/(1 - P(g.lo)), 'c': N(g.N)*(P(g.mu) - P(g.lo))}
    if route == 'two_normals':
        z = (N(g.A) - N(g.m1))/N(g.s1)
        s2 = bracket(lambda s: phi((N(g.B) - N(g.m2))/s) - (1 - phi(z)), mp.mpf('0.5'), mp.mpf(90))
        w = bracket(lambda s: phi((s - N(g.m2))/s2) - phi((N(g.v) - N(g.m1))/N(g.s1)), N(g.m2) - 6*s2, N(g.m2) + 6*s2)
        return {'a': abs(z), 'b': s2, 'c': w}
    nn, j = int(g.N), int(g.j)
    assert g.j1 == j + 1
    f = lambda s: binom_table(nn, s)[j] - N(g.m)*binom_table(nn, s)[j+1]
    z = bracket(f, mp.mpf('0.001'), mp.mpf('0.999'))
    T = binom_table(nn, z)
    mu = sum(i*w for i, w in enumerate(T))
    return {'a': z, 'b': (mu, sum(i*i*w for i, w in enumerate(T)) - mu**2)}


@verifier('func.polynomials_exact')
def polynomials_exact(g, route):
    if route == 'factor_and_remainder':
        P = lambda A, B: (lambda s: g.c3.subs(x, s) + A*s*s + B*s + g.c0)
        r, h = -g.fac.subs(x, 0), -g.dv.subs(x, 0)
        hit = [(A, B) for A in range(-160, 161) for B in [R_(g, r, A)] if B is not None and P(A, B)(h) == g.rem]
        assert len(hit) == 1
        A, B = hit[0]
        z = [s for i in range(1, 4) for s in ()] or mp.polyroots([N(g.c3.coeff(x, 3)), A, N(B), N(g.c0)], maxsteps=300, extraprec=200)
        f = g.c3.coeff(x, 3)
        for s in z:
            f *= x - rat(mp.re(s), 5)
        return {'a': (A, B), 'b': f}
    if route == 'touching':
        c2, a0 = g.c2, g.a
        pp = -(3*a0**2 + 2*c2*a0)
        qq = -(a0**3 + c2*a0**2 + pp*a0)
        z = [i for i in range(-90, 91) if i != a0 and i**3 + c2*i*i + pp*i + qq == 0]
        assert len(z) == 1
        w = z[0]
        f = lambda s: s**3 + c2*s*s + pp*s + qq
        cuts = sorted([a0, w])
        ends = [-sp.oo] + cuts + [sp.oo]
        tests = [cuts[0]-1, F(cuts[0]+cuts[1], 2), cuts[1]+1]
        reg = [(ends[i], ends[i+1]) for i in range(3) if f(tests[i]) < 0]
        return {'a': w, 'b': (pp, qq), 'c': [reg]}
    r = mp.polyroots([N(g.Q.coeff(x, i)) for i in (2, 1, 0)], maxsteps=300, extraprec=200)
    s, w = r
    txt = g._asked['c']
    new = [s/w, w/s] if 'beta}{' in txt or 'alpha}{' in txt else ([1/s**2, 1/w**2] if 'frac' in txt else [s*s, w*w])
    S1, P1 = mp.re(new[0]+new[1]), mp.re(new[0]*new[1])
    return {'a': (mp.re(s+w), mp.re(s*w)), 'b': mp.re(s*s+w*w), 'c': x**2 - rat(S1, 900)*x + rat(P1, 900)}


def R_(g, r, A):
    v = F(-(g.c3.subs(x, r) + A*r*r + g.c0), r)
    return v if v.q == 1 else None


@verifier('func.log_graphs')
def log_graphs(g, route):
    if route == 'log_features':
        f = fn(g.f)
        h = N(g.h)
        assert f(h + mp.mpf('1e-25')) < -40 or f(h + mp.mpf('1e-25')) > 40
        z = mp.findroot(f, (h + mp.mpf('0.0001'), h + mp.mpf(500)), solver='anderson', maxsteps=400) if f(h+mp.mpf('1e-9'))*f(h+500) < 0 else None
        z = bracket(lambda u: f(h + mp.exp(u)), mp.mpf(-30), mp.mpf(30)) if z is None else z
        z = h + mp.exp(bracket(lambda u: f(h + mp.exp(u)), mp.mpf(-30), mp.mpf(30)))
        return {'a': x - g.h, 'b': z, 'c': [Inverse(f, h), [(g.h, sp.oo)]]}
    if route == 'through_points':
        A = g.y0 - g.c
        z = scan(lambda s: N(A)*s**int(g.x2) + N(g.c) - N(g.y2), mp.mpf('0.01'), 12)
        assert len(z) == 1
        B = z[0]
        f = lambda s: N(A)*B**s + N(g.c)
        side = f(mp.mpf(3)) > N(g.c)
        return {'a': (g.c, A, B), 'b': f(N(g.j)), 'c': [[(g.c, sp.oo) if side else (-sp.oo, g.c)]]}
    F1, F2, l1, l2 = fn(g.A1), fn(g.A2), mp.log(N(g.b)), mp.log(N(g.B))
    ok_ = lambda w: F1(w) > 0 and F2(w) > 0
    f = lambda w: mp.log(F1(w))/l1 - mp.log(F2(w))/l2
    ok = [i for i in range(-60, 61) if ok_(mp.mpf(i)) and abs(f(mp.mpf(i))) < 1e-20]
    near = [w for w in scan(lambda s: f(s) if ok_(s) else mp.nan, -61, 61, 1220)]
    assert len(near) <= len(ok) and all(g.Q.subs(x, i) == 0 for i in ok) and ok
    return {'a': True, 'b': [ok] if len(ok) > 1 else ok[0]}


class Inverse:
    def __init__(self, f, h):
        self.f, self.h = f, h

    def agrees_with(self, e):
        w = fn(e)
        return all(abs(self.f(w(s)) - s) < 1e-12 for s in map(mp.mpf, ('-2', '0.4', '3.1')))
