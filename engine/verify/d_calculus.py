import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

x, y, t, k, h = sp.symbols('x y t k h')
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e, v=x: sp.lambdify(v, e, 'mpmath')
rat = lambda v: sp.nsimplify(sp.Float(str(v), 20), rational=True, tolerance=1e-12)


def slope(f, a):
    c = lambda s: (f(a+s) - f(a-s))/(2*s)
    s = mp.mpf(1)/2**7
    T = [[c(s/2**i)] for i in range(7)]
    for i in range(1, 7):
        for j in range(1, i+1):
            T[i].append(T[i][j-1] + (T[i][j-1]-T[i-1][j-1])/(4**j-1))
    return T[6][6]


@verifier('calc.tangents')
def tangents(g, route):
    f = fn(g.f) if route != 'unknown_constants' else None
    if route == 'normal_triangle':
        m, y0 = slope(f, N(g.x0)), f(N(g.x0))
        if 'normal' in g._words['a']:
            m = -1/m
        m, c = rat(m), rat(y0 - m*N(g.x0))
        return {'a': y - m*x - c, 'b': abs(c*c/m)/2}
    if route == 'through_point':
        w = scan(lambda p: f(p) + slope(f, p)*(N(g.X)-p) - N(g.Y), -15, mp.mpf('15.01'), 601)
        assert len(w) == 2
        yi = sp.lambdify(sp.Symbol('p'), g.yi, 'mpmath')
        return {'a': all(abs(f(p) - p*slope(f, p) - yi(p)) < 1e-15 for p in map(mp.mpf, ('.3', '1.7', '-2.2'))), 'b': [w]}
    a, b = sp.symbols('a b')
    gap = lambda A, B: fn(g.f.subs({a: A, b: B}))
    x0 = N(g.x0)
    M = sp.Matrix([[rat(gap(1, 0)(x0)), rat(gap(0, 1)(x0))], [rat(slope(gap(1, 0), x0)), rat(slope(gap(0, 1), x0))]])
    v = sp.Matrix([g['T'].subs(x, g.x0), g['T'].subs(x, 1) - g['T'].subs(x, 0)])
    return {'a': tuple(v), 'b': tuple(M.LUsolve(v))}


@verifier('calc.behaviour')
def behaviour(g, route):
    if route == 'stationary_points':
        f = fn(g.f)
        pos = 'x>0' in g._text.replace(' ', '').replace('&gt;', '>') or bool(re.search(r'where \$x(>|&gt;)', g._text))
        lo = mp.mpf('.0201') if pos else mp.mpf('-9.013')
        s = scan(lambda u: mp.atan(mp.diff(f, u)), lo, mp.mpf('9.017'), 901)
        out = {'a': [(u, f(u)) for u in s], 'b': all((f(u + h_) - f(u))*(f(u - h_) - f(u)) > 0 for u in s for h_ in (mp.mpf('.01'), mp.mpf('.002')))}
        if 'c' in g._words:
            w = scan(lambda u: mp.atan(mp.diff(f, u, 2)), max(lo, min(s) - 5), max(s) + 5, 901)
            assert len(w) == 1
            out['c'] = w[0]
        return out
    if route == 'derivative_graph':
        up = 'R$, between' in g._text and 'is above' in g._text.split('shaded region $S$')[0]
        s = 1 if up else -1
        b, c = g.b, g.c
        d1 = lambda u: s*6*N(g.A1)/N(b)**3*u*(N(b)-u)
        d2 = lambda u: -s*6*N(g.A2)/N(c-b)**3*(u-N(b))*(N(c)-u)
        v1 = N(g.f0) + mp.quad(d1, [0, N(b)])
        v2 = v1 + mp.quad(d2, [N(b), N(c)])
        assert ('maximum' in g._words['a']) == up
        return {'a': b, 'b': (v1, v2), 'c': (0, b) if up else (b, c)}
    d = g.f
    D = sp.expand(sp.diff(d, x))
    least = lambda K: (lambda p: p.subs(x, -p.coeff(x, 1)/(2*p.coeff(x, 2))))(sp.expand(D.subs(k, K)))
    fl = lambda K: N(least(sp.Float(str(K), 28)))
    s = scan(fl, -20, mp.mpf('20.03'), 501)
    assert len(s) == 2 and fl((s[0]+s[1])/2) > 0
    class Slope:
        def agrees_with(self, e):
            for K in (sp.Rational(1, 3), sp.Rational(-7, 4)):
                f = fn(g.f.subs(k, K))
                if any(abs(slope(f, u) - N(e.subs({k: K, x: sp.Float(str(u), 28)}))) > 1e-12 for u in map(mp.mpf, ('.4', '-1.3', '2.2'))):
                    return False
            return True
    return {'a': Slope(), 'b': [[(s[0], s[1])]]}


@verifier('calc.antiderivatives')
def antiderivatives(g, route):
    if route == 'from_gradient':
        d, x0, y0 = fn(g.g), N(g.x0), N(g.y0)
        class Curve:
            def agrees_with(self, e):
                f = fn(e)
                side = [mp.mpf(s) for s in ('.13', '.41', '.77', '1.2')]
                pts = [x0 + s for s in side] if x0 >= 0 else [x0 - s for s in side]
                return abs(f(x0) - y0) < 1e-18 and all(abs(f(p) - y0 - mp.quad(d, [x0, (x0+p)/2, p])) < 1e-14 for p in pts)
        m = rat(d(x0))
        return {'a': Curve(), 'b': y - g.y0 - m*(x - g.x0)}
    if route == 'area_between':
        f, l = fn(g.f), fn(g.l)
        s = scan(lambda u: f(u) - l(u), -12, mp.mpf('12.01'), 901)
        return {'a': [s], 'b': abs(mp.quad(lambda u: f(u) - l(u), [s[0], (s[0]+s[1])/2, s[1]]))}
    f, lo = fn(g.g), N(g.lo)
    if g.g.has(sp.sqrt(x)) or g.g.has(1/sp.sqrt(x)):
        F = lambda u: mp.quad(f, mp.linspace(lo, u, 5)) - N(g['V'])
    else:
        F = lambda u: mp.quad(f, [lo, (lo+u)/2, u]) - N(g['V'])
    hi = lo + mp.mpf('.01')
    while F(hi) < 0:
        hi = lo + (hi-lo)*mp.mpf('1.5')
        assert hi < 1e5
    return {'a': bracket(F, lo + (hi-lo)/3, hi)}


def series(f, m=3):
    return [rat(c) for c in mp.taylor(f, 0, m)]


@verifier('calc.limits')
def limits(g, route):
    if route == 'lhopital':
        F, D = fn(g.N), fn(g.D)
        def coef(f, j, m=32, R=mp.mpf('.01')):
            return sum(f(R*mp.expjpi(mp.mpf(2)*i/m))*mp.expjpi(-mp.mpf(2)*i*j/m) for i in range(m))/m/R**j
        assert abs(coef(F, 0)) < 1e-12 and abs(coef(F, 1)) < 1e-12 and abs(coef(D, 0)) < 1e-12 and abs(coef(D, 1)) < 1e-12
        return {'a': mp.re(coef(F, 2)/coef(D, 2))}
    if route == 'series_limit':
        c = series(fn(g.f))
        top = fn(g.top/g.bot)
        return {'a': sum(v*x**i for i, v in enumerate(c)), 'b': rational_limit(top)}
    if route == 'series_from_equation':
        f = sp.lambdify((x, y), g.rhs, 'mpmath')
        P = sp.Integer(g.y0)
        for _ in range(4):
            r = sp.series(g.rhs.subs(y, P), x, 0, 4).removeO()
            P = g.y0 + sp.integrate(sp.expand(r), x)
            P = sum(sp.expand(P).coeff(x, i)*x**i for i in range(4))
        return {'a': 2*P.coeff(x, 2) == g.y2, 'b': P}
    f = fn(g.f)
    d = fn(g.d)
    return {'a': all(abs(slope(f, u) - d(u)) < 1e-14 for u in map(mp.mpf, ('.3', '-1.1', '2.4'))), 'b': -1/rat(slope(f, N(g.x0)))}


def rational_limit(f):
    s = mp.mpf(1)/2**4
    T = [[(f(s/2**i) + 0)] for i in range(12)]
    for i in range(1, 12):
        for j in range(1, i+1):
            T[i].append(T[i][j-1] + (T[i][j-1]-T[i-1][j-1])/(2**j-1))
    return sp.nsimplify(sp.Float(str(T[11][11]), 18), rational=True, tolerance=1e-9)


@verifier('calc.implicit')
def implicit(g, route):
    if route != 'related_rates':
        F = sp.lambdify((x, y), g.F - g.K, 'mpmath')
        def dydx(a, b):
            return -mp.diff(F, (a, b), (1, 0))/mp.diff(F, (a, b), (0, 1))
    if route == 'tangent_at_point':
        class Slope:
            def agrees_with(self, e):
                E = sp.lambdify((x, y), e, 'mpmath')
                n = 0
                for a, b in ((.7, 1.3), (1.9, .6), (-1.1, 2.3), (.4, -1.7)):
                    a, b = mp.mpf(str(a)), mp.mpf(str(b))
                    fy = mp.diff(F, (a, b), (0, 1))
                    if abs(fy) > .05:
                        if abs(E(a, b) - dydx(a, b)) > 1e-10*max(1, abs(E(a, b))):
                            return False
                        n += 1
                return n >= 2
        x0, y0 = N(g.x0), N(g.y0)
        assert abs(F(x0, y0)) < 1e-20
        s = mp.mpf('1e-9')
        near = lambda a: mp.findroot(lambda b: F(a, b), y0)
        m = (near(x0+s) - near(x0-s))/(2*s)
        m = sp.nsimplify(sp.Float(str(m), 15), rational=True, tolerance=1e-8)
        return {'a': Slope(), 'b': y - g.y0 - m*(x - g.x0)}
    if route == 'horizontal_tangents':
        E = sp.lambdify((x, y), g.e, 'mpmath')
        ok = all(abs(E(a, b) - dydx(a, b)) < 1e-12 for a, b in ((mp.mpf('.7'), mp.mpf('1.3')), (mp.mpf('1.9'), mp.mpf('.6'))))
        P = sp.Poly(g.F - g.K, x)
        A, B, C = P.all_coeffs()
        ys = sp.solve(B**2 - 4*A*C, y)
        pts = sorted([(sp.simplify((-B/(2*A)).subs(y, v)), v) for v in ys])
        assert len(pts) == 2
        return {'a': ok, 'b': pts}
    T = g._text
    s = mp.mpf('1e-7')
    if 'cone' in T:
        c = lambda v: (3*v*(N(g.H)/N(g.R))**2/mp.pi)**(mp.mpf(1)/3)
        v0 = mp.pi*(N(g.R)/N(g.H))**2*N(g.h0)**3/3
        assert abs(N(g['V'].subs(h, g.h0)) - v0) < 1e-20
        return {'a': True, 'b': slope(lambda u: c(v0 + N(g.rt)*u*s*1000), mp.mpf(0))/(s*1000)}
    if 'balloon' in T:
        v0 = 4*mp.pi*N(g.r0)**3/3
        rad = lambda u: (3*(v0 + N(g.rt)*u)/(4*mp.pi))**(mp.mpf(1)/3)
        return {'a': mp.diff(rad, 0), 'b': mp.diff(lambda u: 4*mp.pi*rad(u)**2, 0)}
    if 'ladder' in T:
        top = lambda u: mp.sqrt(N(g.L)**2 - (N(g.p1) + N(g.rt)*u)**2)
        return {'a': mp.diff(top, 0), 'b': mp.diff(lambda u: mp.asin(top(u)/N(g.L)), 0)}
    rad = lambda u: mp.sqrt(N(g.r0)**2 + N(g.rt)*u)
    rate = lambda r0: mp.diff(lambda u: 2*mp.pi*mp.sqrt(r0**2 + N(g.rt)*u), 0)*r0
    return {'a': mp.diff(rad, 0), 'b': abs(rate(mp.mpf(2)) - rate(mp.mpf(7))) < 1e-15}


def lowest(f, a, b):
    q = (mp.sqrt(5)-1)/2
    a, b = mp.mpf(a), mp.mpf(b)
    for _ in range(45):
        c, d = b - q*(b-a), a + q*(b-a)
        if f(c) < f(d):
            b = d
        else:
            a = c
    w = mp.mpf('1e-3')
    return bracket(lambda u: mp.diff(f, u), (a+b)/2 - w, (a+b)/2 + w)


@verifier('calc.optimisation')
def optimisation(g, route):
    if route == 'container':
        T = g._text
        V = N(g['V'])
        lids = 1 if re.search(r'no lid', T) else 2
        def area(r):
            if 'cylind' in T:
                H = V/(mp.pi*r*r)
                return lids*mp.pi*r*r + 2*mp.pi*r*H
            H = V/(r*r)
            return lids*r*r + 4*r*H
        A = sp.lambdify(next(iter(g.A.free_symbols)), g.A, 'mpmath')
        m = lowest(area, 1, 40)
        return {'a': all(abs(A(u) - area(u)) < 1e-15*A(u) for u in (mp.mpf(3), mp.mpf('5.7'))), 'b': m, 'c': area(m)}
    if route == 'open_box':
        a, b = N(g.a), N(g.b)
        V = lambda u: u*(a - u - u)*(b - u - u)
        m = lowest(lambda u: -V(u), 0, min(a, b)/2)
        z = scan(lambda u: V(u) - N(g['T']), 0, min(a, b)/2, 501)
        assert len(z) == 2
        s = sp.Symbol('x')
        class Vol:
            def agrees_with(self, e):
                return all(abs(N(e.subs(s, sp.Rational(u))) - V(mp.mpf(u.split('/')[0])/int(u.split('/')[1]))) < 1e-15 for u in ('1/2', '7/3', '5/1'))
        return {'a': Vol(), 'b': (0, min(g.a, g.b)/sp.Integer(2)), 'c': (m, V(m)), 'd': (z[0], z[1])}
    f = fn(g.f)
    X, Y = N(g.X), N(g.Y)
    d = lambda u: mp.hypot(u - X, f(u) - Y)
    pos = bool(re.search(r'where \$x(>|&gt;)', g._text))
    grid = [(mp.mpf('.01') if pos else mp.mpf(-8)) + mp.mpf(i)/50 for i in range(1100)]
    i = min(range(len(grid)), key=lambda i: d(grid[i]))
    m = lowest(d, grid[max(i-1, 0)], grid[i+1])
    class Dist:
        def agrees_with(self, e):
            E = fn(e)
            return all(abs(E(u) - d(u)) < 1e-18 for u in map(mp.mpf, ('.4', '1.3', '2.9', '6.1')))
    return {'a': Dist(), 'b': (m, f(m)), 'c': d(m)}


@verifier('calc.revolution')
def revolution(g, route):
    if route == 'between_curves':
        f, G = fn(g.f), fn(g.g)
        z = [u for u in scan(lambda u: f(u) - G(u), mp.mpf('.0207'), mp.pi if g.f.has(sp.sin) else 25, 1501)]
        assert len(z) == 1
        X = z[0]
        def simpson(q, m=400):
            root_like = lambda u: q(X*u*u)*2*X*u
            w = [root_like(mp.mpf(i)/m) for i in range(m+1)]
            return (w[0] + w[-1] + 4*sum(w[1::2]) + 2*sum(w[2:-1:2]))/(3*m)
        class Near:
            def __init__(self, v): self.v = v
            def agrees_with(self, e): return abs(N(e) - self.v) < 1e-7*max(1, abs(self.v))
        return {'a': X, 'b': Near(simpson(lambda u: f(u) - G(u))), 'c': Near(mp.pi*simpson(lambda u: f(u)**2 - G(u)**2))}
    f = fn(g.f)
    if route == 'about_y':
        hi = N(g.hi)
        xs = lambda v: bracket(lambda u: f(u) - v, mp.mpf('1e-12') if g.f.has(sp.log) else mp.mpf(0), mp.mpf(60) if not g.f.has(sp.exp) else mp.mpf(8))
        X = xs(hi)
        log = g.f.has(sp.log)
        lo = N(g.lo) if log else f(mp.mpf(0))
        x0 = xs(lo) if log else mp.mpf(0)
        ar = x0*(hi-lo) + mp.quad(lambda u: hi - f(u), mp.linspace(x0, X, 7))
        vol = mp.pi*x0**2*(hi-lo) + 2*mp.pi*mp.quad(lambda u: u*(hi - f(u)), mp.linspace(x0, X, 7))
        class Inverse:
            def agrees_with(self, e):
                E = sp.lambdify(y, e, 'mpmath')
                return all(abs(f(E(lo + (hi-lo)*c)) - (lo + (hi-lo)*c)) < 1e-15 and E(lo + (hi-lo)*c) >= 0 for c in map(mp.mpf, ('.2', '.55', '.9')))
        return {'a': Inverse(), 'b': ar, 'c': vol}
    lo, top = N(g.lo), N(g.top)
    log = g.f.has(sp.log)
    big = mp.mpf(70)
    xs = lambda v: bracket(lambda u: f(u) - v, mp.mpf('.001') if log else mp.mpf(0), big)
    x0 = xs(lo) if log else mp.mpf(0)
    def vol(v):
        X = xs(v)
        return mp.pi*x0**2*(v-lo) + 2*mp.pi*mp.quad(lambda u: u*(v - f(u)), mp.linspace(x0, X, 5))
    full = vol(top)
    d = bracket(lambda v: vol(v) - full*N(g.pc)/100, lo + (top-lo)/200, top)
    return {'a': full, 'b': d - lo}
