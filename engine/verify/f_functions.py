import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .d_functions import Undoes, where
from .e_calculus import N, fn, near, quad, rat, matches

x, y, p, q, t = sp.symbols('x y p q t')
oo = sp.oo
slope = lambda f, u: mp.diff(f, mp.mpf(u))


def levels(f, lo, hi, crit, ends=()):
    return sorted({mp.nstr(f(mp.mpf(c)), 20): f(mp.mpf(c)) for c in list(crit) + list(ends)}.values())


def count(f, c, lo, hi, n=700):
    return len(scan(lambda u: f(u) - c, lo, hi, n))


def heights_with(f, k, lo, hi, marks, n=700):
    m = sorted(marks)
    gaps = [(a, b) for a, b in zip(m, m[1:]) if b - a > 1e-12 and count(f, (a + b)/2, lo, hi, n) == k]
    assert gaps and all(near(u[1], v[0]) for u, v in zip(gaps, gaps[1:])), gaps
    return gaps[0][0], gaps[-1][1]


@verifier('func.inverse_study')
def inverse_study(g, route):
    f = fn(g.f)
    if route == 'odd_logarithm':
        lo, hi = N(g.lo), N(g.hi)
        pts = [hi*mp.mpf(s) for s in ('.11', '.37', '.62', '.93')]
        d = lambda u: slope(f, u)
        edge = hi*(1 - mp.mpf(10)**-12)
        assert f(edge) > 20*0 + f(pts[-1]) and lo == -hi
        X = bracket(lambda u: f(u) - N(g.w), mp.mpf(0), hi*mp.mpf('.9999'))
        return {'a': all(near(f(-u), -f(u)) for u in pts), 'b': matches(d, fn(g.f1), pts), 'c': all(d(s*u) > 0 for u in pts for s in (1, -1)),
                'd': Undoes(g.f, pts=(-1.7, -.6, .31, 1.73, 2.9)), 'e': (lo, hi), 'f': X, 'g': quad(f, 0, N(g.u), 5)}
    if route == 'self_inverse':
        a = N(g.a)
        far = mp.mpf(10)**14
        assert abs(f(a + 1/far)) > 1e8
        m = [mp.re(v) for v in mp.polyroots([N(c) for c in sp.Poly(sp.numer(sp.together(g.f - x)), x).all_coeffs()], maxsteps=300, extraprec=200)]
        h = lambda u: f(mp.exp(u) + a)
        comp = sp.simplify(g.f.subs(x, g.g))
        return {'a': all(near(f(f(a + s)), a + s) for s in (mp.mpf('.7'), mp.mpf('3.1'), mp.mpf('-2.3'))), 'b': [a, rat(f(far*far))], 'c': [m], 'd': True, 'e': comp,
                'f': abs(quad(lambda u: h(u) - a, 0, N(g.u), 4)), 'g': [where(lambda u: f(u) > u, crit=[rat(v) for v in m] + [rat(a)])]}
    P = sp.Poly(g.f, x)
    v = bracket(lambda u: slope(f, u), mp.mpf('-30.3'), mp.mpf('31.7'))
    up = 'least' in g._words['c']
    low = f(v)
    F2 = fn(g.f2)
    neg = '-' in g._text.split('y=tx')[1][:3]
    d = -g.d if neg else g.d
    s = sp.solve(sp.discriminant(P.as_expr() - t*x - d, x), t)
    ends = scan(lambda u: f(u) - N(g.L), v - 9, v + 9, 900)
    return {'a': matches(f, F2, ('.3', '1.7', '-4.1')), 'b': True, 'c': v, 'd': [Undoes(g.f, pts=[float(low) + w for w in (.4, 1.3, 2.9, 7.1)], ok=lambda y: (y >= v - 1e-9) if up else (y <= v + 1e-9)), [(rat(low), oo)]],
            'e': [s], 'f': (min(s), max(s)), 'g': quad(lambda u: N(g.L) - f(u), ends[0], ends[1], 4)}


@verifier('func.related_graphs')
def related_graphs(g, route):
    f = fn(g.f)
    if route == 'reciprocal':
        z = scan(f, mp.mpf('-20.013'), mp.mpf('20.017'), 900)
        h = bracket(lambda u: slope(f, u), mp.mpf('-30.3'), mp.mpf('31.7'))
        rec = lambda u: 1/f(u)
        top = rec(h)
        seen = lambda c: count(f, 1/c, h - 60, h + 60, 1201) > 0
        assert not seen(top/2) and seen(top*2) and seen(mp.mpf(1)) and seen(mp.mpf('.01')) and seen(top*mp.mpf('1.01')) and not seen(top*mp.mpf('.99'))
        A, B = sp.symbols('A B')
        s = sp.solve([sp.expand(sp.expand(A*g.d2 + B*g.d1) - 1).coeff(x, i) for i in (0, 1)], [A, B])
        assert sp.expand(g.d1*g.d2 - g.f) == 0
        F = lambda u: abs(f(u))
        W = (h - 40, h + 40)
        return {'a': True, 'b': True, 'c': (top, 0), 'd': [s[A], s[B]], 'e': quad(rec, N(g.u), N(g.v), 5), 'f': heights_with(F, 4, *W, [0, F(h), 3*F(h)], 1501)}
    if route == 'modulus':
        a = N(g.a)
        L, Rr = a - 5, a + 5
        fit = lambda pts: sp.interpolate([(rat(u), rat(f(u))) for u in pts], x)
        up, dn = fit([a + 1, a + 2, a + 4]), fit([a - 1, a - 2, a - 4])
        ext = [u for u in scan(lambda u: slope(f, u) if abs(u - a) > .01 else mp.mpf(1), mp.mpf('.013'), a - mp.mpf('.02'), 300)]
        top = f(ext[0])
        eps = mp.mpf(10)**-12
        dl, dr = (f(a) - f(a - eps))/eps, (f(a + eps) - f(a))/eps
        ln_ = fn(g.ln)
        s = scan(lambda u: f(u) - ln_(u), -3*a, 3*a, 1200)
        return {'a': [up, dn], 'b': True, 'c': heights_with(f, 3, -2*a, 3*a, [-a*a, 0, top, 2*top], 1201), 'd': bool(abs(f(a + eps) - f(a - eps)) < 1e-9 and abs(dl - dr) > 1),
                'e': quad(f, 0, a, 3), 'f': [s], 'g': [where(lambda u: f(u) > ln_(u), crit=[rat(v) for v in s])]}
    z = scan(f, mp.mpf('-3.013'), mp.mpf('5.017'), 1500)
    h = bracket(lambda u: slope(f, u), z[0], z[1])
    F = lambda u: abs(f(u))
    asy = rat(f(mp.mpf(-90)))
    return {'a': [z], 'b': (h, f(h)), 'c': asy, 'd': True, 'e': -f(h), 'f': heights_with(F, 4, mp.mpf(-80), mp.mpf(5), [0, N(asy), F(h), 2*(N(asy) + F(h))], 5003), 'g': -quad(f, z[0], z[1], 4)}


@verifier('calc.tangent_study')
def tangent_study(g, route):
    f = fn(g.f)
    if route == 'parabola':
        T = fn(g.tg, x, p)
        is_tangent = lambda w: near(T(w, w), f(w)) and near(T(w + 1, w) - T(w, w), slope(f, w))
        X = sp.solve(g.tg - g.tg.subs(p, q), x)
        assert len(X) == 1
        Y = sp.simplify(g.tg.subs(x, X[0]))
        other = lambda w: bracket(lambda v: slope(f, w)*slope(f, v) + 1, mp.mpf('-80.1'), mp.mpf('90.3'))
        yy = lambda w: N(Y.subs({p: sp.Float(str(w), 30), q: sp.Float(str(other(w)), 30)}))
        def area(u, v):
            m = (f(v) - f(u))/(v - u)
            return quad(lambda s: f(u) + m*(s - u) - f(s), u, v, 3)
        Ar = fn(g.Ar, p, q)
        q0 = other(N(g.p0))
        return {'a': all(is_tangent(mp.mpf(w)) for w in ('.7', '-1.9', '3.3')), 'b': [X[0], Y], 'c': all(near(yy(mp.mpf(w)), N(g.yl), 1e-9) for w in ('.7', '1.9')),
                'd': all(near(Ar(mp.mpf(u), mp.mpf(v)), area(mp.mpf(u), mp.mpf(v))) for u, v in (('.3', '1.9'), ('-2.1', '.7'))), 'e': [q0, area(N(g.p0), q0)]}
    if route == 'cubic':
        T = fn(g.tg, x, t)
        good = lambda w: near(T(w, w), f(w)) and near(T(w + 1, w) - T(w, w), slope(f, w))
        def again(w):
            m = slope(f, w)
            c = sp.Poly(g.f, x).all_coeffs()
            rs = mp.polyroots([N(c[0]), N(c[1]), N(c[2]) - m, N(c[3]) - f(w) + m*w], maxsteps=400, extraprec=300)
            return max((mp.re(s) for s in rs), key=lambda s: abs(s - w))
        def area(w):
            v = again(w)
            m = slope(f, w)
            return abs(quad(lambda s: f(s) - f(w) - m*(s - w), min(v, w), max(v, w), 3))
        W = [mp.mpf(s) for s in ('.8', '1.7', '2.9')]
        Ar = fn(g.Ar, t)
        a4 = [area(again(w))/w**4 for w in W]
        r4 = [again(again(w))/w for w in W]
        assert all(near(v, a4[0], 1e-8) for v in a4) and all(near(v, r4[0], 1e-8) for v in r4)
        K = g.K
        return {'a': all(good(w) for w in W), 'b': all(near(again(w), -2*w, 1e-9) for w in W), 'c': scan(lambda w: T(N(K[0]), w) - N(K[1]), mp.mpf('.013'), 9, 600)[0], 'd': all(near(Ar(w), area(w), 1e-8) for w in W),
                'e': [sp.nsimplify(sp.Float(str(r4[0]), 12), rational=True, tolerance=1e-8)*t, sp.nsimplify(sp.Float(str(a4[0]), 12), rational=True, tolerance=1e-8)*t**4], 'f': scan(lambda w: slope(f, w) - N(g.n), mp.mpf('.013'), 12, 600)[0]}
    T = fn(g.tg, x, p)
    W = [mp.mpf(s) for s in ('.8', '1.7', '2.9')]
    good = lambda w: near(T(w, w), f(w)) and near(T(w + 1, w) - T(w, w), slope(f, w))
    cut = lambda w: (w - f(w)/slope(f, w), f(w) - w*slope(f, w))
    n = N(g.n)
    def seg(w):
        v = n*w
        m = (f(v) - f(w))/(v - w)
        return quad(lambda s: f(w) + m*(s - w) - f(s), w, v, 6)
    A = [seg(w) for w in W]
    vol = lambda w: mp.pi*quad(lambda s: f(s)**2, w, n*w, 5)
    return {'a': all(good(w) for w in W), 'b': all(near(cut(w)[0]*cut(w)[1]/2, N(g.Ar)) for w in W), 'c': all(near(cut(w)[0]/2, w) and near(cut(w)[1]/2, f(w)) for w in W),
            'd': bracket(lambda w: w + f(w)*slope(f, w), mp.mpf('.05'), mp.mpf(9)), 'e': A[0] if near(A[0], A[2]) else None, 'f': bracket(lambda w: vol(w) - N(g.V), mp.mpf('.3'), mp.mpf(9))}


@verifier('trig.function_study')
def trig_study(g, route):
    pi = mp.pi
    if route == 'single_wave':
        f = fn(g.f)
        st = scan(lambda u: slope(f, u), 0, 2*pi, 400)
        hi = max(st, key=f)
        lo = min(st, key=f)
        z = [v for v in scan(f, 0, 2*pi, 400) if v > 1e-9]
        rng = [N(g.N)/(f(u) + N(g.c)) for u in (hi, lo)]
        assert all(f(2*pi*i/200) + N(g.c) > 0 for i in range(201))
        return {'a': matches(f, fn(g.f2), ('.3', '1.7', '4.1')), 'b': [f(hi), hi], 'c': [scan(lambda u: f(u) - N(g.w), 0, 2*pi, 401)], 'd': True, 'e': abs(quad(f, 0, z[0], 4)), 'f': (min(rng), max(rng))}
    if route == 'half_angles':
        lhs = lambda u: (1 - mp.cos(2*u))/mp.sin(2*u)
        e = fn(g.eq)
        s = [v for v in scan(lambda u: mp.sin(u) - e(u)*mp.cos(u), 0, pi, 611) if abs(v - pi/2) > 1e-6]
        both = lambda u: mp.tan(u) + mp.cot(u)
        return {'a': all(near(lhs(mp.mpf(u)), mp.tan(mp.mpf(u))) for u in ('.3', '.9', '1.4')), 'b': mp.tan(N(g.ph)), 'c': mp.tan(mp.acos(N(g.cb))/2), 'd': [s], 'e': quad(lhs, N(g.l1), N(g.l2), 3),
                'f': [scan(lambda u: both(u) - N(g.w), mp.mpf('.02'), mp.mpf('1.56'), 500)]}
    f = fn(g.f)
    d = lambda u: slope(f, u)
    st = scan(d, mp.mpf('.0101'), pi - mp.mpf('.0103'), 500)
    assert len(st) == 3
    v = [f(u) for u in st]
    assert near(v[0], v[2]) and v[1] < v[0]
    return {'a': matches(d, fn(g.f1), ('.3', '1.7', '2.9')), 'b': [st], 'c': [v[0], v[1]], 'd': all(near(f(pi - mp.mpf(u)), f(mp.mpf(u))) for u in ('.3', '1.1', '2.5')),
            'e': heights_with(f, 4, 0, pi, [f(mp.mpf(0)) - 1, f(mp.mpf(0)), v[1], v[0], v[0] + 1], 601), 'f': quad(f, 0, pi, 5)}
