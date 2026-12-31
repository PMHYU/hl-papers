import itertools
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .i_calculator import N, fn, dot, sub, size, simpson, angle
from .j_exact import agree, rat

Volume = lambda v: v

x, y, z, n, k, t = sp.symbols('x y z n k t')
F = sp.Rational
pi = sp.pi


def exact(v, forms=(1, sp.sqrt(2), sp.sqrt(3), pi, sp.sqrt(6))):
    for w in forms:
        q = N(v)/N(w)
        for d in range(1, 400):
            if abs(q*d - mp.nint(q*d)) < mp.mpf('1e-18')*d:
                return F(int(mp.nint(q*d)), d)*w
    raise AssertionError('no exact form')


def normal(p):
    return [sp.diff(p, v) for v in (x, y, z)]


@verifier('vec.planes_exact')
def planes_exact(g, route):
    pi_ = {w: g[w] - g[w + 'd'] for w in ('Pi', 'Pa', 'Pb') if w in g}
    put = lambda p, P: p.subs(dict(zip((x, y, z), P)), simultaneous=True)
    def drop(P, plane):
        u, v = sp.symbols('u v')
        c = next(v for v in (z, y, x) if plane.has(v))
        o = [v for v in (x, y, z) if v != c]
        w = sp.solve(plane, c)[0]
        X = [w if v == c else v for v in (x, y, z)]
        d = sum((a-b)**2 for a, b in zip(X, P))
        s = sp.solve([sp.diff(d, v) for v in o], o, dict=True)[0]
        return tuple(sp.nsimplify(sp.sympify(a).subs(s)) for a in X)
    ds = lambda P, Q: sp.sqrt(sum((a-b)**2 for a, b in zip(P, Q)))
    if route == 'line_in_plane':
        two = [a+2*b for a, b in zip(g.A, g.d)]
        return {'a': put(pi_['Pi'], g.A) == 0, 'b': sp.solve(put(pi_['Pi'], two), k)[0], 'c': ds(g.B, drop(g.B, pi_['Pi']))}
    if route == 'angle_exact':
        l = sp.solve(put(pi_['Pi'], [a+t*b for a, b in zip(g.A, g.d)]), t)[0]
        X = tuple(a+l*b for a, b in zip(g.A, g.d))
        P = [a+(l+1)*b for a, b in zip(g.A, g.d)]
        return {'a': X, 'b': exact(mp.asin(N(ds(P, drop(P, pi_['Pi'])))/N(ds(P, X))), (pi,))}
    f = drop(g.A, pi_['Pb'])
    assert put(pi_['Pa'], g.A) == 0
    return {'a': normal(pi_['Pa']) == normal(pi_['Pb']) and pi_['Pa'] != pi_['Pb'], 'b': f, 'c': ds(f, g.A)}


@verifier('geom.arcs_exact')
def arcs_exact(g, route):
    if route == 'segment_area':
        a = g.arc/g.th
        h = sp.cos(g.th/2)*a
        return {'a': a, 'b': Volume(N(a)**2*mp.quad(lambda u: 2*mp.sin(u)**2, [0, N(g.th)/2]))}
    if route == 'shared_area':
        r = sp.Symbol('r')
        s = sorted(sp.solve([2*x + x*y - g.L, x**2*y/2 - g.A], [x, y]))
        ok = all(sp.simplify(g.Q.subs(r, v[0])) == 0 for v in s) and len(s) == 2
        return {'a': ok, 'b': (*s[0], *s[1])}
    m = 3 if 'triangle' in g._full else 6
    a = N(g.a)
    inside = 'vertices lie' in g._full
    R_ = a if inside else a/mp.cos(mp.pi/m)
    P = [(R_*mp.cos(2*mp.pi*i/m), R_*mp.sin(2*mp.pi*i/m)) for i in range(m)]
    S = abs(sum(P[i][0]*P[(i+1) % m][1]-P[(i+1) % m][0]*P[i][1] for i in range(m)))/2
    return {'a': abs(mp.hypot(P[0][0]-P[1][0], P[0][1]-P[1][1]) - N(g.side)) < 1e-20, 'b': Volume(abs(S-mp.pi*a*a))}


@verifier('stat.tree_exact')
def tree_exact(g, route):
    if route == 'with_replacement':
        balls = [1]*int(g.a) + [0]*int(g.b)
        out = list(itertools.product(balls, repeat=int(g.m)))
        w = next(i for i in range(1, 400) if F(int(g.a), int(g.a+g.b)+i) == g.pn)
        return {'a': F(sum(1 for o in out if sum(o) == g.two), len(out)), 'b': F(sum(1 for o in out if any(o)), len(out)), 'c': w}
    if route == 'first_success':
        p = g.p
        w = sp.Symbol('w')
        W = sp.solve(w - (p + (1-p)**2*w), w)[0]
        return {'a': (1-p)*(1-p)*p, 'b': W == g.w, 'c': W*W + 2*W*(1-W)}
    ab = g.pa + g.pb - g.pu
    return {'a': ab, 'b': (g.pu-g.pb)/(1-g.pb), 'c': True}


@verifier('stat.density_exact')
def density_exact(g, route):
    f0 = fn(g.f.subs(k, 1))
    hi = N(g.hi)
    tot = simpson(f0, 0, hi)
    kv = 1/tot
    cdf = lambda s: kv*mp.quad(f0, [0, s])
    med = lambda: bracket(lambda s: cdf(s) - mp.mpf(1)/2, mp.mpf(0), hi)
    if route == 'trig':
        return {'a': Volume(kv), 'b': Volume(cdf(N(g.x1))), 'c': Volume(med())}
    if route == 'exponential':
        return {'a': abs(kv-N(g.kv)) < 1e-9, 'b': Volume(med())}
    top = bracket(lambda s: mp.diff(f0, s), hi*mp.mpf('0.05'), hi*mp.mpf('0.98'))
    return {'a': abs(kv-N(g.kv)) < 1e-9, 'b': rat(top), 'c': Volume(kv*simpson(lambda s: s*f0(s), 0, hi))}


@verifier('calc.motion_exact')
def motion_exact(g, route):
    if route == 'from_acceleration':
        A = fn(g.a, t)
        v = lambda s: N(g.v0) + mp.quad(A, [0, s])
        pts = [(i, rat(v(mp.mpf(i)))) for i in range(3)]
        ve = sp.expand(sp.interpolate(pts, t))
        lo = bracket(A, mp.mpf(0), mp.mpf(30))
        return {'a': ve, 'b': rat(v(lo)), 'c': rat(N(g.s0) + mp.quad(v, [0, N(g.t1)]))}
    if route == 'distance':
        f = fn(g.v, t)
        r = scan(f, 0, 30, 1200)
        r = [s for s in r if s > 1e-9]
        return {'a': [r], 'b': mp.diff(f, N(g.t0)), 'c': rat(simpson(f, 0, r[0]) - simpson(f, r[0], r[1]))}
    f = fn(g.v, t)
    r = scan(f, 0, N(g.Tm), 900)
    assert len(r) == 2
    return {'a': [r], 'b': Volume(mp.diff(f, r[0])), 'c': Volume(abs(mp.quad(f, [r[0], r[1]])))}


@verifier('calc.rates_exact')
def rates_exact(g, route):
    if route == 'circle':
        w = g._full
        if 'balloon' in w:
            V = lambda u: N(g.c)*mp.pi*u
            rad = lambda u: mp.cbrt(3*V(u)/(4*mp.pi))
            T = bracket(lambda u: rad(u)-N(g.a), mp.mpf(0), mp.mpf(100000))
            return {'a': rat(mp.diff(rad, T), 999), 'b': Volume(mp.diff(lambda u: 4*mp.pi*rad(u)**2, T))}
        if 'cube' in w:
            e = lambda u: 100 - N(g.c)*u
            at = lambda v: (100-N(v))/N(g.c)
            b = bracket(lambda s: -mp.diff(lambda u: 6*e(u)**2, at(s)) - N(g.u), mp.mpf('0.5'), mp.mpf(50))
            return {'a': rat(-mp.diff(lambda u: e(u)**3, at(g.a))), 'b': b}
        rad = lambda u: mp.sqrt(N(g.c)*u)
        return {'a': rat(mp.diff(rad, N(g.a)**2/N(g.c))), 'b': True}
    if route == 'ladder':
        X = lambda u: N(g.c)*u
        Y = lambda u: mp.sqrt(N(g.h)**2-X(u)**2)
        T = N(g.a)/N(g.c)
        assert abs(X(T)*mp.diff(X, T)+Y(T)*mp.diff(Y, T)) < 1e-12
        same = bracket(lambda u: mp.diff(X, u)+mp.diff(Y, u), mp.mpf('0.01')*T, N(g.h)/N(g.c)*mp.mpf('0.99'))
        return {'a': True, 'b': rat(abs(mp.diff(Y, T)), 999), 'c': Volume(Y(same))}
    f = fn(g.f)
    Y = lambda u: f(N(g.X0)+N(g.c)*u)
    v = mp.diff(Y, 0)
    if g.f.has(sp.log):
        top = bracket(lambda s: mp.diff(f, s, 2), mp.mpf('0.05'), mp.mpf(30))
        return {'a': rat(v, 2000), 'b': Volume(top)}
    return {'a': rat(v, 2000), 'b': Volume(mp.diff(lambda u: (N(g.X0)+N(g.c)*u)**2+Y(u)**2, 0))}


@verifier('alg.binomial_exact')
def binomial_exact(g, route):
    if route == 'constant_term':
        a = sp.Symbol('a')
        e = sp.expand(g.f)
        T = e.as_ordered_terms()
        c = sum(w for w in T if not w.has(x))
        assert sp.simplify(c-g.ct) == 0
        s = [v for v in range(1, 60) if c.subs(a, v) == g.cc]
        assert len(s) == 1
        return {'a': len(T), 'b': True, 'c': s[0]}
    if route == 'equal_coefficients':
        p0 = g.p0 if 'p0' in g else 1
        ok = []
        for m in range(int(g.p1), 60):
            row = [1]
            a = g.f.base.coeff(x, 1)
            for _ in range(m):
                row = [(row[i] if i < len(row) else 0) + a*(row[i-1] if i else 0) for i in range(len(row)+1)]
            if row[int(g.p1)] == (g.u if 'u' in g else 2)*row[int(p0)]:
                ok.append((m, row[2]))
        assert len(ok) == 1
        return {'a': ok[0][0], 'b': ok[0][1]}
    u, v = N(g.f), N(g.f2)
    m = int(g.m)
    p, q = (u+v)/2, (u-v)/(2*mp.sqrt(N(g.d)))
    p, q = int(mp.nint(p)), int(mp.nint(q))
    assert abs(p+q*mp.sqrt(N(g.d))-u) < 1e-15
    return {'a': (p, q), 'b': Volume(v), 'c': abs(u+v-2*p) < 1e-12}


@verifier('func.images_exact')
def images_exact(g, route):
    if route == 'sequence':
        f = fn(g.f)
        h = bracket(lambda s: mp.diff(f, s), mp.mpf(-50), mp.mpf(50))
        pts = [(i+g.v[0], g.a*g.f.subs(x, i)+g.v[1]) for i in (-1, 0, 3)]
        return {'a': (rat(h), rat(f(h))), 'b': sp.expand(sp.interpolate(pts, x))}
    if route == 'points':
        a, b = g.A
        c1, c2, d = (g.c1 if 'c1' in g else -1), g.c2, g.d
        f = lambda s: b + 5*(s-a)
        X = next(s for s in range(-60, 61) if f(s+c2) == b)
        return {'a': (X, c1*f(X+c2)+d), 'b': (F(a, g.m2), b), 'c': (b, F(1, a))}
    if 'a' not in g:
        w = sp.expand(g.g)
        s = sp.limit(w, x, -sp.oo)
        p = -sp.log(sp.simplify((w-s).subs(x, 0)))
        p = sp.nsimplify(sp.simplify(p))
        assert sp.simplify(sp.exp(x-p)+s-g.g) == 0
        out = {'a': (p, s), 'b': sp.exp(-p)}
        out['c'] = Volume(bracket(fn(g.g), mp.mpf(-60), mp.mpf(60))) if s < 0 else [[(s, sp.oo)]]
        return out
    G = fn(g.g)
    ok = all(abs(G(s) - (N(g.a)*mp.log(s)+mp.log(N(g.b)))) < 1e-20 for s in (mp.mpf('0.4'), mp.mpf(3)))
    return {'a': ok, 'b': True, 'c': Volume(bracket(lambda s: G(s)-mp.log(s), mp.mpf('0.000001'), mp.mpf(50)))}


@verifier('trig.compound_exact')
def compound_exact(g, route):
    if route == 'r_form':
        f, hi = fn(g.f), N(g.hi)
        ex = scan(lambda s: mp.diff(f, s), 0, hi, 800)
        top = max(ex, key=f)
        sg = 1 if f(mp.mpf(0)) > 0 else -1
        al = sg*(mp.pi/2-top)
        return {'a': (Volume(f(top)), Volume(al)), 'b': (Volume(f(top)), Volume(top)), 'c': [scan(lambda s: f(s)-N(g.h), 0, hi, 1200)]}
    if route == 'tan_sum':
        w = (1+sp.I*g.a)*(1+sp.I*g.b)
        w = sp.expand(w)
        v = sp.im(w)/sp.re(w)
        sq = sp.expand((1+sp.I*g.a)**2)
        ang = mp.atan(N(g.a))+mp.atan(N(g.b))
        return {'a': v, 'b': Volume(ang) if 'Hence find' in g._full else True, 'c': sp.re(sq)/(1+g.a**2)}
    f = fn(g.f)
    r = [s for s in scan(f, 0, N(g.hi), 2400) if 1e-9 < s < N(g.hi)-1e-9]
    ok = all(abs(mp.sin(a+b)+mp.sin(a-b)-2*mp.sin(a)*mp.cos(b)) < 1e-20 for a, b in ((mp.mpf('0.3'), mp.mpf('1.1')), (mp.mpf(2), mp.mpf('-0.7'))))
    return {'a': ok, 'b': [r]}
