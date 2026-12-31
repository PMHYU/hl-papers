import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

x, k, t = sp.symbols('x k t')
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e, v=x: sp.lambdify(v, e, 'mpmath')
rat = lambda v: sp.nsimplify(sp.Float(str(v), 22), rational=True, tolerance=1e-14)


class Undoes:
    def __init__(self, f, ks=(None,), pts=(0.31, 1.73, 2.9, 7.7, 11.3), ok=lambda v: True):
        self.f, self.ks, self.pts, self.ok = f, ks, pts, ok

    def agrees_with(self, e):
        n = 0
        for kv in self.ks:
            for p in self.pts:
                s = {k: sp.Rational(str(kv))} if kv is not None else {}
                y = sp.N(e.subs(s).subs(x, sp.Rational(str(p))), 25)
                if not y.is_real or y.has(sp.zoo, sp.nan):
                    continue
                if abs(sp.N(self.f.subs(s).subs(x, y), 25) - p) > 1e-12 or not self.ok(y):
                    return False
                n += 1
        return n >= 3


def where(cond, lo=-60, hi=60, crit=()):
    c = sorted(crit, key=float)
    pts = [-sp.oo] + c + [sp.oo]
    out = []
    for a, b in zip(pts, pts[1:]):
        m = (float(b) - 1.234) if a == -sp.oo else (float(a) + 1.234) if b == sp.oo else (float(a) + float(b))/2
        if cond(mp.mpf(m)):
            if out and out[-1][1] == a and cond(N(a)):
                out[-1] = (out[-1][0], b)
            else:
                out.append((a, b))
    return out


@verifier('func.inverses')
def inverses(g, route):
    if route == 'composite':
        h = fn(g.f.subs(x, g.g))
        num, den = sp.fraction(sp.together(g.f.subs(x, g.g) - g.K))
        s = [v for v in mp.polyroots([N(c) for c in sp.Poly(num, x).all_coeffs()])]
        assert len(s) == 1 and abs(h(s[0]) - N(g.K)) < 1e-18
        return {'a': Undoes(g.f), 'b': s[0]}
    if route == 'self_inverse':
        a = sp.solve(sp.numer(sp.together(g.f.subs(x, g.f) - x)).subs(x, 7), k)
        a = [v for v in a if sp.simplify(g.f.subs(x, g.f).subs(k, v) - x) == 0]
        assert len(a) == 1
        f = fn(sp.numer(sp.together(g.f.subs(k, a[0]) - x)))
        p = mp.polyroots([N(c) for c in sp.Poly(sp.numer(sp.together(g.f.subs(k, a[0]) - x)), x).all_coeffs()], maxsteps=200, extraprec=100)
        return {'a': Undoes(g.f, ks=(0.77, 2.31)), 'b': a[0], 'c': [[mp.re(v) for v in p]]}
    f = fn(g.f)
    v = bracket(lambda u: mp.diff(f, u), mp.mpf('-40.3'), mp.mpf('41.7'))
    right = 'least' in g._words['a']
    m = f(v)
    return {'a': v, 'b': Undoes(g.f, pts=[float(m) + d for d in (.4, 1.3, 2.9, 7.1)], ok=lambda y: (y >= v - 1e-9) if right else (y <= v + 1e-9)), 'c': [(rat(m), sp.oo)] and [[(rat(m), sp.oo)]]}


@verifier('func.transformations')
def transformations(g, route):
    if route == 'combined':
        T = g._text
        h, v = g.vec
        def point(p):
            a, b = p
            if 'vertical stretch' in T: b = b*g.s
            elif 'horizontal stretch' in T: a = a*g.s
            else:
                assert 'reflection in the $x$-axis' in T or 'reflection' in T
                b = -b
            return a + h, b + v
        class Image:
            def agrees_with(self, e):
                ps = [point((sp.Rational(str(u)), g.f.subs(x, sp.Rational(str(u))))) for u in (.41, 1.3, 2.2, 3.7)]
                return all(abs(sp.N(e.subs(x, a) - b, 20)) < 1e-12 for a, b in ps)
        assert sp.simplify(g.f.subs(x, g.X0) - g.Y0) == 0
        return {'a': Image(), 'b': point((g.X0, g.Y0))}
    if route == 'modulus_graph':
        f = fn(sp.Abs(g.f))
        raw = fn(g.f)
        v = bracket(lambda u: mp.diff(raw, u), mp.mpf('-30.3'), mp.mpf('31.7'))
        top = f(v)
        cnt = lambda c: len(scan(lambda u: f(u) - c, -40, 41, 1311))
        assert cnt(top/2) == 4 and cnt(top*1.1) == 2
        return {'a': abs(raw(v)) == top and top > 0, 'b': (0, top), 'c': [scan(lambda u: f(u) - N(g.d), -40, 41, 1311)]}
    d = fn(sp.Abs(g.u) - g.v)
    s = [rat(u) for u in scan(d, -50, 50, 1511)]
    return {'a': fn(g.v)(N(sp.solve(g.u, x)[0])) > 0, 'b': [s], 'c': [where(lambda u: d(u) > 0, crit=s)]}


@verifier('func.quadratics')
def quadratics(g, route):
    y = sp.Symbol('y')
    if route == 'tangent_line':
        f = fn(g.f)
        gap = lambda m: (lambda u: f(u) - m*u - N(g.d))
        def best(m):
            w = bracket(lambda u: mp.diff(gap(m), u), mp.mpf('-90.3'), mp.mpf('91.7'))
            return gap(m)(w), w
        ms = scan(lambda m: best(m)[0], -60, 60, 241)
        w = best(ms[1])[1]
        return {'a': [ms], 'b': (w, f(w))}
    if route == 'discriminant':
        c = sp.Poly(g.e, x).all_coeffs()
        fs = [fn(u, k) if sp.sympify(u).free_symbols else (lambda K, u=u: N(u)) for u in c]
        gap = lambda K: fs[2](K) - fs[1](K)**2/(4*fs[0](K))
        s = [rat(u) for u in scan(gap, -60, 60, 2411)]
        two = 'two distinct' in g._words['a']
        reg = where((lambda K: gap(K) < 0) if two else (lambda K: gap(K) > 0), crit=s)
        return {'a': [reg] if two else reg[0]}
    if route == 'vertex_form':
        a, b, c = sp.symbols('a b c')
        s = sp.solve([a*g.h**2+b*g.h+c-g.v, 2*a*g.h+b, a*g.X**2+b*g.X+c-g.Y], [a, b, c])
        f = s[a]*x**2 + s[b]*x + s[c]
        return {'a': f, 'b': [scan(fn(f), -60, 60, 1511)]}
    A, B = (g.a1, g.a2), (g.b1, g.b2)
    e = sp.expand((x-A[0])**2 + (y-A[1])**2 - (x-B[0])**2 - (y-B[1])**2)
    X, Y = sp.solve(e.subs(y, 0), x)[0], sp.solve(e.subs(x, 0), y)[0]
    return {'a': e, 'b': abs(X*Y)/2}


@verifier('func.inequalities')
def inequalities(g, route):
    if route == 'modulus':
        d = fn(sp.Abs(g.u) - sp.Abs(g.v))
        s = [rat(u) for u in scan(d, -70, 70, 2111)]
        strict = '<' in g._words['a'].replace('&lt;', '<')
        return {'a': [where((lambda u: d(u) < 0) if strict else (lambda u: d(u) >= 0), crit=s)]}
    if route == 'cubic':
        f = fn(g.p)
        s = [rat(u) for u in scan(f, -30, 30, 1511)]
        up = '>' in g._words['c'].replace('&gt;', '>')
        return {'a': abs(f(-N(g.w))) < 1e-18, 'b': len(s) == 3, 'c': [where((lambda u: f(u) > 0) if up else (lambda u: f(u) < 0), crit=s)]}
    f = fn(g.nu/g.de - g.K)
    s = [rat(u) for u in scan(f, mp.mpf('-90.013'), mp.mpf('91.017'), 2711)] + sp.solve(g.de, x)
    return {'a': [where(lambda u: f(u) > 0, crit=s)]}


@verifier('func.symmetry')
def symmetry(g, route):
    if route == 'odd_integral':
        f = fn(g.f)
        odd = all(abs(f(u) + f(-u)) < 1e-20 for u in map(mp.mpf, ('.31', '.77', '1.9', '2.6')))
        Q = lambda h: mp.quad(h, mp.linspace(N(g.lo), N(g.hi), 13))
        return {'a': odd, 'b': mp.chop(Q(f), 1e-15), 'c': Q(fn(g.f + g.e))}
    if route == 'find_parameter':
        z = [v for v in sp.solve(g.f.subs(x, 1) + g.f.subs(x, -1), k) if sp.expand((g.f + g.f.subs(x, -x)).subs(k, v)) == 0]
        assert len(z) == 1
        return {'a': z[0], 'b': [scan(fn(g.f.subs(k, z[0])), -9, 9, 1811)]}
    s = 1 if 'odd' in g._words['a'] else -1
    v = sp.solve(g.f.subs(x, 1) + s*g.f.subs(x, -1), k)
    assert len(v) == 1
    f = fn(g.f.subs(k, v[0]))
    assert all(abs(f(u) + s*f(-u)) < 1e-18 for u in map(mp.mpf, ('.31', '.77', '1.9')))
    return {'a': v[0], 'b': [scan(lambda u: f(u) - N(g.M), -6, 6, 1511)]}


@verifier('func.models')
def models(g, route):
    if route == 'cooling':
        a = N(g.T0) - N(g.A)
        T = lambda u, K: N(g.A) + a*mp.exp(-K*u)
        K = bracket(lambda K: T(N(g.t1), K) - N(g.T1), mp.mpf('1e-6'), mp.mpf(3))
        return {'a': a, 'b': K, 'c': bracket(lambda u: T(u, K) - N(g.T2), mp.mpf(0), mp.mpf(3000)), 'd': T(mp.mpf(10)**5, K)}
    if route == 'half_life':
        K = bracket(lambda K: mp.exp(-K*N(g.H)) - mp.mpf('.5'), mp.mpf('1e-7'), mp.mpf(3))
        M = lambda u: N(g.M0)*mp.mpf(2)**(-u/N(g.H))
        return {'a': K, 'b': M(N(g.t1)), 'c': bracket(lambda u: M(u) - N(g.pc)*N(g.M0)/100, mp.mpf(0), 30*N(g.H))}
    P = lambda u: N(g.a1)*mp.exp(N(g.k1)*u)
    Q = lambda u: N(g.a2)*mp.exp(-N(g.k2)*u)
    return {'a': P(N(g.t0)), 'b': bracket(lambda u: P(u) - Q(u), mp.mpf(0), mp.mpf(200)), 'c': mp.diff(Q, N(g.t0))}


@verifier('func.graphs')
def graphs(g, route):
    f = fn(g.f)
    if route == 'features':
        z = scan(f, -12, 40, 1411)
        d = scan(lambda u: mp.diff(f, u), mp.mpf('-12.013'), 40, 1411)
        assert len(d) == 2 and f(d[0]) < 0 < f(d[1])
        for c, n in ((f(d[1])*mp.mpf('.5'), 3), (f(d[1])*mp.mpf('1.02'), 1)):
            assert len(scan(lambda u: f(u) - c, -25, 60, 1700)) == n
        return {'a': [z], 'b': (d[0], f(d[0])), 'c': (0, f(d[1]))}
    if route == 'intersections':
        h = g.g
        G = fn(h)
        lo, hi = (-mp.pi, mp.pi) if g.f.has(sp.cos) else (mp.mpf('-2.98') if g.f.has(sp.log) else -14, 14)
        z = scan(lambda u: f(u) - G(u), lo, hi, 1311)
        assert len(z) == 2
        return {'a': [z], 'b': abs(mp.quad(lambda u: f(u) - G(u), mp.linspace(z[0], z[1], 9)))}
    lo, hi = N(g.lo), N(g.hi)
    d = [u for u in scan(lambda u: mp.diff(f, u), lo, hi, 1411) if lo + 1e-6 < u < hi - 1e-6]
    pts = [lo + (hi-lo)*i/3000 for i in range(3001)] + d
    v = [f(u) for u in pts]
    if 'local' in g._words['a']:
        assert len(d) == 1
    return {'a': d[0], 'b': (min(v), max(v)), 'c': len(scan(f, lo, hi, 1411))}
