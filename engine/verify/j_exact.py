import itertools
import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .i_calculator import N, fn, dot, sub, size

x, y, n, k, a, p, q, u = sp.symbols('x y n k a p q u')
F = sp.Rational
PTS = [F(37, 100), F(-143, 100), F(261, 100), F(311, 70)]


def agree(e1, e2, v):
    for t in PTS:
        assert abs(N(sp.sympify(e1).subs(v, t)) - N(sp.sympify(e2).subs(v, t))) < mp.mpf('1e-15')*(1 + abs(N(sp.sympify(e2).subs(v, t))))
    return True


def multiple(e1, e2, v):
    r = [N(sp.sympify(e1).subs(v, t))/N(sp.sympify(e2).subs(v, t)) for t in PTS]
    assert all(abs(i - r[0]) < mp.mpf('1e-15')*abs(r[0]) for i in r)
    return True


def rat(v, d=60):
    w = sp.nsimplify(sp.Float(str(v), 25), rational=True, tolerance=mp.mpf('1e-15'))
    assert w.q <= d
    return w


@verifier('alg.identities')
def identities(g, route):
    if route == 'squares':
        val = lambda i: g.left.subs(n, i)
        assert all(val(i) % g.m == 0 for i in range(-60, 61))
        hits = [i for i in range(-60, 61) if val(i) == g.v]
        assert len(hits) == 1
        return {'a': agree(g.left, g.right, n), 'b': True, 'c': hits[0]}
    if route == 'fractions':
        f = fn(g.left - g.t)
        cut = sorted(-c for c in poles(g.left))
        edges = [mp.mpf(-400)] + [N(c) for c in cut] + [mp.mpf(400)]
        e = mp.mpf('1e-7')
        out = [z for lo, hi in zip(edges, edges[1:]) for z in fine(f, lo + e, hi - e)]
        assert len(out) == 2
        U = [z for z in scan(fn(g.eu - g.t, u), -8, 8, 3000)]
        assert len(U) == 1
        return {'a': agree(g.left, g.right, x), 'b': [out], 'c': U[0]}
    f = fn(g.f)
    v = low(f)
    assert abs(f(v) - N(g.G)) < 1e-15 and all(f(mp.mpf(i)/7) >= N(g.G) - mp.mpf('1e-20') for i in range(1, 400))
    return {'a': agree(g.left, g.c, x), 'b': True, 'c': v}


def poles(e):
    return {sp.denom(t).subs(x, 0) for t in sp.Add.make_args(e)}


def fine(f, lo, hi):
    m = lo + (hi - lo)*mp.mpf('0.50137')
    out = []
    for A, B in ((lo, m), (hi, m)):
        pts = [A + (B-A)*mp.mpf(10)**(-9 + mp.mpf(9)*i/500) for i in range(501)]
        for s, t in zip(pts, pts[1:]):
            if f(s)*f(t) < 0:
                out.append(bracket(f, s, t))
            elif f(t) == 0 and all(abs(t-o) > 1e-9 for o in out):
                out.append(t)
    return out


def low(f, lo=mp.mpf('0.01'), hi=mp.mpf(60)):
    d = lambda t: mp.diff(f, t)
    return bracket(d, lo, hi)


@verifier('alg.exponents')
def exponents(g, route):
    if route == 'quadratic_form':
        agree(g.quad.subs(y, g.b**x), g.eq, x)
        out = scan(fn(g.eq), -6, 8, 2800)
        assert len(out) == 2
        return {'a': True, 'b': [out]}
    if route == 'letters':
        P, Q = int(g.P), int(g.Q)
        def split(v):
            w = lambda b: mp.log(N(sp.sympify(v).subs(a, b)))
            h = (w(7) - w(2))/(mp.log(7) - mp.log(2))
            rest = w(2) - h*mp.log(2)
            for i in range(-24, 25):
                for j in range(-24, 25):
                    if abs(rest - mp.mpf(i)/6*mp.log(P) - mp.mpf(j)/6*mp.log(Q)) < 1e-18:
                        return F(i, 6)*p + F(j, 6)*q + rat(h)
            raise ValueError('not a product of the two primes')
        base = {P: p, Q: q}[int(g.B)]
        return {'a': split(g.N), 'b': split(g.M), 'c': split(g.K)/base}
    t = [g.t1, g.t2, g.t3]
    f = fn(t[1]**2 - t[0]*t[2], k)
    ks = [v for v in mp.polyroots([N(c) for c in sp.Poly(t[1]**2 - t[0]*t[2], k).all_coeffs()]) if all(N(e.subs(k, v)) > 0 for e in t)]
    assert len(ks) == 1
    T = [N(e.subs(k, ks[0])) for e in t]
    r = T[1]/T[0]
    if 'N' in g:
        tot = mp.fsum(T[0]*r**i for i in range(int(g.N)))
    else:
        assert 'infinity' in g._words['c'] and abs(r) < 1
        tot = mp.fsum(T[0]*r**i for i in range(500))
    return {'a': multiple(t[1]**2 - t[0]*t[2], g.quad, k), 'b': ks[0], 'c': tot}


@verifier('calc.second_derivative')
def second_derivative(g, route):
    if route == 'inflexion':
        second = sp.interpolate([(i, sp.limit((g.f.subs(x, i+u) - 2*g.f.subs(x, i) + g.f.subs(x, i-u))/u**2, u, 0)) for i in range(4)], x)
        z = scan(fn(second), -20, 20, 2000)
        assert len(z) == 2
        s = second.subs(x, (sp.Float(str(z[0])) + sp.Float(str(z[1])))/2)
        assert (s < 0) == ('concave-down' in g._words['c'])
        return {'a': second, 'b': [z], 'c': tuple(z)}
    if route == 'powers':
        s = sp.Symbol('s', positive=True)
        G = sp.expand(sp.simplify(g.f.subs(x, s**2)))
        terms = [t.as_coeff_exponent(s) for t in sp.Add.make_args(G)]
        A = sum(c*x**(e/2) for c, e in terms)
        ds = sp.expand(sp.diff(G, s)/(2*s))
        dA = sum(c*x**(e/2) for c, e in (t.as_coeff_exponent(s) for t in sp.Add.make_args(ds)))
        return {'a': A, 'b': dA, 'c': mp.diff(fn(g.f), N(g.X)), 'd': g.f}
    x0, y0 = g.P
    t = sp.Symbol('t')
    f = sp.expand(y0 + sp.integrate(sp.expand((x-t)*g.f2.subs(x, t)), (t, x0, x)))
    s = g.f2.subs(x, x0)
    assert s != 0
    return {'a': True, 'b': f}


@verifier('stat.chance_exact')
def chance_exact(g, route):
    if route == 'counters':
        w = int(g.w)
        def both(m):
            return F(m*(m-1), (m+w)*(m+w-1))
        hit = [m for m in range(2, 200) if both(m) == g.p]
        assert len(hit) == 1
        m = hit[0]
        assert g.quad.subs(n, m) == 0
        multiple(g.quad, n*(n-1) - g.p*(n+w)*(n+w-1), n)
        box = [1]*m + [0]*w
        pairs = [(i, j) for a_, i in enumerate(box) for b_, j in enumerate(box) if a_ != b_]
        one = [c for c in pairs if sum(c)]
        return {'a': True, 'b': m, 'c': F(sum(1 for c in one if sum(c) == 2), len(one))}
    if route == 'two_dice':
        s = int(g.s)
        t = g._text
        score = (lambda i, j: i+j) if 'sum' in t else (lambda i, j: i*j) if 'product' in t else (lambda i, j: abs(i-j)) if 'difference' in t else (lambda i, j: max(i, j))
        al = list(itertools.product(range(int(g.one), s+1), repeat=2))
        hi = [c for c in al if score(*c) >= g.v2]
        return {'a': F(sum(score(*c) == g.v1 for c in al), len(al)), 'b': F(len(hi), len(al)), 'c': F(sum(i == j for i, j in hi), len(hi)), 'd': True}
    pr = sp.solve(g.a*p + g.b*(1-p) - g.c, p)[0]
    days = 100000*pr.q*g.a.q*g.b.q
    first, second = days*pr, days*(1-pr)
    hit = first*g.a + second*g.b
    assert hit/days == g.c
    return {'a': first/days, 'b': first*g.a/hit, 'c': 1 - (hit/days)**2 - (1 - hit/days)**2}


@verifier('trig.triangles_exact')
def triangles_exact(g, route):
    if route == 'cosine_rule':
        A = mp.radians(N(g.A)) if 'A' in g else mp.acos(N(g.cA))
        B, C = (N(g.c), mp.mpf(0)), (N(g.b)*mp.cos(A), N(g.b)*mp.sin(A))
        bc = mp.hypot(B[0]-C[0], B[1]-C[1])
        ar = abs(B[0]*C[1] - B[1]*C[0])/2
        return {'a': bc, 'b': ar, 'c': 2*ar/(N(g.c)*bc)}
    if route == 'sector':
        t = N(g.t)
        r = bracket(lambda s: (s*s*t/2 if 'ar' in g else s*t) - N(g.ar if 'ar' in g else g.arc), mp.mpf('0.1'), mp.mpf(100))
        area = mp.quad(lambda w: r*r/2, [0, t])
        A, B = (r, 0), (r*mp.cos(t), r*mp.sin(t))
        tri = abs(A[0]*B[1] - A[1]*B[0])/2
        return {'a': r, 'b': 2*r + r*t if 'perimeter' in g._words['b'] else area, 'c': area - tri}
    h = sp.Symbol('h')
    ta, tb = [mp.tan(mp.radians(N(v))) for v in (g.a, g.b)]
    same = 'same side' in g._text
    assert same or 'opposite sides' in g._text
    D = lambda s: (s/ta - s/tb if same else s/ta + s/tb) - N(g.d)
    v = bracket(D, mp.mpf('0.01'), mp.mpf(1000))
    return {'a': [h/sp.tan(g.a*sp.pi/180), h/sp.tan(g.b*sp.pi/180)], 'b': v, 'c': mp.hypot(v, v/tb)}


@verifier('vec.products_exact')
def products_exact(g, route):
    if route == 'perpendicular':
        d = sp.expand(dot(g.a, g.b))
        ks = [i for i in range(-80, 81) if d.subs(k, i) == 0]
        assert len(ks) == 2
        A, B = [[sp.sympify(c).subs(k, g.k1) for c in v] for v in (g.a, g.b)]
        la, lb, lc = size(A), size(B), size(sub(A, B))
        return {'a': [ks], 'b': (la**2 + lb**2 - lc**2)/(2*la*lb)}
    if route == 'magnitudes':
        A, B = (N(g.p), mp.mpf(0)), (N(g.s)*mp.cos(N(g.th)), N(g.s)*mp.sin(N(g.th)))
        sg = re.search(r'boldsymbol\{a\}([+-])', g._asked['b']).group(1)
        m, w = N(g.get('m', 1)), N(g.get('w', 1))*(1 if sg == '+' else -1)
        lam = bracket(lambda s: sum((i + s*j)*j for i, j in zip(A, B)), mp.mpf(-50), mp.mpf(50))
        return {'a': sum(i*j for i, j in zip(A, B)), 'b': mp.hypot(*[m*i + w*j for i, j in zip(A, B)]), 'c': lam}
    AB, AC = sub(g.B, g.A), sub(g.C, g.A)
    for t in PTS:
        U, V, W = AB, [sp.sympify(c).subs(k, t) for c in AC], [sp.sympify(c).subs(k, t) for c in g.W]
        assert sp.expand(dot(U, W)) == 0 and sp.expand(dot(V, W)) == 0
        assert sp.Matrix([U, V, W]).det() == dot(W, W)
    def heron(t):
        C = [sp.sympify(c).subs(k, t) for c in g.C]
        a2, b2, c2 = [dot(v, v) for v in (sub(g.B, C), sub(g.A, C), AB)]
        return 2*(a2*b2 + b2*c2 + c2*a2) - a2**2 - b2**2 - c2**2
    ks = [i for i in range(-60, 61) if heron(i) == 16*g.area**2]
    assert len(ks) == 2
    return {'a': True, 'b': [ks]}
