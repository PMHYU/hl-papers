import itertools
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .i_calculator import N, fn, dot, sub, size, simpson
from .j_exact import rat

x, y, z, n, k, t = sp.symbols('x y z n k t')
F = sp.Rational
quad = mp.quad


def same(f, h, pts=('0.6', '1.3', '2.9')):
    return all(abs(f(s)-h(s)) < mp.mpf('1e-9')*(1+abs(h(s))) for s in map(mp.mpf, pts))


@verifier('calc.integration_study')
def integration_study(g, route):
    f = fn(g.f)
    if route == 'by_parts':
        X = bracket(fn(g.d), mp.mpf('1.01'), mp.mpf(8))
        ok = same(lambda s: mp.diff(f, s), fn(g.d))
        far = quad(lambda u: f(mp.exp(u))*mp.exp(u), [0, 2, 8, 20, 60])
        return {'a': ok, 'b': (X, f(X)), 'c': g.f, 'd': quad(f, [1, 2, N(g.X)]), 'e': rat(far, 400)}
    if route == 'trig_substitution':
        X, c = N(g.X), N(g.c)
        a = lambda s: mp.asin(s/c)
        left = [quad(f, [0, s*c]) for s in (mp.mpf('0.2'), mp.mpf('0.7'))]
        right = [N(g.hc)*quad(lambda u: 1+mp.cos(2*u), [0, a(s*c)]) for s in (mp.mpf('0.2'), mp.mpf('0.7'))]
        return {'a': all(abs(u-v) < 1e-12 for u, v in zip(left, right)), 'b': abs(quad(f, [0, X])-N(g.A)) < 1e-12,
                'c': quad(lambda s: s*f(s), [0, X]), 'd': mp.pi*quad(lambda s: f(s)**2, [0, X])}
    m = N(g.m)
    den = sp.denom(sp.together(g.f))
    r = sorted(rat(v) for v in mp.polyroots([N(c) for c in sp.Poly(sp.expand(den), x).all_coeffs()]))
    pf = 0
    for i, v in enumerate(r):
        e = mp.mpf('1e-9')
        res = (e*f(N(v)+e) + (-e)*f(N(v)-e))/2
        pf += F(int(mp.nint(res)))/(x-v)
        assert abs(res-mp.nint(res)) < 1e-6
    return {'a': pf, 'b': all(mp.diff(f, s) < 0 for s in map(mp.mpf, (0, 1, 4, 20))), 'c': quad(f, [0, m]), 'd': quad(fn(g.h), [0, mp.log(m)])}


@verifier('stat.continuous_study')
def continuous_study(g, route):
    if route == 'two_parts':
        a, b = N(g.a), N(g.b)
        f0 = lambda s: s if s <= a else N(g.ka.subs(k, 1))
        ints = lambda w, lo, hi: quad(lambda s: w(s)*f0(s), [lo] + ([a] if lo < a < hi else []) + [hi])
        one = lambda s: mp.mpf(1)
        kv = 1/ints(one, mp.mpf(0), b)
        cdf = lambda s: kv*ints(one, mp.mpf(0), s)
        p = 1-cdf(a)
        return {'a': abs(kv-N(g.kv)) < 1e-15, 'b': kv*ints(lambda s: s, mp.mpf(0), b), 'c': bracket(lambda s: cdf(s)-mp.mpf(1)/2, mp.mpf('0.01'), b),
                'd': (cdf(N(g.c))-cdf(a))/cdf(N(g.c)), 'e': 1-p*p-(1-p)**2}
    if route == 'cosine':
        f0, hi = fn(g.f.subs(k, 1)), N(g.hi)
        kv = 1/quad(f0, [0, hi])
        half = kv*quad(f0, [0, N(g.h)])
        return {'a': abs(kv-N(g.kv)) < 1e-15, 'b': half, 'c': abs(quad(lambda s: s*fn(g.cs)(s), [0, hi])-N(g.iv)) < 1e-12, 'd': kv*quad(lambda s: s*f0(s), [0, hi]), 'e': bool(half > .5)}
    f0, a = fn(g.f.subs(k, 1)), N(g.a)
    kv = 1/quad(f0, [0, a])
    cdf = lambda s: kv*quad(f0, [0, s])
    E = lambda w: kv*quad(lambda s: w(s)*f0(s), [0, a])
    m = E(lambda s: s)
    Y = sp.lambdify(sp.Symbol('X'), g.Y, 'mpmath')
    my = E(Y)
    p = 1-cdf(N(g.h))
    return {'a': kv, 'b': bracket(lambda s: cdf(s)-mp.mpf(1)/2, mp.mpf('0.001'), a), 'c': (m, E(lambda s: (s-m)**2)), 'd': (my, E(lambda s: (Y(s)-my)**2)),
            'e': sum(mp.fprod(p if b else 1-p for b in o) for o in itertools.product((0, 1), repeat=3) if sum(o) == 2)}


def from_roots(rs, v):
    e = [mp.mpf(1)]
    for r in rs:
        e = [(e[i] if i < len(e) else 0) - (r*e[i-1] if i else 0) for i in range(len(e)+1)]
    q = [rat(mp.re(c), 4000) for c in e]
    L = sp.ilcm(*[c.q for c in q])
    return sum(c*L*v**(len(q)-1-i) for i, c in enumerate(q))


@verifier('alg.polynomial_study')
def polynomial_study(g, route):
    if route == 'roots_in_sequence':
        kv = -g.p.subs(x, g.m)
        r = sorted(rat(mp.re(v)) for v in mp.polyroots([N(c) for c in sp.Poly(g.p+kv, x).all_coeffs()], maxsteps=300, extraprec=200))
        f = fn(g.p+kv)
        e = [N(r[0])-50] + [N(v) for v in r] + [N(r[2])+50]
        reg = [(e[i] if i else -sp.oo, e[i+1] if i < 3 else sp.oo) for i in range(4) if f((e[i]+e[i+1])/2) > 0]
        return {'a': r[1] == g.m and r[1]-r[0] == r[2]-r[1], 'b': kv, 'c': [[r[0], r[2]]], 'd': [reg], 'e': from_roots([1/N(v) for v in r], x)}
    if route == 'complex_quartic':
        r = mp.polyroots([N(c) for c in sp.Poly(g.Q, z).all_coeffs()], maxsteps=300, extraprec=200)
        w = N(g.w)
        assert min(abs(v-w) for v in r) < 1e-12
        cj = min(r, key=lambda v: abs(v-mp.conj(w)))
        o = [v for v in r if abs(v-w) > 1e-9 and abs(v-cj) > 1e-9]
        P = sorted(r, key=lambda v: mp.arg(v-sum(r)/4))
        ar = abs(sum(P[i].real*P[(i+1) % 4].imag-P[(i+1) % 4].real*P[i].imag for i in range(4)))/2
        ex = lambda v: rat(mp.re(v))+sp.I*rat(mp.im(v))
        return {'a': ex(cj), 'b': from_roots([w, cj], z), 'c': [[ex(v) for v in o]], 'd': ar, 'e': from_roots([N(g.c)*v for v in r], z)}
    a, b = mp.polyroots([N(c) for c in sp.Poly(g.p, x).all_coeffs()], extraprec=200)
    S = lambda m: rat(mp.re(a**m+b**m))
    rc = lambda m: g.s*S(m+1)+g['mp']*S(m) == S(m+2)
    return {'a': (rat(mp.re(a+b)), rat(mp.re(a*b))), 'b': S(2) == g.S2, 'c': all(rc(m) for m in range(8)), 'd': S(5), 'e': from_roots([a*a/b, b*b/a], x)}


@verifier('alg.proof_study')
def proof_study(g, route):
    if route == 'sum_with_powers':
        def S(m):
            v, p = 0, 1
            for i in range(1, m+1):
                v, p = v+i*p, p*g.a
            return v
        far, p = mp.mpf(0), mp.mpf(1)
        for i in range(1, 400):
            far, p = far+i*p, p*N(g.b)
        return {'a': S(3), 'b': all(sp.simplify(g.F.subs(n, m)-S(m)) == 0 for m in range(1, 15)), 'c': S(int(g.N)), 'd': True, 'e': far}
    if route == 'divisibility':
        f = lambda m: int(g.f.subs(n, m))
        irr = all(int(g.u)**p != int(g.v)**q for p in range(1, 40) for q in range(1, 40))
        return {'a': (f(0), f(1)), 'b': all(f(m) % g.m == 0 for m in range(40)), 'c': irr}
    f = lambda s: s+N(g.a2)/s
    pts = [mp.mpf(i)/50 for i in range(1, 2000)]
    lo = min(pts, key=f)
    best = min((u+N(g.uv)/u for u in [mp.mpf(i)/8 for i in range(1, 1600)]))
    return {'a': all(f(s) >= N(g.ta)-mp.mpf('1e-20') for s in pts), 'b': lo, 'c': bool(f(mp.mpf(-1)) < N(g.ta)), 'd': all(int(g.b)**m >= 1+int(g.h)*m for m in range(1, 60)), 'e': best}


@verifier('vec.figure_study')
def figure_study(g, route):
    ds = lambda P, Q: sp.sqrt(sum((a-b)**2 for a, b in zip(P, Q)))
    if route == 'triangle':
        A, B, C = g.A, g.B, g.C
        a, b, c = ds(B, C), ds(A, C), ds(A, B)
        cs = sp.nsimplify((b**2+c**2-a**2)/(2*b*c))
        A2 = sp.sqrt(4*b**2*c**2-(b**2+c**2-a**2)**2)/4
        u = sp.symbols('u v w')
        s = sp.solve([sum(p*q for p, q in zip(u, P))-1 for P in (A, B, C)], u, dict=True)[0]
        D = tuple(q+r-p for p, q, r in zip(A, B, C))
        return {'a': cs, 'b': A2, 'c': s[u[0]]*x+s[u[1]]*y+s[u[2]]*z-1, 'd': D, 'e': sp.sqrtdenest(sp.simplify(2*A2/c))}
    if route == 'crossing_lines':
        f1, f2 = F(g.p, g.p+g.s), F(g.c, g.c+g.d)
        Q, P = (1-f2, f2), (f1, 0)
        l, m = sp.symbols('l m')
        s = sp.solve([l*Q[0]-m*P[0], l*Q[1]-(1-m)], [l, m])
        X = (s[l]*Q[0], s[l]*Q[1])
        a = (N(g.la), mp.mpf(0))
        b = (N(g.lb)*mp.cos(N(g.an)*mp.pi/180), N(g.lb)*mp.sin(N(g.an)*mp.pi/180))
        v = [N(X[0])*a[i]+N(X[1])*b[i] for i in (0, 1)]
        return {'a': (*Q, P[0], -1), 'b': X, 'c': s[l]/(1-s[l]), 'd': mp.hypot(*v)}
    Pa, Pb = g.Pa-g.Pad, g.Pb-g.Pbd
    put = lambda p, P: sp.expand(p.subs(dict(zip((x, y, z), P)), simultaneous=True))
    nm = lambda p: [sp.diff(p, v) for v in (x, y, z)]
    a, b = nm(Pa), nm(Pb)
    pts = []
    for v in (0, 1, 2, 3):
        s = sp.solve([Pa.subs(z, v), Pb.subs(z, v)], [x, y], dict=True)
        pts.append((s[0][x], s[0][y], sp.Integer(v)))
    d = tuple(q-p for p, q in zip(pts[0], pts[1]))
    e = sum(p*q for p, q in zip(d, g.B))
    Pc = d[0]*x+d[1]*y+d[2]*z-e
    l = sp.solve(put(Pc, [p+t*q for p, q in zip(g.A, d)]), t)[0]
    cs = abs(sum(p*q for p, q in zip(a, b)))/sp.sqrt(sum(p*p for p in a)*sum(p*p for p in b))
    return {'a': cs, 'b': put(Pa, g.A) == 0 and put(Pb, g.A) == 0, 'c': (pts[0], d), 'd': Pc, 'e': sp.nsimplify(abs(l)*sp.sqrt(sum(q*q for q in d)))}
