import itertools
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

X = x, y, z = sp.symbols('x y z')
k, Y = sp.symbols('k y')
N = lambda v: mp.mpmathify(sp.N(v, 30))


def solve3(rows, rhs):
    det = lambda m: m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])
    D = det(rows)
    return D, None if D == 0 else tuple(sp.Rational(det([[rhs[i] if j == c else rows[i][j] for j in range(3)] for i in range(3)]), D) for c in range(3))


dot = lambda a, b: sum(p*q for p, q in zip(a, b))
sub = lambda a, b: tuple(p-q for p, q in zip(a, b))
along = lambda p, d, s: tuple(a + s*b for a, b in zip(p, d))
coef = lambda e: tuple(sp.expand(e).coeff(v) for v in X)


def normal_to(u, v):
    for i in range(3):
        a, b = [j for j in range(3) if j != i]
        d = u[a]*v[b] - u[b]*v[a]
        if d != 0:
            wa, wb = sp.Rational(-u[i]*v[b] + u[b]*v[i], d), sp.Rational(-u[a]*v[i] + u[i]*v[a], d)
            w = [0, 0, 0]
            w[i], w[a], w[b] = sp.Integer(1), wa, wb
            size2 = dot(u, u)*dot(v, v) - dot(u, v)**2
            s = sp.sqrt(sp.Rational(size2, dot(w, w)))
            w = [s*c for c in w]
            trip = sp.Matrix([u, v, w]).det()
            return tuple(c if trip > 0 else -c for c in w)
    raise ValueError('parallel')


@verifier('vec.lines_planes')
def lines_planes(g, route):
    if route == 'reflection':
        A, B, C, D = g.A, g.B, g.C, g.D
        u, v = sub(B, A), sub(C, A)
        w = normal_to(u, v)
        a, b, c = [mp.sqrt(N(dot(s, s))) for s in (u, v, sub(C, B))]
        p = (a+b+c)/2
        area = mp.sqrt(p*(p-a)*(p-b)*(p-c))
        plane = dot(w, X) - dot(w, A)
        q = sub(D, A)
        det = dot(u, u)*dot(v, v) - dot(u, v)**2
        s = sp.Rational(dot(q, u)*dot(v, v) - dot(q, v)*dot(u, v), det)
        t = sp.Rational(dot(q, v)*dot(u, u) - dot(q, u)*dot(u, v), det)
        F = along(along(A, u, s), v, t)
        vol = abs(sp.Matrix([u, v, q]).det())/6
        return {'a': w, 'b': area, 'c': plane, 'd(i)': (D, w), 'd(ii)': F, 'e': tuple(2*f-d for f, d in zip(F, D)), 'f': vol}
    if route == 'three_planes':
        n1, n3, d = coef(g.n1), coef(g.n3), g.d
        lam = sp.Rational(g.d1 - dot(n1, g.A), dot(n1, d))
        P = along(g.A, d, lam)
        c = sp.Rational(dot(n1, d), dot(n1, n1))
        proj = sub(d, tuple(c*v for v in n1))
        ang = mp.atan2(mp.sqrt(N(dot(sub(d, proj), sub(d, proj)))), mp.sqrt(N(dot(proj, proj))))
        w = normal_to(n1, d)
        p2 = dot(w, X) - dot(w, g.A)
        D, _ = solve3([n1, w, n3], [0, 0, 0])
        kv = dot(n3, P)
        far = along(P, normal_to(n1, w), 1)
        return {'a': P, 'b': ang, 'c': p2, 'd(i)': sp.simplify(D) == 0, 'd(ii)': kv if sp.simplify(dot(n3, far) - kv) == 0 else sp.nan}
    A, B, d1, d2 = g.A, g.B, g.d1, g.d2
    w = normal_to(d1, d2)
    skew = sp.simplify(dot(sub(B, A), w)) != 0
    s, t = sp.symbols('s t')
    e = sum((B[i] + t*d2[i] - A[i] - s*d1[i])**2 for i in range(3))
    m = sp.solve([sp.diff(e, s), sp.diff(e, t)], [s, t], dict=True)[0]
    return {'a': bool(skew), 'b': ((0, 0, 0), w), 'c': [along(A, d1, m[s]), along(B, d2, m[t])], 'd': sp.sqrt(e.subs(m))}


@verifier('func.rational')
def rational(g, route):
    f = sp.lambdify(x, g.f, 'mpmath')
    df = lambda t: (f(t+H) - f(t-H))/(2*H) - (f(t+2*H) - 2*f(t+H) + 2*f(t-H) - f(t-2*H))/(12*H)
    H = mp.mpf('1e-6')
    big = mp.mpf(10)**9
    def turning(lo, hi):
        out = [t for t in scan(df, lo, hi, 480)]
        return [mp.findroot(lambda s: mp.diff(f, s), t) for t in out]
    if route == 'two_vertical':
        a, b = N(g.a), N(g.b)
        e = mp.mpf('1e-7')
        assert all(abs(f(p+e)) > 1e4 for p in (a, b)) and abs(f(big)) < 1e-6
        cuts = [(a-30, a-mp.mpf('.02')), (a+mp.mpf('.02'), b-mp.mpf('.02')), (b+mp.mpf('.02'), b+30)]
        tp = sorted(t for c in cuts for t in turning(*c))
        zero = [t for c in cuts for t in scan(f, *c, 400)]
        assert len(tp) == 2 and len(zero) == 1
        p, w = N(g.p), N(g.w)
        assert all(f(p + (w-p)*i/20) > 0 for i in range(21))
        return {'a': [[a, b], mp.mpf(0)], 'b': [(zero[0], 0), (0, f(mp.mpf(0)))], 'c': [(t, f(t)) for t in tp], 'd': True,
                'e': g.f, 'f': mp.quad(f, mp.linspace(p, w, 5))}
    if route == 'oblique':
        a = N(g.a)
        slope = (f(2*big) - f(big))/big
        cpt = f(big) - big*mp.nint(slope)
        assert abs(slope - 1) < 1e-8 and abs(cpt - mp.nint(cpt)) < 1e-6
        line = x + int(mp.nint(cpt))
        L = turning(a-15, a-mp.mpf('.02'))
        Rr = turning(a+mp.mpf('.02'), a+15)
        assert len(L) == len(Rr) == 1 and mp.diff(f, L[0], 2) < 0 < mp.diff(f, Rr[0], 2)
        fo = sp.lambdify(x, g.form, 'mpmath')
        lo, hi = N(g.lo), N(g.hi)
        return {'a': all(abs(f(t) - fo(t)) < 1e-15 for t in (a+1, a+mp.mpf('2.7'), a-3, a-mp.mpf('.4'))), 'b': [a, line], 'c': [(L[0], f(L[0])), (Rr[0], f(Rr[0]))],
                'd': True, 'e': (f(L[0]), f(Rr[0])), 'f': mp.quad(lambda t: abs(f(t) - t - int(mp.nint(cpt))), mp.linspace(lo, hi, 5))}
    den = sp.lambdify(x, sp.denom(sp.together(g.f)), 'mpmath')
    assert not scan(den, -60, 60, 600)
    tp = turning(mp.mpf(-40), mp.mpf(40))
    assert len(tp) == 2
    hi, lo = sorted(tp, key=f, reverse=True)
    q = sp.lambdify(Y, g.ineq, 'mpmath')
    inside = abs(q(f(hi))) < 1e-12 and abs(q(f(lo))) < 1e-12 and q((f(hi)+f(lo))/2) < 0
    a, b = N(g.lo), N(g.hi)
    assert all(f(a + (b-a)*i/20) > 0 for i in range(21))
    return {'a': True, 'b': bool(inside), 'c': (f(lo), f(hi)), 'd': [(hi, f(hi)), (lo, f(lo))], 'e': mp.quad(f, mp.linspace(a, b, 5))}
