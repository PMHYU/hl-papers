import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .e_calculus import near, quad, rat
from .e_geometry import least, between, SlopeIn

t, th, n = sp.symbols('t theta n')
N = lambda v: mp.mpmathify(sp.N(sp.Rational(v) if isinstance(v, str) else v, 30))
fn = lambda e, v: sp.lambdify(v, e, 'mpmath')
rad, deg = mp.radians, mp.degrees
sub = lambda a, b: tuple(u - v for u, v in zip(a, b))
size = lambda a: mp.sqrt(sum(u*u for u in a))
angle = lambda p, q, r: between(sub(p, q), sub(r, q))
go = lambda o, l, b: (o[0] + l*mp.sin(rad(b)), o[1] + l*mp.cos(rad(b)))
bearing = lambda p, q: deg(mp.atan2(q[0] - p[0], q[1] - p[1])) % 360
shoelace = lambda P: abs(sum(p[0]*q[1] - q[0]*p[1] for p, q in zip(P, P[1:] + P[:1])))/2


def hull(a, b, d):
    k = bracket(lambda u: b + d*mp.cos(u) - a, mp.mpf(0), mp.pi)
    big = lambda u: b + d*mp.cos(u)
    L = 2*(quad(big, 0, k, 3) + a*(mp.pi - k))
    A = quad(lambda u: big(u)**2 - (d*mp.sin(u))**2, 0, k, 3) + a*a*(mp.pi - k)
    return k, L, A


@verifier('geom.circle_study')
def circle_study(g, route):
    if route == 'two_circles':
        a, b, d = N(g.a), N(g.b), N(g.d)
        X = bracket(lambda u: (a*a - u*u) - (b*b - (d-u)**2), mp.mpf('-.01')*a, a)
        Y = mp.sqrt(a*a - X*X)
        assert 0 < X < d
        P = (X, Y)
        area = 2*quad(lambda v: mp.sqrt(a*a - v*v) + mp.sqrt(b*b - v*v) - d, 0, Y, 4)
        arc = lambda r: 2*quad(lambda v: r/mp.sqrt(r*r - v*v), 0, Y, 5)
        return {'a': rad(angle(P, (0, 0), (d, 0))), 'b': rad(angle(P, (d, 0), (0, 0))), 'c': 2*Y, 'd': area, 'e': arc(a) + arc(b), 'f': 100 - 100*area/(mp.pi*b*b)}
    if route == 'cone':
        L = N(g.L)
        base = lambda s: L*s/(2*mp.pi)
        tall = lambda s: mp.sqrt(L*L - base(s)**2)
        fill = lambda s, u: u/6*sum(k*mp.pi*(base(s)*z/tall(s))**2 for k, z in ((4, u/2), (1, u)))
        vol = lambda s: fill(s, tall(s))
        pr, pv = fn(g.r, th), fn(g.V, th)
        pts = [mp.mpf(s) for s in ('.7', '2.3', '4.4', '5.9')]
        m = least(lambda s: -vol(s), mp.mpf('.01'), mp.mpf('6.28'))
        T = m[0]
        z = [bracket(lambda s: vol(s) - N(g.v0), *e) for e in ((mp.mpf('.001'), T), (T, mp.mpf('6.2831')))]
        part = {'occupies half': 2, 'one quarter': 4, 'three quarters': mp.mpf(4)/3, 'one third': 3}
        w = [v for k, v in part.items() if k in g._words['f']]
        assert len(w) == 1
        H = tall(T)
        dep = bracket(lambda u: fill(T, u) - vol(T)/w[0], H*mp.mpf('.01'), H)
        return {'a': all(near(base(s), pr(s)) for s in pts), 'b': all(near(vol(s), pv(s)) for s in pts), 'c': [T, vol(T)], 'd': deg(mp.atan2(H, base(T))), 'e': [z], 'f': dep}
    a, b, d = N(g.a), N(g.b), N(g.d)
    k, L, A = hull(a, b, d)
    P, Q = (a*mp.cos(k), a*mp.sin(k)), (d + b*mp.cos(k), b*mp.sin(k))
    turns = rat(N(g.rv)*a/b) if (g.rv*g.a) % g.b == 0 else N(g.rv)*a/b
    return {'a': size(sub(P, Q)), 'b': rad(angle(P, (0, 0), (d, 0))), 'c': L, 'd': A, 'e': turns, 'f': bracket(lambda s: hull(a, b, s)[1] - N(g.N2), d, d + 40)}


@verifier('geom.survey_study')
def survey_study(g, route):
    if route == 'ship':
        A = (mp.mpf(0), mp.mpf(0))
        B = go(A, N(g.d1), N(g.b1))
        C = go(B, N(g.d2), N(g.b2))
        L, v = N(g.d2), N(g.v)
        off = lambda s: size(go(B, s, N(g.b2)))
        near_ = least(off, 0, L)
        z = scan(lambda s: off(s) - N(g.rg), 0, L, 500)
        assert len(z) == 2
        return {'a': near(angle(A, B, C), N(g.an)), 'b': size(C), 'c': bearing(A, C), 'd': near_[1], 'e': (z[1] - z[0])/v, 'f': size(C)/(L/v)}
    if route == 'plot':
        A = (mp.mpf(0), mp.mpf(0))
        B, D = (N(g.a), mp.mpf(0)), (N(g.b)*mp.cos(rad(N(g.A))), N(g.b)*mp.sin(rad(N(g.A))))
        w = mp.atan2(B[1] - D[1], B[0] - D[0])
        ray = lambda s: (D[0] + s*mp.cos(w + rad(N(g.D))), D[1] + s*mp.sin(w + rad(N(g.D))))
        assert size(sub(ray(1), A)) > size(sub((D[0] + mp.cos(w - rad(N(g.D))), D[1] + mp.sin(w - rad(N(g.D)))), A))
        z = scan(lambda s: size(sub(ray(s), B)) - N(g.c), 0, 300, 900)
        assert len(z) == 2
        ang = [angle(B, ray(s), D) for s in z]
        obtuse = 'obtuse' in g._words['d']
        C = ray(z[0] if (ang[0] > 90) == obtuse else z[1])
        return {'a': size(sub(B, D)), 'b': angle(A, D, B), 'c': [ang], 'd': shoelace([A, B, C, D]), 'e': N(g.cost)*sum(size(sub(p, q)) for p, q in ((A, B), (B, C), (C, D), (D, A)))}
    T = (mp.mpf(0), mp.mpf(0))
    al, be = rad(N(g.al)), rad(N(g.be))
    P_ = lambda h: go(T, h*mp.tan(mp.pi/2 - al), 180)
    Q_ = lambda h: go(T, h*mp.tan(mp.pi/2 - be), N(g.b))
    H = bracket(lambda h: size(sub(P_(h), Q_(h))) - N(g.d), mp.mpf('.5'), mp.mpf(900))
    P, Q = P_(H), Q_(H)
    walk = lambda s: size((P[0] + s*(Q[0]-P[0]), P[1] + s*(Q[1]-P[1])))
    m = least(walk, 0, 1)
    assert 0 < m[0] < 1
    mast = bracket(lambda s: deg(mp.atan2(H + s, size(P))) - N(g.e2), mp.mpf(0), mp.mpf(400))
    return {'a': True, 'b': H, 'c': angle(T, P, Q), 'd': bearing(Q, P), 'e': deg(mp.atan2(H, m[1])), 'f': mast}


def whole(v):
    assert abs(v - mp.nint(v)) < 1e-6, v
    return sp.Integer(int(mp.nint(v)))


@verifier('trig.periodic_study')
def periodic_study(g, route):
    if route == 'wheel':
        D, lo, T = N(g.D), N(g.lo), N(g.T)
        h = lambda s: lo + D/2 + D/2*mp.sin(2*mp.pi*s/T - mp.pi/2)
        z = scan(lambda s: h(s) - N(g.c), 0, T, 400)
        assert len(z) == 2 and h(T/2) > N(g.c)
        s = N(g.s)
        assert g.s == g.s2
        gap = lambda u: h(u) - h(u - s)
        lev = [u for u in scan(gap, s, s + T, 403) if u > s + mp.mpf('1e-9')]
        return {'a': [rat(h(0) - (lo + D/2)), 2*mp.pi/T, rat((h(0) + h(T/2))/2)], 'b': h(N(g.t1)), 'c': mp.diff(h, N(g.t1)), 'd': z[1] - z[0], 'e': rat(mp.mpf(mp.nstr(lev[0], 15))),
                'f': -least(lambda u: -abs(gap(u)), s, s + T)[1]}
    if route == 'seasons':
        hi, lo = N(g.hi), N(g.lo)
        f = lambda s: lo + (hi - lo)*(1 + mp.sin(2*mp.pi*(s - N(g.s0))/365))/2
        z = scan(lambda s: f(s) - N(g.c), 0, 365, 500)
        assert len(z) == 2 and f((z[0]+z[1])/2) > N(g.c)
        up = least(lambda s: -mp.diff(f, s), 0, 365, 150)
        assert g.e3 == g.e2 - g.e1
        return {'a': [rat((f(least(lambda s: -f(s), 0, 365)[0]) - lo)/2), rat((hi + lo)/2)], 'b': least(lambda s: -f(s), 0, 365)[0], 'c': f(N(g.t1)), 'd': z[1] - z[0], 'e': [-up[1], whole(up[0])],
                'f': quad(f, N(g.e1), N(g.e2), 3)/N(g.e3)}
    f = fn(g.F, t)
    m = least(lambda s: -f(s), 0, 6)
    d = [u for u in scan(lambda s: mp.diff(f, s), mp.mpf('.01'), 12, 300)]
    assert len(d) == 2 and f(d[0]) > f(d[1])
    z = scan(lambda s: f(s) - N(g.K), 0, 36, 1100)
    assert z and f(36) > N(g.K)
    k = 100 if 'hundred' in g._text else 1
    return {'a': f(N(g.t0)), 'b': SlopeIn(f, t, ('.7', '3.1', '8.9')), 'c': [-m[1], m[0]], 'd': (d[0], d[1]), 'e': k*quad(f, 0, N(g.T0), 5), 'f': [z[0], z[-1]] if 'first value' in g._words['f'] else z[-1]}


def owed(L, i, P, k):
    b = mp.mpf(L)
    for _ in range(int(k)):
        b = b + b*i - P
    return b


cents = lambda v: mp.nint(v*100)/100


@verifier('alg.finance_study')
def finance_study(g, route):
    if route == 'loan':
        L, i = N(g.L), N(g.rt)/1200
        G, K = N(g.g), N(g.K)
        m = 12*int(g.N)
        form = lambda P, k: L*G**k - K*P*(G**k - 1)
        e0, e1 = owed(L, i, 0, m), owed(L, i, 1, m)
        P = e0/(e0 - e1)
        c = cents(P)
        left_ = owed(L, i, c, 12*int(g.M))
        b, k = left_, 0
        while b > 0:
            b, k = b*(1+i) - N(g.P2), k + 1
            assert k < 900
        return {'a': all(near(owed(L, i, p, 2), L*G**2 - G*p - p) for p in (mp.mpf(100), mp.mpf(431))), 'b': all(near(owed(L, i, mp.mpf(97), k_), form(mp.mpf(97), k_), 1e-12) for k_ in (1, 5, 29)), 'c': c,
                'd': sum(c for _ in range(m)) - L, 'e': left_, 'f': sp.Integer(k)}
    if route == 'savings':
        D, i = N(g.D), N(g.i)/100
        def grow(k, i=i):
            b = mp.mpf(0)
            for _ in range(int(k)):
                b = (b + D)*(1 + i)
            return b
        box = lambda k: sum(g.X + j*g.c for j in range(k))
        n1 = int(g.n1)
        k = next(j for j in range(1, 200) if N(box(j)) > grow(j))
        assert all(N(box(j)) > grow(j) for j in range(k, k + 6))
        real = grow(n1)
        for _ in range(n1):
            real /= 1 + N(g.inf)/100
        return {'a': all(near(grow(j), N(g.Kd)*(N(g.g)**j - 1), 1e-12) for j in (1, 4, 13)), 'b': grow(n1), 'c': sp.expand(sp.interpolate([(j, box(j)) for j in (1, 2, 3, 4)], n)), 'd': sp.Integer(k),
                'e': 100*bracket(lambda s: grow(n1, s) - N(g.goal), i, mp.mpf('.7')), 'f': real}
    v, m, tot, val, cost = N(g.V0), N(g.m0), mp.mpf(0), [N(g.V0)], [mp.mpf(0)]
    for _ in range(60):
        v -= v*N(g.d)/100
        tot += m
        m += m*N(g.gp)/100
        val.append(v)
        cost.append(tot)
    own = lambda k: val[0] - val[k] + cost[k]
    n2 = int(g.n2)
    k = min(range(1, 60), key=lambda j: own(j)/j)
    return {'a': val[int(g.n1)], 'b': sp.Integer(next(j for j in range(60) if val[j] < N(g.lim))), 'c': cost[n2], 'd': [own(n2), own(n2)/n2], 'e': [sp.Integer(k), own(k)/k], 'f': True}
