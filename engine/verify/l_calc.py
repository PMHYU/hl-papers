import itertools
import re
from math import comb
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import area as phi, quantile, binom_table
from .i_calculator import N, fn, dot, sub, size, simpson, angle
from .j_exact import agree, rat
from .k_exact import Slope

x, y, z, n, k, t, c, h = sp.symbols('x y z n k t c h')
F = sp.Rational
PER = {'annually': 1, 'half-yearly': 2, 'quarterly': 4, 'monthly': 12}
rad = lambda d: N(d)*mp.pi/180
dg = mp.degrees


def grow(A, p, m, periods):
    v = N(A)
    for _ in range(int(periods)):
        v += v*N(p)/(100*m)
    return v


@verifier('alg.money')
def money(g, route):
    if route == 'inflation':
        m = PER[re.search(r'compounded ([a-z-]+)', g._full).group(1)]
        fv = grow(g.A, g.p, m, m*g.N)
        cost = grow(1, g.i, 1, g.N)
        rv = fv/cost
        e = bracket(lambda s: grow(g.A, s, 1, g.N) - rv, mp.mpf('0.001'), mp.mpf(30))
        return {'a': fv, 'b': rv, 'c': e}
    if route == 'two_accounts':
        m1, m2 = [PER[w] for w in re.findall(r'compounded ([a-z-]+)', g._full)]
        a = lambda s: grow(g.A, g.p1, m1, m1*s)
        b = lambda s: grow(g.B, g.p2, m2, m2*s)
        return {'a': abs(a(g.j) - b(g.j)), 'b': next(s for s in range(1, 60) if a(s) > b(s))}
    nn = g.y1 - g.y0
    e = bracket(lambda s: grow(g.A, s, 1, nn) - N(g.B), mp.mpf('0.01'), mp.mpf(40))
    m = 3 if 'three times' in g._full else 2
    s = next(s for s in range(1, 200) if grow(g.A, e, 1, s) >= m*N(g.A))
    return {'a': e, 'b': g.y0 + s - 1}


@verifier('alg.systems_calc')
def systems_calc(g, route):
    if route == 'mixture':
        M = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                M[i, j] = N(g[f'm{i}{j}'])/100
        s = mp.lu_solve(M, mp.matrix([N(g.b0), N(g.b1), N(g.b2)]))
        items = re.search(r'contains only ([a-z ]+), ([a-z ]+) and ([a-z ]+)\.', g._full).groups()
        w = re.search(r'of the bag that is ([a-z ]+)\.', g._full).group(1)
        return {'a': True, 'b': tuple(s), 'c': 100*s[items.index(w)]/sum(s)}
    if route == 'circle':
        P = [sp.Matrix(g[w]) for w in 'ABC']
        u, v = sp.symbols('u v')
        d = lambda p: (u-p[0])**2 + (v-p[1])**2
        s = sp.solve([sp.expand(d(P[0])-d(P[1])), sp.expand(d(P[0])-d(P[2]))], [u, v], dict=True)[0]
        r2 = d(P[0]).subs(s)
        e = sp.Poly(sp.expand((x-s[u])**2 + (y-s[v])**2 - r2), x, y)
        return {'a': (e.coeff_monomial(x), e.coeff_monomial(y), e.coeff_monomial(1)), 'b': (s[u], s[v]), 'c': 2*mp.pi*mp.sqrt(N(r2))*N(g.u)}
    mul = 3 if 'three times' in g._full else 2
    e = g.e if re.search(r'\bmore than\b', g._full) else -g.e
    sg = 1 if re.search(r'greater than the integer', g._full) else -1
    hit = [i for i in range(100, 1000) for A, B, C in [divmod3(i)] if C and A+B+C == g.s and B == mul*C + e and i - (100*C+10*B+A) == sg*g.D]
    assert len(hit) == 1
    A, B, C = divmod3(hit[0])
    return {'a': A - C == g.w, 'b': True, 'c': hit[0]}


def divmod3(i):
    return i//100, i//10 % 10, i % 10


@verifier('alg.counting_calc')
def counting_calc(g, route):
    if route == 'choosing_team':
        a, b, m = int(g.a), int(g.b), int(g.m)
        ways = {i: comb(a, i)*comb(b, m-i) for i in range(m+1) if m-i >= 0}
        tot = sum(ways.values())
        both = sum(1 for s in itertools.combinations(range(a+b), m) if 0 in s and a in s) if comb(a+b, m) < 80000 else comb(a+b, m) - comb(a+b-1, m) - comb(a+b-1, m) + comb(a+b-2, m)
        return {'a': tot, 'b': mp.mpf(sum(w for i, w in ways.items() if i >= g.lo))/tot, 'c': tot - both}
    if route == 'codes':
        A = list(itertools.permutations(range(int(g.L)), int(g.a)))
        B = list(itertools.permutations(range(1, int(g.Dg)+1), int(g.b)))
        na = sum(1 for s in A if 0 in s)
        nb = sum(1 for s in B if int(g.one) in s)
        tot = len(A)*len(B)
        return {'a': tot, 'b': len(A)*sum(1 for s in B if s[-1] % 2 == 0), 'c': mp.mpf(na*len(B) + nb*len(A) - na*nb)/tot}
    nn, gg = int(g.nn), int(g.g)
    pos = list(itertools.combinations(range(nn), gg))
    return {'a': mp.factorial(nn), 'b': mp.mpf(sum(1 for s in pos if s[-1]-s[0] == gg-1))/len(pos), 'c': mp.mpf(sum(1 for s in pos if all(s[i+1]-s[i] > 1 for i in range(gg-1))))/len(pos)}


@verifier('func.polynomials_calc')
def polynomials_calc(g, route):
    if route == 'quartic_sums':
        r = mp.polyroots([N(g.Q.coeff(x, i)) if i else N(g.Q.subs(x, 0)) for i in (4, 3, 2, 1, 0)], maxsteps=300, extraprec=300)
        re_ = scan(fn(g.Q), -60, 60, 3000)
        cx = [v for v in r if abs(mp.im(v)) > 1e-12]
        assert len(re_) == 2 and len(cx) == 2
        pr = mp.mpf(1)
        for v in r:
            pr *= v
        return {'a': (mp.re(sum(r)), mp.re(pr)), 'b': [re_], 'c': (mp.re(sum(cx)), mp.re(cx[0]*cx[1]))}
    if route == 'complex_roots':
        assert abs(N(g.Q.subs(z, g.w))) < 1e-15
        r = mp.polyroots([N(g.Q.coeff(z, i)) if i else N(g.Q.subs(z, 0)) for i in (4, 3, 2, 1, 0)], maxsteps=300, extraprec=300)
        cx = [v for v in r if abs(mp.im(v)) > 1e-12]
        w = next(v for v in cx if abs(v - N(g.w)) > 1e-9)
        return {'a': w, 'b': z**2 - rat(mp.re(sum(cx)))*z + rat(mp.re(cx[0]*cx[1])), 'c': [[mp.re(v) for v in r if abs(mp.im(v)) <= 1e-12]]}
    e = [g.L, g.W, g.H]
    vol = lambda s: mp.fprod(N(i)+s for i in e)
    X = bracket(lambda s: vol(s)/vol(0) - 1 - N(g.pc)/100, mp.mpf(0), mp.mpf(30))
    area = lambda s: sum(2*(N(e[i])+s)*(N(e[j])+s) for i, j in ((0, 1), (0, 2), (1, 2)))
    p = sp.interpolate([(i, (e[0]+i)*(e[1]+i)*(e[2]+i)) for i in range(4)], x)
    return {'a': p, 'b': X, 'c': 100*(area(X)-area(0))/area(0)}


@verifier('func.inequalities_calc')
def inequalities_calc(g, route):
    if route == 'modulus_curve':
        f, G = fn(g.f), fn(g.g)
        d = lambda s: abs(f(s)) - G(s)
        r = scan(d, -40, 40, 4000)
        e = [-mp.mpf(60)] + r + [mp.mpf(60)]
        reg = [(e[i], e[i+1]) for i in range(len(e)-1) if d((e[i]+e[i+1])/2) < 0]
        assert reg and reg[0][0] > -50 and reg[-1][1] < 50
        return {'a': [r], 'b': [reg], 'c': sum(1 for i in range(-60, 61) if d(mp.mpf(i)) < 0)}
    if route == 'profit':
        f = fn(g.P)
        r = scan(f, 0, g.X, 1600)
        V = [f(mp.mpf(i)) for i in range(int(g.X)+1)]
        b = max(range(len(V)), key=lambda i: V[i])
        return {'a': (r[0], r[1]), 'b': next(i for i, v in enumerate(V) if v > 0), 'c': (b, V[b])}
    A, B = fn(g.L, t), fn(g.Rr, t)
    r = scan(lambda s: A(s)-B(s), 0, 70, 1400)
    assert len(r) == 1 and A(r[0]+1) > B(r[0]+1)
    lo, hi, q = mp.mpf(0), r[0], (mp.sqrt(5)-1)/2
    G = lambda s: B(s)-A(s)
    for _ in range(140):
        u, v = hi-q*(hi-lo), lo+q*(hi-lo)
        lo, hi = (lo, v) if G(u) > G(v) else (u, hi)
    m = 3 if 'three times' in g._full else 2
    w = [s for s in scan(lambda s: A(s)-m*B(s), 0, 120, 2400)]
    assert len(w) == 1
    return {'a': [[(r[0], sp.oo)]], 'b': G((lo+hi)/2), 'c': w[0]}


def third(a, b, d):
    u = (a*a - b*b + d*d)/(2*d)
    return u, mp.sqrt(a*a - u*u)


def shoelace(P):
    return abs(sum(P[i][0]*P[(i+1) % len(P)][1] - P[(i+1) % len(P)][0]*P[i][1] for i in range(len(P))))/2


@verifier('trig.triangles_calc')
def triangles_calc(g, route):
    if route == 'quadrilateral':
        B = (mp.mpf(0), mp.mpf(0))
        A = (N(g.a), mp.mpf(0))
        C = (N(g.b)*mp.cos(rad(g.B)), N(g.b)*mp.sin(rad(g.B)))
        AC = mp.hypot(A[0]-C[0], A[1]-C[1])
        u, v = third(N(g.d), N(g.c), AC)
        D = (u, v)
        ang = angle([-u, -v], [AC-u, -v])
        S1 = shoelace([A, B, C])
        S2 = shoelace([(mp.mpf(0), mp.mpf(0)), (AC, mp.mpf(0)), D])
        return {'a': AC, 'b': ang, 'c': S1+S2}
    if route == 'sides_from_area':
        pt = lambda s: ((s, mp.mpf(0)), ((s+N(g.d))*mp.cos(rad(g.ang)), (s+N(g.d))*mp.sin(rad(g.ang))))
        X = bracket(lambda s: shoelace([(mp.mpf(0), mp.mpf(0)), *pt(s)]) - N(g.A), mp.mpf('0.01'), mp.mpf(80))
        Q, R_ = pt(X)
        return {'a': X, 'b': X + X + N(g.d) + mp.hypot(Q[0]-R_[0], Q[1]-R_[1])}
    tA, tB, pq = mp.tan(rad(g.A)), mp.tan(rad(g.B)), N(g.pq)
    if abs(g.A - 90) < 1e-9 or abs(g.B - 90) < 1e-9:
        raise ValueError('right angle')
    rx = pq*tB/(tA+tB)
    ry = rx*tA
    pr, qr = mp.hypot(rx, ry), mp.hypot(rx-pq, ry)
    H = bracket(lambda s: dg(mp.atan2(s, pr)) - N(g.e), mp.mpf('0.001'), mp.mpf(2000))
    return {'a': pr, 'b': H, 'c': angle([rx-pq, ry, H], [rx-pq, ry, 0])}


@verifier('trig.fitted_models')
def fitted_trig(g, route):
    if route == 'daylight':
        a, d = (N(g.hi)-N(g.lo))/2, (N(g.hi)+N(g.lo))/2
        b = bracket(lambda s: s*N(g.T) - 2*mp.pi, mp.mpf('0.001'), mp.mpf(1))
        f = lambda s: a*mp.cos(b*(s-N(g.dm)))+d
        assert abs(f(N(g.dm)) - N(g.hi)) < 1e-15
        return {'a': (a, g.dm, d), 'b': b, 'c': sum(1 for i in range(1, int(g.T)+1) if f(i) > N(g.w))}
    if route == 'spring':
        a, d = (N(g.hi)-N(g.lo))/2, (N(g.hi)+N(g.lo))/2
        b = mp.pi/N(g.hf)
        f = lambda s: a*mp.cos(b*s)+d
        assert abs(f(N(g.hf)) - N(g.lo)) < 1e-15
        v = max(abs(mp.diff(f, N(g.hf)*i/200)) for i in range(201))
        s = bracket(lambda s: f(s)-N(g.w), mp.mpf(0), N(g.hf))
        return {'a': (a, b, d), 'b': v, 'c': 100*s/N(g.hf)}
    f = fn(g.f, t)
    ws = sorted({N(a_.args[0]/t) for a_ in g.f.atoms(sp.sin, sp.cos)})
    p = next(2*mp.pi/ws[-1]*i for i in range(1, 40) if all(abs(f(s + 2*mp.pi/ws[-1]*i) - f(s)) < 1e-15 for s in map(mp.mpf, ('0.3', '1.9', '4.4'))))
    ex = scan(lambda s: mp.diff(f, s), 0, p, 720)
    V = [f(s) for s in ex] + [f(mp.mpf(0))]
    cr = [s for s in scan(lambda s: f(s)-N(g.w), 0, p, 1440)]
    e = [mp.mpf(0)] + cr + [p]
    return {'a': p, 'b': (max(V), min(V)), 'c': sum(e[i+1]-e[i] for i in range(len(e)-1) if f((e[i]+e[i+1])/2) > N(g.w))}


@verifier('stat.normal_calc')
def normal_calc(g, route):
    if route == 'unknown_mean':
        mu = bracket(lambda m: phi((N(g.lab)-m)/N(g.sd)) - N(g.p)/100, N(g.lab), N(g.lab)+5*N(g.sd))
        v = 1 - phi((N(g.hi)-mu)/N(g.sd))
        return {'a': mu, 'b': v, 'c': N(g.N)*v}
    if route == 'interval':
        P = lambda s: phi((s-N(g.mu))/N(g.sd))
        p = P(N(g.b))-P(N(g.a))
        w = bracket(lambda s: P(N(g.mu)+s)-P(N(g.mu)-s)-N(g.c), mp.mpf('0.0001'), 6*N(g.sd))
        return {'a': p, 'b': w, 'c': p/(1-P(N(g.a)))}
    p1, p2 = [1 - phi((N(g.c)-N(m))/N(s)) for m, s in ((g.m1, g.s1), (g.m2, g.s2))]
    a, b = N(g.sh)*p1, (100-N(g.sh))*p2
    return {'a': p1, 'b': (a+b)/100, 'c': a/(a+b)}


@verifier('stat.distribution_calc')
def distribution_calc(g, route):
    if route == 'formula':
        X = [g[f'v{i}'] for i in range(1, 9) if f'v{i}' in g]
        w = [N(g.f.subs({c: 1, x: i})) for i in X]
        s = sum(w)
        m = sum(i*v for i, v in zip(X, w))/s
        return {'a': 1/s, 'b': N(m), 'c': N(sum((i-m)**2*v for i, v in zip(X, w))/s)}
    if route == 'best_of':
        p, need_ = N(g.p), int(g.w)
        P, live = {}, {(0, 0): mp.mpf(1)}
        while live:
            new = {}
            for (a, b), q in live.items():
                for s, pr in (((a+1, b), p), ((a, b+1), 1-p)):
                    if max(s) == need_:
                        P[sum(s)] = P.get(sum(s), 0) + q*pr
                    else:
                        new[s] = new.get(s, 0) + q*pr
            live = new
        assert abs(sum(P.values()) - 1) < 1e-20 and g.x3 == 3 and g.x4 == 4
        return {'a': P[3], 'b': P[4], 'c': sum(i*v for i, v in P.items())}
    p = 1-g.p1-g.p2
    m = lambda s: g.p1*g.a + g.p2*g.b + p*s
    var = lambda s: g.p1*(g.a-m(s))**2 + g.p2*(g.b-m(s))**2 + p*(s-m(s))**2
    K = bracket(lambda s: N(var(sp.Float(str(s), 30))) - N(g.v), N(g.b), mp.mpf(80))
    return {'a': p, 'b': m(k), 'c': K}


@verifier('stat.cumulative')
def cumulative(g, route):
    if route == 'read_graph':
        X = [mp.mpf(0)] + [N(g[f'x{i}']) for i in range(1, 7)]
        Cc = [mp.mpf(0)] + [N(g[f'c{i}']) for i in range(1, 7)]
        f = lambda s: next(Cc[i] + (Cc[i+1]-Cc[i])*(s-X[i])/(X[i+1]-X[i]) for i in range(6) if s <= X[i+1])
        at = lambda q: bracket(lambda s: f(s)-q*N(g.N), mp.mpf(0), X[-1])
        q1, m, q3 = at(mp.mpf(1)/4), at(mp.mpf(1)/2), at(mp.mpf(3)/4)
        return {'a': (m, q3-q1), 'b': 100*(1 - f(N(g.cut))/N(g.N))}
    if route == 'compare_groups':
        a, b = [[g[f'{w}{i}'] for i in range(5)] for w in 'ab']
        assert a == sorted(a) and b == sorted(b)
        return {'a': (a[3]-a[1], b[3]-b[1]), 'b': True, 'c': True}
    pts = [(N(g.ma)+e*N(g.sa), N(g.a)/2) for e in (1, -1)] + [(N(g.mb)+e*N(g.sb), N(g.b)/2) for e in (1, -1)]
    T = sum(w for _, w in pts)
    m = sum(v*w for v, w in pts)/T
    return {'a': m, 'b': sum(v*v*w for v, w in pts[:2]), 'c': mp.sqrt(sum((v-m)**2*w for v, w in pts)/T)}


@verifier('calc.motion_calc')
def motion_calc(g, route):
    if route == 'braking':
        f = fn(g.v, t)
        T = bracket(f, mp.mpf(0), mp.mpf(200))
        return {'a': T, 'b': simpson(f, 0, T), 'c': mp.diff(f, N(g.t1))}
    if route == 'direction':
        f, T = fn(g.v, t), N(g.Tm)
        r = [s for s in scan(f, 0, T, 1400) if 1e-9 < s < T]
        e = [mp.mpf(0)] + r + [T]
        I = [simpson(f, e[i], e[i+1]) for i in range(len(e)-1)]
        assert all(I[i]*I[i+1] < 0 for i in range(len(I)-1))
        return {'a': [r], 'b': sum(map(abs, I)), 'c': sum(I)}
    s = sp.Symbol('s')
    f = fn(g.v, s)
    pos, tm, dt = mp.mpf(0), mp.mpf(0), N(g.s2)/f(mp.mpf(0))/500
    acc = mp.diff(lambda u: f(u)**2/2, N(g.s1))
    def step(p, d):
        a1 = f(p); a2 = f(p+d*a1/2); a3 = f(p+d*a2/2); a4 = f(p+d*a3)
        return p + d*(a1+2*a2+2*a3+a4)/6
    while step(pos, dt) < g.s2:
        pos, tm = step(pos, dt), tm+dt
    last = bracket(lambda d: step(pos, d)-N(g.s2), mp.mpf(0), dt)
    return {'a': acc, 'b': Near(tm+last)}


class Near:
    def __init__(self, v):
        self.v = v

    def agrees_with(self, e):
        return abs(N(e)-self.v) < 1e-7*(1+abs(self.v))


@verifier('calc.optimise_calc')
def optimise_calc(g, route):
    if route == 'journey':
        A, C = (mp.mpf(0), N(g.a)), (N(g.L), mp.mpf(0))
        T = lambda s: mp.hypot(s, A[1])/N(g.v1) + (C[0]-s)/N(g.v2)
        X = bracket(lambda s: s/mp.hypot(s, A[1]) - N(g.v1)/N(g.v2), mp.mpf(0), C[0])
        return {'a': sp.sqrt(x**2+g.a**2)/g.v1 + (g.L-x)/g.v2, 'b': X, 'c': 60*(T(mp.mpf(0))-T(X))}
    if route == 'inscribed':
        f = fn(g.f)
        hi = N(g.hi) if 'hi' in g else mp.mpf(12)
        A = lambda s: (s-(-s))*f(s)
        M = max(range(1, 400), key=lambda i: A(hi*i/400))
        X = bracket(lambda s: mp.diff(A, s), hi*(M-1)/400, hi*(M+1)/400)
        if 'hi' in g:
            return {'a': 2*x*g.f, 'b': A(X), 'c': 100*A(X)/simpson(f, N(g.lo), hi)}
        return {'a': 2*x*g.f, 'b': A(X), 'c': 4*X + 2*f(X)}
    r = sp.Symbol('r')
    cost = lambda s: N(g.c1)/N(g.u)*2*mp.pi*s*(N(g.V)/(mp.pi*s*s)) + N(g.c2)/N(g.u)*2*mp.pi*s*s
    f = fn(g.C, r)
    assert all(abs(cost(s)-f(s)) < 1e-15*f(s) for s in map(mp.mpf, ('0.7', '2.3', '5.1')))
    X = bracket(lambda s: mp.diff(cost, s), mp.mpf('0.2'), mp.mpf(40))
    return {'a': True, 'b': (X, cost(X)), 'c': N(g.V)/(mp.pi*X*X)}


@verifier('calc.rates_calc')
def rates_calc(g, route):
    if route == 'cone':
        vol = lambda s: mp.pi*mp.quad(lambda u: (N(g.Rr)*u/N(g.H))**2, [0, s])
        f = fn(g.Vf, h)
        assert all(abs(vol(s)-f(s)) < 1e-15*f(s) for s in map(mp.mpf, ('0.8', '3.1')))
        T = vol(N(g.h1))/N(g.rate)
        depth = lambda u: mp.cbrt(N(g.rate)*u/vol(mp.mpf(1)))
        return {'a': True, 'b': mp.diff(depth, T), 'c': T}
    if route == 'moving_apart':
        pos = lambda u: (N(g.v1)*u - (N(g.a0)+N(g.v2)*u)*mp.cos(rad(g.ang)), (N(g.a0)+N(g.v2)*u)*mp.sin(rad(g.ang)))
        s = lambda u: mp.hypot(*pos(u))
        return {'a': s(N(g.t1)), 'b': mp.diff(s, N(g.t1))}
    th = lambda u: mp.atan2(N(g.v)*u, N(g.d))
    w = mp.diff(th, N(g.h1)/N(g.v))
    T = bracket(lambda u: mp.diff(th, u) - w/2, N(g.h1)/N(g.v), N(g.h1)/N(g.v) + 60*N(g.d)/N(g.v))
    return {'a': sp.atan(h/g.d), 'b': w, 'c': N(g.v)*T}


def turn(f):
    a, b, c_ = [f(mp.mpf(i))**2 for i in (0, 1, 2)]
    return (3*a - 4*b + c_)/(2*(a - 2*b + c_))


@verifier('vec.motion_calc')
def motion_vec(g, route):
    at = lambda P, v, u: [N(a)+u*N(b) for a, b in zip(P, v)]
    def least(f, hi=mp.mpf(400)):
        lo, q = mp.mpf(0), (mp.sqrt(5)-1)/2
        for _ in range(150):
            u, v = hi-q*(hi-lo), lo+q*(hi-lo)
            lo, hi = (lo, v) if f(u) < f(v) else (u, hi)
        return (lo+hi)/2
    if route == 'closest':
        f = lambda u: size(at(g.P0, g.v, u))
        T = turn(f)
        assert abs(T-least(f)) < 1e-9
        return {'a': size(sub(at(g.P0, g.v, 1), at(g.P0, g.v, 0))), 'b': T, 'c': f(T)}
    if route == 'two_objects':
        hit = [(i, j) for i in range(0, 60) for j in range(0, 60) if all(a+i*b == a2+j*b2 for a, b, a2, b2 in zip(g.P0, g.u, g.Q0, g.v))]
        assert len(hit) == 1 and hit[0][0] != hit[0][1]
        X = tuple(a+hit[0][0]*b for a, b in zip(g.P0, g.u))
        f = lambda u: size(sub(at(g.P0, g.u, u), at(g.Q0, g.v, u)))
        T = turn(f)
        return {'a': X, 'b': True, 'c': f(T)}
    m = size(g.d)/N(g.s)
    v = tuple(N(a)/m for a in g.d)
    ground = [g.d[0], g.d[1], 0]
    return {'a': v, 'b': N(g.H)/v[2], 'c': angle(g.d, ground)}
