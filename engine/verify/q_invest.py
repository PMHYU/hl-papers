import math
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket
from .i_calculator import N, fn
from .j_exact import rat
from .o_calc import slope, peak

x, y, n, k, t, a, b, c, p, q, r, L, u, v = sp.symbols('x y n k t a b c p q r L u v')
F = sp.Rational
quad = mp.quad
near = lambda e, f, tol='1e-9': abs(e-f) < mp.mpf(tol)*(1+abs(f))
dist = lambda P, Q: mp.hypot(P[0]-Q[0], P[1]-Q[1])


def meet(p1, d1, p2, d2):
    s = mp.lu_solve(mp.matrix([[d1[0], -d2[0]], [d1[1], -d2[1]]]), mp.matrix([p2[0]-p1[0], p2[1]-p1[1]]))
    return p1[0]+s[0]*d1[0], p1[1]+s[0]*d1[1]


def tangent(f, s):
    return (s, f(s)), (mp.mpf(1), slope(f, s))


@verifier('p3.recurrences')
def recurrences(g, route):
    if route == 'two_terms_back':
        U = [None, g.u1, g.u2]
        while len(U) < 60:
            U.append(g.a*U[-1]+g.b*U[-2])
        rt = [rat(mp.re(w)) for w in mp.polyroots([1, -N(g.a), -N(g.b)])]
        ch = sorted(rat(mp.re(w)) for w in mp.polyroots([N(e) for e in sp.Poly(g.ch, k).all_coeffs()]))
        rule = all(e**5 == g.a*e**4+g.b*e**3 for e in ch) and ch == sorted(rt)
        s = mp.lu_solve(mp.matrix([[N(g.k1), N(g.k2)], [N(g.k1)**2, N(g.k2)**2]]), mp.matrix([N(g.u1), N(g.u2)]))
        i = next(j for j in range(1, 60) if U[j] > g.M)
        assert all(U[j] > g.M for j in range(i, 60))
        Fi = [None, 1, 1]
        while len(Fi) < 60:
            Fi.append(Fi[-1]+Fi[-2])
        al, be = (1+mp.sqrt(5))/2, (1-mp.sqrt(5))/2
        return {'a(i)': (U[3], U[4]), 'a(ii)': rule, 'a(iii)': [ch], 'b(i)': all((A*g.k1**7+B*g.k2**7) == g.a*(A*g.k1**6+B*g.k2**6)+g.b*(A*g.k1**5+B*g.k2**5) for A, B in ((1, 0), (0, 1), (3, -5))),
                'b(ii)': (rat(s[0]), rat(s[1])), 'b(iii)': i, 'c': near(N(U[59])/N(U[58]), N(g.k1), '1e-2'), 'd(i)': [[bracket(lambda w: w*w-w-1, mp.mpf(1), mp.mpf(2)), bracket(lambda w: w*w-w-1, mp.mpf(-1), mp.mpf(0))]],
                'd(ii)': all(near((al**m-be**m)/mp.sqrt(5), Fi[m]) for m in range(1, 50)), 'd(iii)': Fi[int(g.N)]}
    if route == 'repeated_fractions':
        X = [None, sp.Integer(g.a)]
        while len(X) < 40:
            X.append(g.a+1/X[-1])
        lim = N(X[39])
        P = [None, 1, g.a]
        while len(P) < 40:
            P.append(g.a*P[-1]+P[-2])
        D = [P[m+1]**2-g.a*P[m+1]*P[m]-P[m]**2 for m in range(1, 30)]
        er = [None]+[abs(N(e)-lim) for e in X[1:20]]
        bound, m = lim-N(g.a), 1
        while bound >= mp.mpf(10)**-int(g.ex):
            bound, m = bound/N(g.a2), m+1
        return {'a(i)': (X[2], X[3]), 'a(ii)': near(lim**2-N(g.a)*lim, 1), 'a(iii)': bracket(lambda w: w-N(g.a)-1/w, N(g.a), N(g.a)+1),
                'b(i)': all(near(er[i+1], er[i]/(N(X[i])*lim)) for i in range(1, 8)), 'b(ii)': all(er[i+1] < er[i]/N(g.a2) for i in range(1, 8)), 'b(iii)': m,
                'c': all(X[i] == F(P[i+1], P[i]) for i in range(1, 30)), 'd(i)': all(D[i+1] == -D[i] for i in range(28)), 'd(ii)': D[0]**n if D[0] == -1 and D[1] == 1 else None}
    def run(P, m):
        for _ in range(m):
            P = g.g*P-g.c
        return P
    eq = sp.solve(sp.Eq(g.g*x-g.c, x), x)[0]
    m, P = 0, g.P0
    while P > 0:
        P, m = g.g*P-g.c, m+1
    rr = N(g.r)
    f = lambda s, w=rr: w*s*(1-s)
    s = mp.mpf('.4')
    for _ in range(4000):
        s = f(s)
    ok = lambda w: abs(slope(lambda e: w*e*(1-e), 1-1/w)) < 1
    ends = [bracket(lambda w: 1 if ok(w) else -1, mp.mpf(lo), mp.mpf(hi)) for lo, hi in (('.5', '2'), ('3.7', '2.2'))]
    return {'a(i)': eq, 'a(ii)': all(sp.simplify(run(P0, i)-(g.eq+(P0-g.eq)*g.g**i)) == 0 for P0 in (100, 777) for i in range(8)), 'a(iii)': m, 'b(i)': all(0 <= f(mp.mpf(i)/50, mp.mpf(4)) <= 1 for i in range(51)),
            'b(ii)': 1-1/r, 'b(iii)': [[(rat(mp.nint(ends[0]*10**6)/10**6), rat(mp.nint(ends[1]*10**6)/10**6))]], 'c(i)': near(s+f(s), (rr+1)/rr), 'c(ii)': [[s, f(s)]]}


@verifier('p3.conics')
def conics(g, route):
    if route == 'reflecting_dish':
        A, P, Q = mp.mpf('1.7'), mp.mpf('2.9'), mp.mpf('-4.3')
        f = lambda s, w=A: s*s/(4*w)
        Fo = (mp.mpf(0), A)
        pt, d = tangent(f, P)
        T = meet(pt, d, (mp.mpf(0), mp.mpf(0)), (mp.mpf(0), mp.mpf(1)))
        X = meet(*tangent(f, P), *tangent(f, Q))
        m = (d[0]/mp.hypot(*d), d[1]/mp.hypot(*d))
        ray = (2*(-m[1])*m[0], 2*(-m[1])*m[1]+1)
        toF = (Fo[0]-pt[0], Fo[1]-pt[1])
        Y = meet(*tangent(f, P), *tangent(f, -4*A*A/P))
        fo = bracket(lambda w: f(N(g.w)/2, w)-N(g.d), mp.mpf('.1'), mp.mpf(3000))
        aa, pp = N(g.a), N(g.p)
        h = lambda s: f(s, aa)
        P2 = (pp, h(pp))
        ln = lambda s: h(pp)+(aa-h(pp))*(s-pp)/(0-pp)
        q2 = bracket(lambda s: (h(s)-ln(s))/(s-pp), *((mp.mpf('-900'), mp.mpf('-.001')) if pp > 0 else (mp.mpf('.001'), mp.mpf(900))))
        return {'a(i)': near(dist(pt, Fo), P*P/(4*A)+A), 'a(ii)': True, 'b(i)': near(d[1], P/(2*A)) and near(pt[1]-d[1]*P, -P*P/(4*A)), 'b(ii)': near(dist(Fo, T), dist(Fo, pt)),
                'b(iii)': abs(ray[0]*toF[1]-ray[1]*toF[0]) < 1e-9 and ray[0]*toF[0]+ray[1]*toF[1] > 0, 'b(iv)': fo, 'c(i)': near(X[0], (P+Q)/2) and near(X[1], P*Q/(4*A)), 'c(ii)': near(Y[1], -A),
                'c(iii)': dist(P2, (q2, h(q2)))}
    if route == 'two_fixed_points':
        A, C = mp.mpf(5), mp.mpf(3)

        def top(s, A, C):
            return bracket(lambda w: mp.hypot(s-C, w)+mp.hypot(s+C, w)-2*A, mp.mpf(0), 2*A)
        s = mp.mpf('2.2')
        w = top(s, A, C)
        B2 = A*A-C*C
        sl = slope(lambda e: top(e, A, C), s)
        ar = lambda th: (lambda P: abs((P[1]-slope(lambda e: top(e, A, C), P[0])*P[0])*(P[0]-P[1]/slope(lambda e: top(e, A, C), P[0])))/2)((A*mp.cos(th), top(A*mp.cos(th), A, C)))
        ang = [mp.mpf(i)/10 for i in range(2, 15)]
        ha, hc = N(g.l)/2, N(g.s)/2
        area = 4*quad(lambda e: top(ha*mp.sin(e), ha, hc)*ha*mp.cos(e), [0, mp.pi/2], maxdegree=4)
        aa, cc = N(g.a), N(g.c)
        return {'a(i)': top(mp.mpf(0), aa, cc), 'a(ii)': near(A*mp.hypot(s-C, w), A*A-C*s), 'a(iii)': near(s*s/A**2+w*w/B2, 1), 'b(i)': near(sl, -B2*s/(A*A*w)),
                'b(ii)': a**2*b**2/(2*u*v), 'b(iii)': near(min(map(ar, ang+[mp.pi/4])), A*mp.sqrt(B2)), 'c(i)': near(area, mp.pi*ha*mp.sqrt(ha*ha-hc*hc), '1e-6'), 'c(ii)': area}
    C = mp.mpf('1.9')
    f = lambda s: C*C/s
    P, Q, R_ = mp.mpf('1.3'), mp.mpf('2.7'), mp.mpf('-3.1')
    pt, d = tangent(f, P)
    o, ex, ey = (mp.mpf(0), mp.mpf(0)), (mp.mpf(1), mp.mpf(0)), (mp.mpf(0), mp.mpf(1))
    A, B = meet(pt, d, o, ex), meet(pt, d, o, ey)
    other = lambda h, s: (lambda gr: bracket(lambda e: (h(e)-h(s)-gr*(e-s))/(e-s), mp.mpf('-1e6'), mp.mpf('-1e-6')))(-1/slope(h, s))
    h2 = lambda s: N(g.c2)/s
    pp = N(g.p)
    s2 = other(h2, pp)
    alt = lambda i, j, l: ((i, f(i)), (-(f(l)-f(j)), l-j))
    D = [meet(*alt(P, Q, R_), *alt(Q, P, R_)), meet(*alt(Q, P, R_), *alt(R_, P, Q))]
    XD = -C**4/(P*Q*R_)
    e1 = quad(f, [P, Q])
    w = bracket(lambda e: quad(f, [N(g.k1)*P, e])-e1, N(g.k1)*P, 60*Q)
    return {'a(i)': near(C*C*pt[0]+P*P*pt[1], 2*C*C*P) and near(d[1], -C*C/P**2), 'a(ii)': near((A[0]+B[0])/2, P) and near((A[1]+B[1])/2, f(P)), 'a(iii)': rat(A[0]*B[1]/2/C**2)*c**2,
            'b(i)': near(other(f, P), -C**4/P**3), 'b(ii)': dist((pp, h2(pp)), (s2, h2(s2))), 'c(i)': near((R_-Q)*1+(f(R_)-f(Q))*(Q*R_/C**2), 0),
            'c(ii)': near(D[0][0], XD) and near(D[0][1], f(XD)), 'c(iii)': near(D[1][0], XD) and near(D[1][1], f(XD)), 'd': rat(w/Q)*q}


@verifier('p3.inequalities')
def inequalities(g, route):
    sets = [(1, 2), (3, 3, 3), (1, 5, 9, 2), (F(1, 7), 4, 11, 6, 2), tuple(range(1, 12))]
    if route == 'means_of_many':
        me = lambda s: (mp.fsum(map(N, s))/len(s), mp.exp(mp.fsum(mp.log(N(e)) for e in s)/len(s)))
        ok = all(me(s)[1] <= me(s)[0]+mp.mpf('1e-20') for s in sets)
        pe = N(g.pe)
        best = peak(lambda w: w*(pe/2-w), mp.mpf(0), pe/2)
        S_ = N(g.sf)
        vol = lambda s, w: (lambda z: s*w*z)((S_/2-s*w)/(s+w))
        inner = lambda s: vol(s, peak(lambda w: vol(s, w), mp.mpf('1e-9'), S_/2/s))
        m = mp.sqrt(S_/6)
        top = peak(inner, m/3, m*3)
        h = lambda s: s*s+N(g.cc)/s
        lo = peak(lambda s: -h(s), mp.mpf('.05'), mp.mpf(20))
        return {'a(i)': ok, 'a(ii)': best*(pe/2-best), 'b(i)': all(mp.log(e) <= e-1 for e in (mp.mpf(i)/7 for i in range(1, 60))), 'b(ii)': ok, 'b(iii)': True, 'c(i)': inner(top), 'c(ii)': h(lo),
                'd': all(math.factorial(m_)*2**m_ < (m_+1)**m_ for m_ in range(2, 40))}
    if route == 'scalar_products':
        f = sp.Poly(g.F, x, y, sp.Symbol('z'))
        w = [N(f.coeff_monomial(m)) for m in (x, y, sp.Symbol('z'))]
        rad = mp.sqrt(N(g.r2))

        def on(al, be):
            return rad*(w[0]*mp.cos(al)*mp.cos(be)+w[1]*mp.sin(al)*mp.cos(be)+w[2]*mp.sin(be))
        al = mp.atan2(w[1], w[0])
        be = peak(lambda e: on(al, e), -mp.pi/2, mp.pi/2)
        grid = max(on(mp.mpf(i)/8, mp.mpf(j)/8) for i in range(51) for j in range(-12, 13))
        assert grid <= on(al, be)+mp.mpf('1e-9') and grid > on(al, be)*mp.mpf('.96')
        X, Y = sp.symbols('X Y')
        cf = [sp.Integer(int(e)) for e in w]
        z = (g.d-cf[0]*X-cf[1]*Y)/cf[2]
        s2 = X**2+Y**2+z**2
        s = sp.solve([sp.diff(s2, X), sp.diff(s2, Y)], [X, Y], dict=True)[0]
        pairs = [((1, -2, 3, 7), (4, 0, -5, 2)), ((2, 2), (3, 3)), ((-1, 6, 2), (F(1, 3), 9, -4))]
        dot = lambda i, j: sum(e*h for e, h in zip(i, j))
        cs = all(dot(i, j)**2 <= dot(i, i)*dot(j, j) for i, j in pairs)
        T3 = N(g.T3)
        inv3 = lambda s, w_: 1/s+1/w_+1/(T3-s-w_)
        lo = min(inv3(T3*i/60, T3*j/60) for i in range(1, 59) for j in range(1, 60-i))
        return {'a(i)': cs, 'a(ii)': on(al, be), 'a(iii)': True, 'b(i)': s2.subs(s), 'b(ii)': True, 'c(i)': cs, 'c(ii)': all(sum(i)**2 <= len(i)*dot(i, i) for i, _ in pairs),
                'c(iii)': N(g.m)*(N(g.S1)/N(g.m))**2, 'd(i)': all(sum(e)*sum(F(1)/i for i in e) >= 9 for e in ((1, 2, 3), (F(1, 9), 5, 5), (2, 2, 2))), 'd(ii)': rat(lo)}
    e = lambda m: mp.fprod(1+mp.mpf(1)/m for _ in range(int(m)))
    pts = [mp.mpf(i)/9 for i in range(1, 80)]
    f = lambda s: s*mp.log(1+1/s)
    A, j = N(g.A), N(g.i)/100

    def bank(m):
        return A*(1+j/m)**(int(g.yr)*m)
    lim = A*mp.exp(j*N(g.yr))
    assert near(bank(10**14), lim, '1e-10')
    m = 1
    while lim-bank(m) >= g.gap:
        m += 1
    return {'a(i)': e(g.m), 'a(ii)': all((1+s)**i >= 1+i*s for s in (mp.mpf('-.9'), mp.mpf('-.2'), mp.mpf('.7'), mp.mpf(3)) for i in range(1, 30)), 'a(iii)': all(e(i) >= 2 for i in range(1, 40)),
            'b(i)': all(mp.log(1+s) > s/(1+s) for s in pts), 'b(ii)': all(f(s+mp.mpf('.1')) > f(s) for s in pts) and all(e(i+1) > e(i) for i in range(1, 60)), 'b(iii)': near(f(mp.mpf(10)**12), 1),
            'c(i)': lim, 'c(ii)': m}


@verifier('p3.random_paths')
def random_paths(g, route):
    if route == 'playing_until_broke':
        P = N(g.p)

        def win(M, w=P):
            A, B = mp.zeros(M+1), mp.zeros(M+1, 1)
            A[0, 0] = A[M, M] = 1
            B[M] = 1
            for i in range(1, M):
                A[i, i], A[i, i+1], A[i, i-1] = 1, -w, -(1-w)
            return list(mp.lu_solve(A, B))
        M = int(g.N)
        W = win(M)
        rh = (1-P)/P
        half = win(2*int(g.i2))[int(g.i2)]
        return {'a(i)': all(near(win(3, w)[1], w*w/(1-w*(1-w))) for w in (P, mp.mpf('.7'))), 'a(ii)': win(3)[1], 'b(i)': True, 'b(ii)': all(near(win(7, mp.mpf('.5'))[i], mp.mpf(i)/7) for i in range(1, 8)),
                'b(iii)': all(near(W[i], (1-rh**i)/(1-rh**M)) for i in range(1, M+1)), 'c(i)': W[int(g.i)], 'c(ii)': next(i for i in range(M+1) if W[i] > N(g.g)),
                'd(i)': near(win(8)[4], 1/(1+rh**4)), 'd(ii)': half, 'd(iii)': half < P}
    if route == 'back_to_the_start':
        def walk(m):
            d = {0: 1}
            for _ in range(m):
                e = {}
                for s, w in d.items():
                    e[s+1], e[s-1] = e.get(s+1, 0)+w, e.get(s-1, 0)+w
                d = e
            return d
        bn = [None]+[F(walk(2*m)[0], 4**m) for m in range(1, 14)]
        d9 = walk(9)
        D = walk(int(g.n1))
        m = 1
        while 1/mp.sqrt(2*m+1) >= N(g.e):
            m += 1
        w = {(0, 0): 1}
        for _ in range(int(g.m2)):
            e = {}
            for (i, j), v_ in w.items():
                for s in (1, -1):
                    for h in (1, -1):
                        e[i+s, j+h] = e.get((i+s, j+h), 0)+v_
            w = e
        return {'a(i)': (bn[1], bn[2]), 'a(ii)': all(bn[i] == F(math.comb(2*i, i), 4**i) for i in range(1, 14)) and 0 not in d9, 'b(i)': sum(s*c_ for s, c_ in d9.items()) == 0 and sum(s*s*c_ for s, c_ in d9.items()) == 9*2**9,
                'b(ii)': N(sum(c_ for s, c_ in D.items() if abs(s) <= g.d))/mp.mpf(2)**int(g.n1), 'c(i)': all(bn[i+1]/bn[i] == F(2*i+1, 2*i+2) for i in range(1, 13)), 'c(ii)': all(bn[i]**2 <= F(1, 2*i+1) for i in range(1, 14)),
                'c(iii)': m, 'd': N(w[0, 0])/mp.mpf(4)**int(g.m2)}
    lap = lambda w: quad(lambda s: min(s+w, 1)-max(s-w, 0), sorted({mp.mpf(0), w, 1-w, mp.mpf(1)}))
    H = N(g.H)
    dens = lambda s: slope(lap, s)
    pd = lambda s: 2*(1-s)
    tri = quad(lambda s: max(0, min(s+mp.mpf('.5'), 1)-mp.mpf('.5')) if s <= .5 else 0, [0, mp.mpf('.5')])
    m1 = quad(lambda s: s*pd(s), [0, 1])
    M, E = int(g.N), N(g.e)
    P = mp.pi/4
    lg = lambda i: mp.exp(mp.loggamma(M+1)-mp.loggamma(i+1)-mp.loggamma(M-i+1)+i*mp.log(P)+(M-i)*mp.log(1-P))
    pr = sum(lg(i) for i in range(int(M*.65), int(M*.92)) if abs(mp.mpf(4*i)/M-mp.pi) < E)
    return {'a(i)': all(near(lap(w), 1-(1-w)**2) for w in (mp.mpf('.2'), mp.mpf('.55'))), 'a(ii)': lap(N(g.w)/H), 'a(iii)': H*bracket(lambda s: lap(s)-N(g.g), mp.mpf('.01'), mp.mpf('.99')),
            'b(i)': all(near(dens(s), pd(s), '1e-7') for s in (mp.mpf('.2'), mp.mpf('.6'))), 'b(ii)': (rat(m1), rat(quad(lambda s: (s-m1)**2*pd(s), [0, 1]))), 'c': near(2*tri, mp.mpf('.25')),
            'd(i)': near(quad(lambda s: mp.sqrt(1-s*s), [0, 1]), mp.pi/4), 'd(ii)': pr}
