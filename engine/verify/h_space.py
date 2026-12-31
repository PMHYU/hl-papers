import itertools
import math
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan
from .b_long1 import dot, sub, along, coef
from .e_calculus import N, fn, near, quad, rat
from .g_analysis import Known

x, y, z = X = sp.symbols('x y z')
F = sp.Rational
c_ = lambda v: mp.mpc(N(sp.re(v)), N(sp.im(v)))
size = lambda a: mp.sqrt(mp.fsum(N(k)**2 for k in a))
gap = lambda a, b: size([p-q for p, q in zip(a, b)])
back = lambda v: rat(mp.re(v)) + sp.I*rat(mp.im(v))


def heron(a, b, c):
    s = (a+b+c)/2
    return mp.sqrt(s*(s-a)*(s-b)*(s-c))


@verifier('p3.complex_geometry')
def complex_geometry(g, route):
    turn = lambda v, t: mp.mpc(v.real*mp.cos(t) - v.imag*mp.sin(t), v.real*mp.sin(t) + v.imag*mp.cos(t))
    if route == 'spirals':
        w = c_(g.z)
        assert 0 < abs(w) < 1 and g.tol > 0
        area = lambda a, b: abs(a.real*b.imag - a.imag*b.real)/2
        P = [mp.mpc(1)]
        while abs(P[-1]) > mp.mpf('1e-22'):
            P.append(P[-1]*w)
        def walk(w, stop=mp.mpf('1e-22')):
            pos, d, l, out = mp.mpc(0), mp.mpf(0), mp.mpf(1), [mp.mpc(0)]
            while l > stop:
                pos += mp.mpc(l*mp.cos(d), l*mp.sin(d)); out.append(pos)
                d += mp.arg(w); l *= mp.hypot(w.real, w.imag)
            return out
        S = walk(w)
        k = next(j for j, s in enumerate(S) if all(abs(t - S[-1]) < N(g.tol) for t in S[j:]))
        W, T = c_(g.W), [mp.mpc('.3', '.6'), mp.mpc('-.5', '.4'), mp.mpc('.7', '.2')]
        back_, = mp.polyroots([-W, W-1])
        assert abs(back_) < 1 and near(walk(back_, mp.mpf('1e-14'))[-1], W, 1e-11)
        return {'a(i)': [mp.hypot(w.real, w.imag), mp.atan2(w.imag, w.real)], 'a(ii)': all(near(abs(t**(j+1)-t**j), abs(t)**j*abs(t-1)) for t in T for j in (0, 2, 5)), 'a(iii)': mp.fsum(abs(b-a) for a, b in zip(P, P[1:])),
                'b(i)': all(near(area(t**j, t**(j+1)), abs(t)**(2*j+1)*mp.sin(mp.arg(t))/2) for t in T for j in (0, 1, 4)), 'b(ii)': rat(mp.fsum(area(a, b) for a, b in zip(P, P[1:]))),
                'c(i)': all(near(walk(t)[j], mp.fsum(t**i for i in range(j))) for t in T for j in (1, 3, 6)), 'c(ii)': all(near(walk(t)[-1], 1/(1-t)) for t in T), 'c(iii)': back(S[-1]), 'c(iv)': k, 'd': back(back_)}
    if route == 'rotations':
        f = lambda v: c_(g.f0.subs(z, sp.nsimplify(v)))
        lin_ = lambda a, b: (lambda v: a*v + b)
        fix = lambda h: h(mp.mpc(0))/(1 - (h(mp.mpc(1)) - h(mp.mpc(0))))
        p = fix(f)
        assert near(f(back(p)), p) and near(c_(g.a0), f(1) - f(0))
        T = [(mp.mpc('.4', '1.1'), mp.mpc(2, -1), mp.mpc(3, 1)), (mp.mpc(-1, '.3'), mp.mpc('.5', 2), mp.mpc(0, -2))]
        def after(a, b, s, n):
            for _ in range(n):
                s = a*s + b
            return s
        assert near(abs(c_(g.a1)), 1)
        a1, st, s, n = c_(g.a1), mp.mpc(3, -2), mp.mpc(3, -2), 0
        while True:
            s, n = a1*s + mp.mpc(1, 2), n + 1
            if abs(s - st) < 1e-15:
                break
        rot = lambda c, t: (lambda v: c + turn(v-c, t))
        h1, h2, c0 = N(g.h1), N(g.h2), c_(g.c0)
        two = lambda v: rot(c0, h2)(rot(mp.mpc(0), h1)(v))
        ang = mp.arg((two(mp.mpc(1)) - two(mp.mpc(0)))) % (2*mp.pi)
        shift = lambda v, al, c: rot(c, 2*mp.pi-al)(rot(mp.mpc(0), al)(v)) - v
        return {'a(i)': back(p), 'a(ii)': all(near(f(v) - p, turn(c_(v)-p, mp.pi/2*(1 if g.a0 == sp.I else -1))) for v in (1, 2+sp.I, -3*sp.I)), 'b(i)': Known(lambda a, b: b/(1-a) if near(a*(b/(1-a))+b, b/(1-a)) else mp.nan, [t[:2] for t in T]),
                'b(ii)': all(near(after(a, b, s, k), b/(1-a) + a**k*(s - b/(1-a))) for a, b, s in T for k in (0, 1, 4)), 'b(iii)': all(near(abs(after(u, t[1], t[2], k) - t[1]/(1-u)), abs(t[2] - t[1]/(1-u))) for u in [mp.expj(mp.mpf('1.3'))] for t in T for k in range(5)), 'b(iv)': n,
                'c(i)': all(near(rot(t[1], mp.mpf('.8'))(t[2]), mp.expj(mp.mpf('.8'))*(t[2]-t[1])+t[1]) for t in T), 'c(ii)': [ang, back(fix(two))], 'c(iii)': all(near(shift(mp.mpc(1, 1), al, c), shift(mp.mpc(-4, 2), al, c)) and abs(shift(mp.mpc(0), al, c)) > 1e-3 for al in (mp.mpf(1), mp.mpf('2.2')) for c in (mp.mpc(2, 1), mp.mpc(-1, 3)))}
    def centre(u, v, inside, k=4):
        m, h = (u+v)/2, abs(u-v)/2*mp.cot(mp.pi/k)
        d = v-u
        nrm = mp.mpc(-d.imag, d.real)/abs(d)
        side = (inside-u).real*nrm.real + (inside-u).imag*nrm.imag
        return m - nrm*h*(1 if side > 0 else -1)
    def quads(vs):
        mid = sum(vs)/4
        return [centre(vs[i], vs[(i+1) % 4], mid) for i in range(4)]
    vs = [c_(g[k]) for k in 'ABCD']
    T = [[mp.mpc(*map(mp.mpf, t)) for t in s] for s in ((('-1', '-1.2'), ('2.3', '-.7'), ('1.8', '2'), ('-.6', '1.5')), (('0', '0'), ('4', '1'), ('3', '3.5'), ('.5', '3')))]
    P = quads(vs)
    shoe = abs(mp.fsum(P[i].real*P[(i+1) % 4].imag - P[i].imag*P[(i+1) % 4].real for i in range(4)))/2
    form = lambda a, b, c, d: (c+d-a-b)/2 + mp.mpc(0, 1)*(b+c-a-d)/2
    w = mp.expjpi(mp.mpf(2)/3)
    ok2 = ok3 = True
    for t in T:
        a, b, c = t[:3]
        u = -w*a - w*w*b
        ok2 &= near(abs(u-a), abs(a-b)) and near(abs(u-b), abs(a-b))
        G = [centre(*e, (a+b+c)/3, 3) for e in ((a, b), (b, c), (c, a))]
        ok3 &= near(abs(G[0]-G[1]), abs(G[1]-G[2])) and near(abs(G[0]-G[2]), abs(G[1]-G[2])) and near(G[0], ((1-w*w)*a+(1-w)*b)/3) and near(G[1], ((1-w*w)*b+(1-w)*c)/3)
    qs = [quads(t) for t in T]
    return {'a(i)': all(near(q[0], (t[0]+t[1])/2 + mp.mpc(0, 1)*(t[0]-t[1])/2) for q, t in zip(qs, T)), 'a(ii)': back(P[0]), 'b(i)': all(near(q[2]-q[0], form(*t)) for q, t in zip(qs, T)), 'b(ii)': all(near(q[3]-q[1], mp.mpc(0, 1)*(q[2]-q[0])) for q in qs),
            'b(iii)': all(near(abs(q[3]-q[1]), abs(q[2]-q[0])) for q in qs), 'c': rat(shoe), 'd(i)': abs(1+w+w*w) < 1e-20, 'd(ii)': ok2, 'd(iii)': ok3}


@verifier('p3.space')
def space(g, route):
    O = (0, 0, 0)
    if route == 'tetrahedra':
        def volume(P):
            M = mp.matrix(5, 5)
            for i in range(4):
                M[i, 4] = M[4, i] = 1
                for j in range(4):
                    M[i, j] = gap(P[i], P[j])**2
            return mp.sqrt(abs(mp.det(M)/288))
        area = lambda a, b, c: heron(gap(a, b), gap(b, c), gap(c, a))
        A, B, C = g.A, g.B, g.C
        T = [((2, 0, 0), (0, 3, 0), (0, 0, 5)), ((1, 0, 0), (0, 4, 0), (0, 0, 2))]
        V, K = volume([O, A, B, C]), area(A, B, C)
        L = [N(g[f'L{i}']) for i in range(3)]
        q = bracket(lambda q: (2*L[0]/q)*(2*L[1]/q) - 2*L[2], mp.mpf('.2'), mp.mpf(60))
        corner = volume([O, (2*L[0]/q, 0, 0), (0, q, 0), (0, 0, 2*L[1]/q)])
        G = [((1, 2, -1), (3, 0, 2), (1, 1, 4)), ((2, -1, 5), (0, 3, 1), (-2, 2, 2))]
        det = lambda a, b, c: abs(mp.det(mp.matrix([[N(k) for k in v] for v in (a, b, c)])))
        return {'a(i)': all(near(4*area(O, a, b)**2, size(a)**2*size(b)**2 - N(dot(a, b))**2) for a, b, _ in G), 'a(ii)': area(O, A, B), 'b(i)': all(near(volume([O, *t]), det(*t)/6) for t in G), 'b(ii)': rat(V), 'b(iii)': 3*V/K,
                'c(i)': all(near(area(*t), mp.sqrt((p*q_)**2+(q_*r)**2+(r*p)**2)/2) for t in T for p, q_, r in [(t[0][0], t[1][1], t[2][2])]), 'c(ii)': all(near(area(*t)**2, mp.fsum(area(O, a, b)**2 for a, b in itertools.combinations(t, 2))) for t in T),
                'c(iii)': all(near((area(*t)/(3*volume([O, *t])))**2, mp.fsum(1/size(e)**2 for e in t)) for t in T), 'c(iv)': corner}
    if route == 'closest_approach':
        A, B, u, v = g.A, g.B, g.u, g.v
        def nearest(A, u, B, v):
            M = mp.matrix([[N(u[i]), -N(v[i])] for i in range(3)])
            s = mp.lu_solve(M.T*M, M.T*mp.matrix([N(B[i]-A[i]) for i in range(3)]))
            return gap([N(A[i])+s[0]*N(u[i]) for i in range(3)], [N(B[i])+s[1]*N(v[i]) for i in range(3)])
        cr = [sp.det(sp.Matrix([[u[i], u[j]], [v[i], v[j]]])) for i, j in ((1, 2), (2, 0), (0, 1))]
        assert dot(cr, u) == 0 == dot(cr, v)
        sk = nearest(A, u, B, v)
        form = lambda A, u, B, v: abs(N(sp.Matrix([sub(B, A), u, v]).det()))/mp.sqrt(size(u)**2*size(v)**2 - N(dot(u, v))**2)
        T = [((1, 2, 0), (1, 0, 2), (4, 4, 1), (0, 1, -1)), ((0, 0, 3), (2, 1, 1), (5, -1, 2), (1, -1, 3))]
        any_ = lambda A, u, B, v: all(gap(along(A, u, a), along(B, v, b)) >= nearest(A, u, B, v) for a in (-2, 0, F(1, 3), 4) for b in (-3, F(1, 2), 2))
        far = lambda t: gap([N(A[i])+t*N(u[i]) for i in range(3)], [N(B[i])+t*N(v[i]) for i in range(3)])**2
        f0, f1, f2 = [far(mp.mpf(i)) for i in range(3)]
        t0 = (3*f0 - 4*f1 + f2)/(2*(f0 - 2*f1 + f2))
        i0 = next(i for i in range(3) if g.vk[i].free_symbols)
        i, j = [m for m in range(3) if m != i0]
        a, b = sp.symbols('a b')
        s, = sp.linsolve([A[m] + a*u[m] - B[m] - b*g.vk[m] for m in (i, j)], [a, b])
        k = (A[i0] + s[0]*u[i0] - B[i0])/s[1]
        return {'a(i)': sk > 1e-6 and any(cr), 'a(ii)': tuple(cr), 'b(i)': all(near(form(*t), nearest(*t)) for t in T), 'b(ii)': all(any_(*t) for t in T), 'b(iii)': sk, 'c(i)': rat(t0), 'c(ii)': mp.sqrt(far(t0)) if mp.sqrt(far(t0)) > sk else mp.nan, 'd': k}
    n, d, Q = coef(g.n), g.d, g.Q
    def drop(n, d, Q):
        i = max(range(3), key=lambda k: abs(n[k]))
        i1, i2 = [k for k in range(3) if k != i]
        a, b = sp.symbols('a b')
        P = [0, 0, 0]
        P[i1], P[i2] = a, b
        P[i] = (d - n[i1]*a - n[i2]*b)/sp.sympify(n[i])
        D = sum((P[k]-Q[k])**2 for k in range(3))
        s = sp.solve([sp.diff(D, a), sp.diff(D, b)], [a, b])
        return tuple(sp.sympify(c).subs(s) for c in P)
    away = lambda n, d, Q: gap(drop(n, d, Q), Q)
    Fo = drop(n, d, Q)
    e = next(v for v in ((n[1], -n[0], 0), (0, n[2], -n[1])) if any(v))
    rim = bracket(lambda t: gap([N(Fo[i])+t*N(e[i])/size(e) for i in range(3)], Q) - N(g.R), mp.mpf(0), N(g.R)*2)
    n1, n2, k = coef(g.n1), coef(g.n2), g.kk
    lhs = lambda n, P: sum(N(a)*b for a, b in zip(n, P))
    def through(want0):
        pts = []
        for a, b in ((0, 1), (1, 0), (-1, 2), (2, 3), (1, -2), (3, 1)):
            for ax in range(3):
                at = lambda t: [t if i == ax else (a if i == (ax+1) % 3 else b) for i in range(3)]
                h = lambda t, s=(1 if want0 else -1): lhs(n1, at(t)) - N(k) - s*(lhs(n2, at(t)) - N(k))
                if abs(h(mp.mpf(1)) - h(mp.mpf(0))) > 1e-9:
                    t = -h(mp.mpf(0))/(h(mp.mpf(1)) - h(mp.mpf(0)))
                    pts.append([rat(c) for c in at(t)])
                    assert near(abs(lhs(n1, at(t)) - N(k))/size(n1), abs(lhs(n2, at(t)) - N(k))/size(n2))
        for tr in itertools.combinations(pts, 3):
            M = sp.Matrix([[*X, 1], *[[*q, 1] for q in tr]])
            E = sp.expand(M.det())
            if E.free_symbols:
                return E
    e1, e2 = through(True), through(False)
    assert e1.subs(dict(zip(X, O))) == 0 != e2.subs(dict(zip(X, O)))
    en, dd = coef(g.e), g.dd
    ins = lambda n, d: bracket(lambda s: away_num(n, d, (s, s, s)) - s, mp.mpf(0), N(d)/mp.fsum(N(c) for c in n))
    away_num = lambda n, d, P: abs(lhs(n, P) - N(d))/size(n)
    T = [((1, 2, 3), 7, (2, -1, 4)), ((2, -1, 1), -3, (0, 5, 1))]
    prf = lambda m, n: abs(dot(sub(m, n), [a+b for a, b in zip(m, n)])) == 0
    return {'a(i)': Fo, 'a(ii)': all(near(away(*t), away_num(*t)) for t in T), 'a(iii)': rim, 'b(i)': [e1, e2], 'b(ii)': prf(n1, n2) and prf((1, 4, 8), (4, -4, 7)), 'c(i)': all(near(away((1, 0, 0), 0, (s, s, s)), s) for s in (1, F(5, 2))),
            'c(ii)': all(near(ins(n_, d_), d_/(sum(n_)+size(n_))) for n_, d_ in (((1, 2, 3), 5), ((4, 1, 1), 9))), 'c(iii)': ins(en, dd)}


@verifier('p3.chance_models')
def chance_models(g, route):
    if route == 'largest_value':
        assert 0 < g.c < 1 and 0 < g.p < 1
        cdf = lambda n, t: mp.fprod(quad(lambda s: mp.mpf(1), 0, t, 2) for _ in range(n))
        surv = lambda n, t: mp.quad(lambda s: 1 - s**n, [0, t])
        mean = lambda n: surv(n, 1)
        mean2 = lambda n: mp.quad(lambda s: 2*s*(1 - s**n), [0, 1])
        var = lambda n: mean2(n) - mean(n)**2
        low = lambda n: mp.quad(lambda s: (1-s)**n, [0, 1])
        n = 1
        while 1 - N(g.c)**n <= N(g.p):
            n += 1
        S = [N(v) for v in g.S]
        J = [mp.mpf(j) for j in (1, 2, 5)]
        return {'a(i)': all(near(cdf(j, t), t**j) for j in (1, 3) for t in (mp.mpf('.3'), mp.mpf('.8'))), 'a(ii)': Known(lambda n, t: mp.diff(lambda s: s**n, t), [(mp.mpf(2), mp.mpf('.3')), (mp.mpf(5), mp.mpf('.7')), (mp.mpf(3), mp.mpf('.9'))]), 'a(iii)': all(near(mean(j), j/(j+1)) for j in J),
                'a(iv)': all(near(var(j), j/((j+1)**2*(j+2))) for j in J), 'a(v)': n, 'b(i)': all(near(1-(1-t)**j, mp.quad(lambda s: j*(1-s)**(j-1), [0, t])) for j in (1, 4) for t in (mp.mpf('.2'), mp.mpf('.6'))), 'b(ii)': Known(low, J),
                'c(i)': all(near(mp.quad(lambda s: 1-(s/7)**j, [0, 7]), 7*j/(j+1)) for j in J), 'c(ii)': max(S)/mean(mp.mpf(len(S))), 'c(iii)': Known(lambda k, n: k*k*var(n)/mean(n)**2, [(mp.mpf(2), mp.mpf(3)), (mp.mpf(5), mp.mpf(1)), (mp.mpf('1.5'), mp.mpf(6))]),
                'c(iv)': all(var(j)/mean(j)**2 < 1/(3*j) for j in map(mp.mpf, range(2, 9)))}
    if route == 'shared_birthdays':
        assert 0 < g.p1 < 1 and 0 < g.p2 < 1
        none = lambda n, N_: mp.mpf(math.perm(N_, n))/mp.mpf(N_)**n
        brute = lambda n, N_: F(sum(1 for t in itertools.product(range(N_), repeat=n) if len(set(t)) == n), N_**n)
        prod = lambda n, N_: mp.fprod(1 - mp.mpf(j)/N_ for j in range(1, n))
        n1 = next(n for n in range(2, 2000) if 1 - none(n, int(g.N1)) > N(g.p1))
        lim = lambda n, N_: mp.exp(-mp.mpf(n*(n-1))/(2*N_))
        n2 = next(n for n in range(2, 5000) if 1 - lim(n, int(g.N2)) >= N(g.p2))
        true2 = next(n for n in range(2, 5000) if 1 - none(n, int(g.N2)) >= N(g.p2))
        pairs = lambda n, N_: F(sum(sum(1 for a, b in itertools.combinations(t, 2) if a == b) for t in itertools.product(range(N_), repeat=n)), N_**n)
        n3 = next(n for n in range(2, 2000) if F(math.comb(n, 2), int(g.N3)) > 1)
        h = lambda t: mp.e**-t + t - 1
        S = [mp.mpf(s) for s in ('.1', '.7', '2', '6')]
        return {'a(i)': 1 - none(int(g.n0), int(g.N0)), 'a(ii)': all(near(prod(n, M), N(brute(n, M))) for n, M in ((3, 5), (4, 6))), 'a(iii)': n1, 'b(i)': all(mp.diff(h, s) > 0 and h(s) > 0 for s in S) and h(0) == 0, 'b(ii)': all(none(n, M) <= lim(n, M) for n in (2, 5, 9, 20) for M in (20, 50, 365)),
                'b(iii)': n2, 'b(iv)': true2 <= n2, 'c(i)': Table({(n, M): pairs(n, M) for n, M in ((2, 4), (3, 4), (4, 3), (3, 6))}), 'c(ii)': n3}
    face = range(int(g.lo), int(g.hi)+1)
    s = len(face)
    assert 0 < g.tg < 1
    val = [F(0)]
    for _ in range(3):
        val.append(sum(max(F(k), val[-1]) for k in face)/s)
    step = lambda v: mp.quad(lambda t: max(t, v), [0, v, 1])
    V = [mp.mpf(0)]
    while len(V) < 13:
        V.append(step(V[-1]))
    n, v = 0, mp.mpf(0)
    while v <= N(g.tg):
        v, n = step(v), n + 1
    d = [1 - t for t in V]
    far = mp.mpf('.5')
    for _ in range(4000):
        far = far + (1-far)*(1-far)/2
    assert val[2] == g.E2 and mp.mpf('.999') < far < 1
    r = range(1, 12)
    return {'a(i)': val[1], 'a(ii)': all((k > val[1]) == (max(F(k), val[1]) == k and k != val[1]) for k in face), 'a(iii)': val[3], 'b(i)': all(near(V[i+1], (1+V[i]**2)/2) for i in r), 'b(ii)': all(t < 1 for t in V), 'b(iii)': all(near(V[i+1]-V[i], (1-V[i])**2/2) for i in r),
            'b(iv)': sp.Integer(int(mp.nint(far))), 'c(i)': all(near(d[i+1], d[i]*(1-d[i]/2)) for i in r), 'c(ii)': all(near(1/d[i+1]-1/d[i], 1/(2-d[i])) and 1/d[i+1] > 1/d[i]+mp.mpf('.5') for i in r),
            'c(iii)': all(V[i] >= 1 - mp.mpf(2)/(i+3) - mp.mpf(10)**-25 for i in r), 'c(iv)': n}


class Table:
    def __init__(self, d):
        self.d = d

    def agrees_with(self, e):
        n, M = sp.symbols('n N')
        return e.free_symbols == {n, M} and all(sp.nsimplify(e.subs({n: a, M: b})) == v for (a, b), v in self.d.items())
