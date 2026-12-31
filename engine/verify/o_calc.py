import itertools
import math
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .a_short2 import quantile, binom_table
from .i_calculator import N, fn
from .j_exact import rat

x, y, n, k, t, h = sp.symbols('x y n k t h')
H_ = mp.mpf('1e-8')
quad = mp.quad
slope = lambda f, s: (f(s-2*H_)-8*f(s-H_)+8*f(s+H_)-f(s+2*H_))/(12*H_)
pc = lambda v: N(v)/100


def peak(f, a, b):
    for _ in range(70):
        u, v = a+(b-a)/3, b-(b-a)/3
        a, b = (u, b) if f(u) < f(v) else (a, v)
    m, d = (a+b)/2, mp.mpf('1e-6')
    p, q, r = f(m-d), f(m), f(m+d)
    return m+d*(p-r)/(2*(p-2*q+r))


@verifier('calc.implicit_study')
def implicit_study(g, route):
    if route == 'closed_curve':

        def up(s):
            c = [N(v) for v in sp.Poly((g.C-g.K).subs(x, sp.Float(str(s), 40)), y).all_coeffs()]
            D = c[1]**2-4*c[0]*c[2]
            return (-c[1]+mp.sqrt(D))/(2*c[0])
        p = N(g.p)
        w = up(p)
        gr = slope(up, p)
        lim = 1
        while True:
            c = sp.Poly((g.C-g.K).subs(x, lim), y).all_coeffs()
            if c[1]**2-4*c[0]*c[2] <= 0:
                break
            lim += 1
        ok = lambda s: (lambda c: c[1]**2-4*c[0]*c[2] >= 0)([N(v) for v in sp.Poly((g.C-g.K).subs(x, sp.Float(str(s), 40)), y).all_coeffs()])
        e = bracket(lambda s: 1 if ok(s) else -1, mp.mpf(lim-1), mp.mpf(lim)) if not ok(lim) else mp.mpf(lim)
        e *= mp.mpf('.999999')
        xt = peak(up, -e, e)
        yt = up(xt)
        d = sp.lambdify((x, y), g.d, 'mpmath')
        same = all(abs(d(s, up(s))-slope(up, s)) < 1e-9*(1+abs(d(s, up(s)))) for s in (e*mp.mpf('-.6'), e*mp.mpf('.13'), e*mp.mpf('.7')))
        dist = lambda s: mp.hypot(p+N(g.v)*s, up(p+N(g.v)*s))
        return {'a': same, 'b': [(xt, yt), (-xt, -yt)], 'c': w, 'd': -1/gr, 'e': slope(dist, mp.mpf(0))}
    if route == 'cone_tank':
        R, H, a = N(g.R), N(g.H), N(g.a)
        vol = lambda d: quad(lambda s: mp.pi*(R*s/H)**2, [0, d])
        depth = lambda s: mp.cbrt(3*a*s/mp.pi*(H/R)**2)
        h0 = N(g.h0)
        T0 = vol(h0)/a
        assert abs(depth(T0)-h0) < 1e-12
        wet = lambda s: quad(lambda z: 2*mp.pi*R*z/H*mp.sqrt(1+(R/H)**2), [0, depth(s)])
        return {'a': all(abs(vol(d)-N(g.V.subs(h, d))) < 1e-12*vol(d) for d in (mp.mpf(3), mp.mpf(17))), 'b': slope(depth, T0), 'c': T0, 'd': slope(wet, T0),
                'e': bracket(lambda s: N(g.cc)*mp.sqrt(s)-a, mp.mpf('.1'), H)}
    a, d = N(g.a), N(g.d)
    th = lambda s: mp.atan2(a*s*s, d)
    w = fn(g.w, t)
    tm = peak(lambda s: slope(th, s), mp.mpf('.2'), mp.mpf(20))
    tm = bracket(lambda s: w(s+mp.mpf('1e-9'))-w(s-mp.mpf('1e-9')), tm*mp.mpf('.8'), tm*mp.mpf('1.2'))
    return {'a': all(abs(slope(th, s)-w(s)) < 1e-10 for s in (mp.mpf(1), mp.mpf('3.7'), mp.mpf(11))), 'b': slope(th, N(g.t1)), 'c': [tm, th(tm)],
            'd': slope(lambda s: mp.hypot(d, a*s*s), N(g.t1)), 'e': bracket(lambda s: th(s)-N(g.al), mp.mpf('.1'), mp.mpf(200))}


def tail(N_, p, k_):
    return sum(binom_table(N_, p)[k_:])


@verifier('stat.mixed_study')
def mixed_study(g, route):
    if route == 'quality':
        z1, z2 = quantile(pc(g.p1)), quantile(1-pc(g.p2))
        a, b = N(g.a), N(g.b)
        m, s = mp.lu_solve(mp.matrix([[1, z1], [1, z2]]), mp.matrix([a, b]))
        p = 1-pc(g.p1)-pc(g.p2)
        A = tail(int(g.N), p, int(g.kk))
        i, none = 0, mp.mpf(1)
        while 1-none <= N(g.g):
            none, i = none*p, i+1
        return {'a': [m, s], 'b': A, 'c': binom_table(int(g.N), p)[int(g.N)]/A, 'd': i}
    if route == 'two_machines':
        w = pc(g.sh)
        c = N(g.c)
        lf = lambda m, s: 1-tail_norm((c-m)/s)
        pa, pb = lf(N(g.m1), N(g.s1)), lf(N(g.m2), N(g.s2))
        T = w*pa+(1-w)*pb
        return {'a': T, 'b': 1-w*pa/T, 'c': sum(binom_table(int(g.N), T)[:int(g.kk)+1]),
                'd': bracket(lambda m: w*lf(m, N(g.s1))+(1-w)*pb-pc(g.w), N(g.m1)-5, N(g.m1)+60)}
    p, s, f = pc(g.p), pc(g.s), pc(g.f)
    J = {(i, a, b): (p if i else 1-p)*((s if a else 1-s)*(s if b else 1-s) if i else (f if a else 1-f)*(f if b else 1-f)) for i in (0, 1) for a in (0, 1) for b in (0, 1)}
    pr = lambda c: sum(v for q, v in J.items() if c(*q))
    pos = pr(lambda i, a, b: a)
    u = bracket(lambda v: v*s/(v*s+(1-v)*f)-N(g.g), mp.mpf('1e-6'), 1-mp.mpf('1e-6'))
    return {'a': pos, 'b': pr(lambda i, a, b: i and a)/pos, 'c': pr(lambda i, a, b: i and a and b)/pr(lambda i, a, b: a and b), 'd': tail(int(g.N), pos, int(g.kk)), 'e': u}


def tail_norm(z):
    d = lambda s: mp.exp(-s*s/2)/mp.sqrt(2*mp.pi)
    return mp.mpf(1)/2-quad(d, [0, z])


@verifier('calc.volume_study')
def volume_study(g, route):
    if route == 'bowl':
        f, w = fn(g.f), N(g.w)
        top = f(w)
        X = lambda d: bracket(lambda s: f(s)-d, mp.mpf(0)-mp.mpf('.01'), w+1)
        shell = lambda d: quad(lambda s: 2*mp.pi*s*(d-f(s)), [0, X(d)])
        full = shell(top)
        a = lambda d: N(g.c2)*mp.pi*quad(lambda s: mp.log(s+1)**2, [0, d])
        half = bracket(lambda d: shell(d)-full/2, top*mp.mpf('.1'), top)
        h0 = N(g.h0)
        return {'a': all(abs(a(d)-shell(d)) < 1e-10*a(d) for d in (top/3, top)), 'b': full, 'c': half, 'd': N(g.a)/slope(shell, h0), 'e': full/N(g.a)}
    if route == 'between_curves':
        f, v = fn(g.f), fn(g.g)
        X = bracket(lambda s: f(s)-v(s), mp.mpf('.5'), mp.mpf(60))
        m = peak(f, mp.mpf(0), mp.mpf(30))
        m2 = peak(lambda s: f(s)-v(s), mp.mpf(0), X)
        a, b = mp.matrix([1, slope(f, X)]), mp.matrix([1, slope(v, X)])
        an = mp.degrees(mp.acos(abs(a[0]*b[0]+a[1]*b[1])/mp.norm(a)/mp.norm(b)))
        P = [0, X/3, X]
        return {'a': (rat(mp.nint(m*10**6)/10**6), f(m)), 'b': X, 'c': quad(lambda s: f(s)-v(s), P), 'd': mp.pi*(quad(lambda s: f(s)**2, P)-quad(lambda s: v(s)**2, P)), 'e': f(m2)-v(m2), 'f': an}
    R = N(g.R)
    w2 = lambda s: N(g.R2)-(s-R)**2
    V = lambda d: mp.pi*quad(w2, [0, d])
    full = V(2*R)
    drill = lambda a: 2*mp.pi*quad(lambda s: 2*s*mp.sqrt(R*R-s*s), [a, (a+R)/2, R])
    return {'a': all(abs(V(d)-N(g.V.subs(h, d))) < 1e-9 for d in (R/2, R*mp.mpf('1.7'))), 'b': bracket(lambda d: V(d)-full*pc(g.pc), mp.mpf(0), 2*R), 'c': N(g.a)/(mp.pi*w2(N(g.h0))),
            'd': all(abs(drill(a)-4*mp.pi/3*(R*R-a*a)**mp.mpf(1.5)) < 1e-6 for a in (R/4, R*mp.mpf('.7'))),
            'e': R*mp.sqrt(1-bracket(lambda u: u**3-(1-pc(g.hx)), mp.mpf(0), mp.mpf(1))**2)}


@verifier('alg.counting_study')
def counting_study(g, route):
    if route == 'team':
        a, b, m = int(g.a), int(g.b), int(g.m)
        teams = list(itertools.combinations(range(a+b), m))
        two = sum(1 for c in teams if sum(v < a for v in c) >= 2)
        apart = sum(1 for c in teams if not (0 in c and a in c))
        i, j = int(g.i), int(g.j)
        line = sum(1 for w in itertools.combinations(range(i+j), i) if w[-1]-w[0] == i-1)*math.factorial(i)*math.factorial(j)
        return {'a': len(teams), 'b': two, 'c': apart, 'd': line, 'e': tail(int(g.N), mp.mpf(two)/len(teams), int(g.kk))}
    if route == 'codes':
        m, L = int(g.m), int(g.L)
        A = list(itertools.permutations(range(1, m+1), L))
        d1, d2 = int(g.d1), int(g.d2)
        both = [c for c in A if d1 in c and d2 in c]
        near = sum(1 for c in both if abs(c.index(d1)-c.index(d2)) == 1)
        up = sum(1 for c in A if list(c) == sorted(c))
        i, none = 0, mp.mpf(1)
        while 1-none <= N(g.g):
            none, i = none*(1-mp.mpf(up)/len(A)), i+1
        return {'a': len(A), 'b': sum(1 for c in A if c[-1] % 2 == 0), 'c': up, 'd': len(both), 'e': mp.mpf(near)/len(both), 'f': i}
    (c, d), (a, b) = [tuple(map(int, v)) for v in (g.A, g.B)]
    allp = [w for w in itertools.combinations(range(a+b), a)]
    thru = sum(1 for w in allp if sum(v < c+d for v in w) == c)
    st = {(0, 0): mp.mpf(1)}
    p = N(g.p)
    for _ in range(a+b):
        nx = {}
        for (u, v), q in st.items():
            nx[u+1, v] = nx.get((u+1, v), 0)+q*p
            nx[u, v+1] = nx.get((u, v+1), 0)+q*(1-p)
        st = nx
    return {'a': len(allp), 'b': len(allp)-thru, 'c': st[a, b], 'd': mp.mpf(thru)/len(allp), 'e': all(sum(math.comb(m, r)**2 for r in range(m+1)) == math.comb(2*m, m) for m in range(1, 25))}


@verifier('func.growth_study')
def growth_study(g, route):
    if route == 'logistic':
        f = sp.lambdify((t, k), g.N, 'mpmath')
        kv = bracket(lambda s: f(N(g.t1), s)-N(g.N1), mp.mpf('.01'), mp.mpf(3))
        F = lambda s: f(s, kv)
        lim = F(mp.mpf(4000))
        L = N(g.L)
        ok = all(abs(slope(F, s)-kv/L*F(s)*(L-F(s))) < 1e-6 for s in (mp.mpf(1), mp.mpf(6)))
        top = peak(lambda s: slope(F, s), mp.mpf('.1'), 40/kv/4)
        return {'a': [F(mp.mpf(0)), rat(lim)], 'b': kv, 'c': bracket(lambda s: F(s)-lim*pc(g.pc), mp.mpf(0), 60/kv), 'd': ok, 'e': slope(F, top)}
    if route == 'doses':
        D, u = N(g.D), 1-pc(g.pc)

        def A(m, w=u):
            v = mp.mpf(0)
            for _ in range(m):
                v = v*w+D
            return v
        far = A(1500)
        i = 1
        while A(i) <= far*pc(g.lv):
            i += 1
        kv = bracket(lambda s: mp.exp(-s*N(g.T))-u, mp.mpf('.0001'), mp.mpf(3))
        gap = bracket(lambda s: D/(1-mp.exp(-kv*s))-N(g.mx), mp.mpf('.1'), mp.mpf(400))
        assert abs(A(3000, mp.exp(-kv*gap))-N(g.mx)) < 1e-6
        return {'a': A(3), 'b': all(abs(A(m)-N(g.lim)*(1-N(g.U)**m)) < 1e-9 for m in range(1, 20)), 'c': i, 'd': [kv, bracket(lambda s: mp.exp(-kv*s)-mp.mpf(1)/2, mp.mpf('.01'), mp.mpf(2000))], 'e': gap}
    P, Q = fn(g.P, t), fn(g.Q, t)
    X = scan(lambda s: P(s)-Q(s), 0, 80)
    assert len(X) == 1
    top = peak(lambda s: Q(s)-P(s), mp.mpf(0), X[0])
    y0, y1 = P(mp.mpf(0)), P(mp.mpf(1))
    G = mp.log(y1/y0)
    v3 = N(g.t3)
    return {'a': (y1/y0-1)*100, 'b': X[0], 'c': [Q(top)-P(top), top], 'd': quad(P, [0, N(g.t2)])/N(g.t2), 'e': sp.log(x/rat(y0))/rat(G, 400), 'f': (P(v3)-Q(mp.mpf(0)))/v3}
