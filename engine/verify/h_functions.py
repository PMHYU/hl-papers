import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan
from .e_calculus import N, fn, near, quad, rat
from .g_analysis import Known

x, p = sp.symbols('x p')
F = sp.Rational
D = mp.diff
H = mp.mpf('.5')
PTS = [mp.mpf(v) for v in ('-1.7', '-.4', '.3', '1.1', '2.6')]


@verifier('p3.exponential_functions')
def exponential_functions(g, route):
    if route == 'matching_pair':
        C, S = lambda t: (mp.e**t + mp.e**-t)/2, lambda t: (mp.e**t - mp.e**-t)/2
        low = bracket(lambda t: D(C, t), mp.mpf('-1.3'), mp.mpf('2.1'))
        eq = lambda t: N(g.A1 if 'A1' in g else 1)*C(2*t) + N(g.B1)*C(t) + N(g.D1)
        a, b = N(g.aa), N(g.bb)
        chain = lambda t, a: a*C(t/a)
        ln_ = lambda a, b: quad(lambda t: mp.sqrt(1 + D(lambda s: chain(s, a), t)**2), -b, b)
        return {'a(i)': all(near(C(-t), C(t)) and near(S(-t), -S(t)) for t in PTS), 'a(ii)': all(near(C(t)**2 - S(t)**2, 1) for t in PTS), 'a(iii)': (rat(low), rat(C(low))) if all(near(D(C, t), S(t)) and near(D(S, t), C(t)) for t in PTS) and C(low+1) > C(low) < C(low-1) else mp.nan,
                'b(i)': all(near(C(2*t), 2*C(t)**2 - 1) for t in PTS), 'b(ii)': [scan(eq, -6, 6)], 'c(i)': all(near(S(mp.log(t + mp.sqrt(t*t+1))), t) for t in PTS), 'c(ii)': quad(lambda t: 1/mp.sqrt(t*t+1), 0, N(g.w), 15),
                'd(i)': all(near(ln_(mp.mpf(u), mp.mpf(v)), 2*u*S(mp.mpf(v)/u), 1e-9) for u, v in ((3, 2), (7, 11))), 'd(ii)': a*quad(lambda t: mp.sqrt(1 + D(lambda s: chain(s, a), a*t)**2), -b/a, b/a)}
    if route == 'addition_rules':
        m, v = N(g.m), N(g.v)
        f = lambda t: v**(t/m)
        G = lambda t: N(g.w)*mp.log(t)/mp.log(N(g.G1))
        mm, c = N(g.mm), N(g.c)
        h = lambda t: mp.tan(mm*t)
        X = quad(lambda u: 1/(mm*(1+u*u)), 0, c, 9)
        add = lambda a, b: (a+b)/(1-a*b)
        ok = lambda fun, op, pts: all(near(fun(a+b), op(fun(a), fun(b))) for a in pts for b in pts)
        sm = [mp.mpf(s)/(7*mm) for s in ('-2.1', '.4', '1.3')]
        return {'a(i)': [t for t in (0, 1) if t*t == t and t != 0] == [1], 'a(ii)': all(f(t) > 0 and near(f(t), f(t/2)**2) and near(f(t)*f(-t), 1) for t in PTS), 'b(i)': all(near(D(f, t), D(f, 0)*f(t)) for t in PTS) and ok(f, lambda a, b: a*b, PTS), 'b(ii)': all(near(f(t), mp.exp(D(f, 0)*t)) for t in PTS),
                'b(iii)': D(f, 0), 'c(i)': near(G(mp.mpf(1)), 0) and all(near(G(a*b), G(a)+G(b)) for a in (2, 3, 7) for b in (H, 5)), 'c(ii)': all(near(D(G, t)*t, D(G, 1)) for t in (H, mp.mpf(3), mp.mpf(8))), 'c(iii)': rat(G(N(g.G2))),
                'd(i)': ok(h, add, sm) and near(D(h, 0), mm) and all(near(D(h, t), mm*(1+h(t)**2)) for t in sm), 'd(ii)': [Known(h, sm), X]}
    L = lambda t: 1/(1 + mp.e**-t)
    inv = lambda s: bracket(lambda t: L(t) - s, mp.mpf(-60), mp.mpf(60))
    u1, u2 = inv(N(g.p1)), inv(N(g.p2))
    a, b = mp.lu_solve(mp.matrix([[N(g.x1), 1], [N(g.x2), 1]]), mp.matrix([u1, u2]))
    model = lambda t: L(a*t + b)
    infl = bracket(lambda t: D(L, t, 2), mp.mpf('-1.2'), mp.mpf('1.7'))
    reach = bracket(lambda t: model(t) - N(g.lv), mp.mpf(-100), mp.mpf(400))
    steep = max(D(model, t) for t in scan(lambda t: D(model, t, 2)/a**2, -b/a - 3/a, -b/a + 4/a, 60))
    w = mp.log(N(g.nn))
    return {'a(i)': all(near(D(L, t), L(t)*(1-L(t))) for t in PTS), 'a(ii)': all(near(L(t)+L(-t), 1) for t in PTS), 'a(iii)': (rat(infl), rat(L(infl))) if all(near(D(L, t, 2), D(L, t)*(1-2*L(t)), 1e-9) for t in PTS) else mp.nan, 'b(i)': Known(inv, [mp.mpf(s) for s in ('.12', '.4', '.77')]),
            'b(ii)': [a, b], 'b(iii)': reach, 'b(iv)': steep, 'c(i)': all(near(D(lambda s: mp.log(1+mp.e**s), t), L(t)) for t in PTS), 'c(ii)': mp.quad(lambda t: 1-L(t), [0, 2, 5, 12, 30, 80]), 'd': rat(quad(lambda t: D(L, t), -w, w, 15))}


@verifier('p3.areas')
def areas(g, route):
    if route == 'power_curves':
        n, a, M = int(g.N), N(g.A), int(g.M)
        assert 0 < g.lv < 1
        U = lambda n, a: quad(lambda t: t**n, 0, a, 5)
        W = lambda n, a: quad(lambda t: a**n - t**n, 0, a, 5)
        Vu = lambda n, a: mp.pi*quad(lambda t: t**(2*n), 0, a, 5)
        Vw = lambda n, a: mp.pi*mp.quad(lambda s: s**2*n*s**(n-1), [0, a/2, a])
        shells = lambda n, a: 2*mp.pi*mp.quad(lambda s: s*(a**n - s**n), [0, a/2, a])
        same = bracket(lambda t: (Vu(M, t) - Vw(M, t))/t**(M+2), mp.mpf('.4'), mp.mpf(12))
        lens = lambda n: mp.quad(lambda s: n*s**(n-1)*(s - s**(n*n)), [0, H, 1])
        T = [(mp.mpf(2), mp.mpf('1.3')), (mp.mpf('3.5'), mp.mpf('.8')), (mp.mpf('1.5'), mp.mpf(2))]
        lv, j = N(g.lv), 2
        while F(j-1, j+1) <= F(g.lv):
            j += 1
        k = mp.mpf('1.7')
        fx = lambda n, t: k*t**n
        return {'a(i)': rat(U(n, a)), 'a(ii)': all(near(W(n_, a_), n_*U(n_, a_), 1e-8) for n_, a_ in T), 'b(i)': all(near(t*fx(n_, t), (n_+1)*quad(lambda s: fx(n_, s), 0, t, 6), 1e-8) for n_, t in T), 'b(ii)': all(near(t*D(lambda s: fx(n_, s), t), n_*fx(n_, t)) for n_, t in T),
                'b(iii)': Power(), 'c(i)': Known(lambda a_, n_: mp.pi*mp.quad(lambda t: t**(2*n_), [0, a_/2, a_]), [(mp.mpf('1.2'), mp.mpf(2)), (mp.mpf('.7'), mp.mpf(3)), (mp.mpf(2), mp.mpf(1))]),
                'c(ii)': all(near(shells(n_, a_), mp.pi*n_*a_**(n_+2)/(n_+2), 1e-8) for n_, a_ in T), 'c(iii)': same, 'd(i)': all(near(lens(mp.mpf(j_)), mp.mpf(j_-1)/(j_+1)) for j_ in (2, 3, 6)), 'd(ii)': j}
    if route == 'parabola_segments':
        sq = lambda t: t*t
        chord = lambda f, p, q: (lambda t: f(p) + (f(q)-f(p))*(t-p)/(q-p))
        seg = lambda f, p, q: quad(lambda t: chord(f, p, q)(t) - f(t), p, q, 3)
        tri = lambda f, p, q: abs((p-q)*(f((p+q)/2)-f(q)) - ((p+q)/2-q)*(f(p)-f(q)))/2
        T = [(mp.mpf(-1), mp.mpf(2)), (mp.mpf('.4'), mp.mpf('3.1')), (mp.mpf(-5), mp.mpf('-1.5'))]
        p, q = N(g.p), N(g.q)
        assert 0 < g.lv < 100 and p < q
        m = lambda P, Q: (P+Q)/2
        def cover(k):
            tot, ch = mp.mpf(0), [(mp.mpf(0), mp.mpf(1))]
            for _ in range(k):
                tot += sum(tri(sq, *c) for c in ch)
                ch = [c for a, b in ch for c in ((a, m(a, b)), (m(a, b), b))]
            return tot
        k = 1
        while cover(k)/seg(sq, 0, 1) <= N(g.lv)/100:
            k += 1
        ln_, cv = fn(g.ln), fn(g.cv)
        xs = scan(lambda t: ln_(t) - cv(t), -31, 31, 2000)
        gen = lambda t: 3*t*t - 2*t + 1
        return {'a(i)': rat(seg(sq, p, q)), 'a(ii)': all(near(seg(sq, *t), (t[1]-t[0])**3/6) for t in T), 'b(i)': all(near(D(sq, m(*t)), (sq(t[1])-sq(t[0]))/(t[1]-t[0])) for t in T),
                'b(ii)': all(near(chord(sq, *t)(m(*t)) - sq(m(*t)), (t[1]-t[0])**2/4) and near(tri(sq, *t), (t[1]-t[0])**3/8) for t in T), 'b(iii)': rat(seg(sq, p, q)/tri(sq, p, q)),
                'c(i)': all(near(tri(sq, t[0], m(*t)) + tri(sq, m(*t), t[1]), tri(sq, *t)/4) for t in T), 'c(ii)': Known(lambda K: K*seg(sq, 0, 1)/tri(sq, 0, 1), [mp.mpf(1), mp.mpf('2.5'), mp.mpf(7)]), 'c(iii)': k,
                'd(i)': all(near(seg(gen, *t), 3*(t[1]-t[0])**3/6) for t in T), 'd(ii)': rat(quad(lambda t: ln_(t)-cv(t), xs[0], xs[1])) if len(xs) == 2 else mp.nan}
    A = lambda p, b: mp.quad(lambda s: mp.e**(s*(1-p)), mp.linspace(0, mp.log(b), 9), method='gauss-legendre')
    V = lambda p, b: mp.pi*mp.quad(lambda s: mp.e**(s*(1-2*p)), mp.linspace(0, mp.log(b), 9), method='gauss-legendre')
    piece = lambda f, p, j: mp.quad(lambda s: mp.e**(s*(1-(p if f is A else 2*p))), [j, j+1])
    grows = lambda f, p: piece(f, p, 40) > piece(f, p, 0)*mp.mpf('.999')
    grid = [F(j, 20) for j in range(4, 41)]
    fin = lambda f: [e for e in grid if not grows(f, N(e))]
    fa, fv = fin(A), fin(V)
    edge = lambda s: grid[grid.index(s[0])-1]
    la, lv = edge(fa), edge(fv)
    lim = lambda f, p: f(p, mp.e**(60/(2*p-1 if f is V else p-1)))
    pv = bracket(lambda p: lim(V, p) - N(g.V0), mp.mpf('.55'), mp.mpf(12))
    b0 = N(g.b0)
    G = lambda b: 2*mp.pi*quad(lambda s: mp.sqrt(1 + D(lambda t: 1/t, mp.e**s)**2), 0, mp.log(b), 12)
    ex = lambda k: (mp.quad(lambda t: mp.e**(-k*t), [0, 1/k, 5/k, 20/k, 70/k]), mp.pi*mp.quad(lambda t: mp.e**(-2*k*t), [0, 1/k, 5/k, 20/k, 70/k]))
    rs = [ex(mp.mpf(k)) for k in (1, 3, 7)]
    P2 = [mp.mpf(s) for s in ('1.5', '2.2', '3.7')]
    return {'a(i)': Known(lambda b: A(1, b), [mp.mpf(2), mp.mpf(5), mp.mpf(11)]) if grows(A, 1) else mp.nan, 'a(ii)': [Known(lambda b: V(1, b), [mp.mpf(2), mp.mpf(5), mp.mpf(11)]), lim(V, mp.mpf(1))],
            'b(i)': all(near(A(p_, b), (1-b**(1-p_))/(p_-1)) for p_ in P2+[mp.mpf('.4')] for b in (3, 9)), 'b(ii)': [[(la, sp.oo)], Known(lambda p_: lim(A, p_), P2)], 'b(iii)': Known(lambda p_: lim(V, p_), P2+[mp.mpf('.8')]) if lv == F(1, 2) else mp.nan,
            'b(iv)': [[(lv, la)]], 'b(v)': pv, 'c(i)': G(b0), 'c(ii)': all(G(mp.mpf(b)) > 2*mp.pi*mp.log(b) for b in (2, 10, 1000)) and grows(A, 1), 'd': rs[0][1]/rs[0][0] if all(near(v/a, rs[0][1]/rs[0][0]) for a, v in rs) else mp.nan}


class Power:
    def agrees_with(self, e):
        k, n, X = sp.symbols('k n x')
        if not e.free_symbols == {k, n, X}:
            return False
        f = sp.lambdify((k, n, X), e, 'mpmath')
        T = [(mp.mpf('1.4'), mp.mpf(2), mp.mpf('1.2')), (mp.mpf(3), mp.mpf('.7'), mp.mpf('2.5')), (mp.mpf('.6'), mp.mpf(4), mp.mpf('.9'))]
        return all(near(t*D(lambda s: f(c, m, s), t), m*f(c, m, t), 1e-9) and f(c, m, t) > 0 and near(f(2*c, m, t), 2*f(c, m, t)) for c, m, t in T)


@verifier('p3.plane_geometry')
def plane_geometry(g, route):
    if route == 'polygons_and_pi':
        vert = lambda n, rad: [(rad*mp.cos(2*mp.pi*j/n), rad*mp.sin(2*mp.pi*j/n)) for j in (0, 1)]
        def u(n):
            (a, b), (c, d) = vert(n, 1)
            return n*mp.hypot(a-c, b-d)/2
        def v(n):
            (a, b), (c, d) = vert(n, 1)
            return u(n)/mp.hypot((a+c)/2, (b+d)/2)
        n, tol = int(g.N), N(g.tol)
        assert tol > 0 and n > 2
        k = 3
        while v(k) - u(k) >= tol:
            k += 1
        w = lambda n: (2*u(n)+v(n))/3
        big = mp.mpf(10)**6
        return {'a(i)': all(near(u(j), j*mp.sin(mp.pi/j)) for j in (3, 8, 17)), 'a(ii)': all(near(v(j), j*mp.tan(mp.pi/j)) for j in (3, 8, 17)), 'a(iii)': [u(n), v(n)] if u(n) < mp.pi < v(n) else mp.nan, 'a(iv)': k,
                'b(i)': abs((u(big)-mp.pi)*big**2 + mp.pi**3/6) < 1e-6, 'b(ii)': Near2(v), 'b(iii)': all(abs(w(j)-mp.pi) < min(abs(u(j)-mp.pi), abs(v(j)-mp.pi))/20 for j in (12, 50)) and abs((w(mp.mpf(10)**4)-mp.pi)*mp.mpf(10)**8) < 1e-4,
                'b(iv)': w(n)-mp.pi, 'c(i)': all(near(u(2*j)**2, u(j)*v(2*j)) for j in (3, 6, 11)), 'c(ii)': all(near(v(2*j), 2*u(j)*v(j)/(u(j)+v(j))) for j in (3, 6, 12)) and near(u(6), 3) and near(v(6)**2, 12)}
    if route == 'triangle_circles':
        def tri(a, b, c):
            X = (a*a - b*b + c*c)/(2*c)
            A, B, C = (mp.mpf(0), mp.mpf(0)), (c, mp.mpf(0)), (c - X, mp.sqrt(a*a - X*X))
            K = abs((B[0]-A[0])*(C[1]-A[1]) - (C[0]-A[0])*(B[1]-A[1]))/2
            In = [(a*A[i]+b*B[i]+c*C[i])/(a+b+c) for i in (0, 1)]
            cx = c/2
            cy = (C[0]**2 + C[1]**2 - 2*cx*C[0])/(2*C[1])
            return K, In[1], mp.hypot(cx, cy)
        a, b, c = N(g.a), N(g.b), N(g.c)
        K, r, R = tri(a, b, c)
        T = [(mp.mpf(4), mp.mpf(5), mp.mpf(6)), (mp.mpf(7), mp.mpf('3.5'), mp.mpf(5))]
        rt = lambda t: tri(mp.cos(t), mp.sin(t), mp.mpf(1))
        iso = lambda t: tri(mp.mpf(1), mp.mpf(1), 2*mp.cos(t))
        ratio = lambda f: (lambda t: f(t)[1]/f(t)[2])
        top = lambda f: max(f(t) for t in scan(lambda s: D(f, s), mp.mpf('.05'), mp.mpf('1.5'), 40))
        ang = [mp.mpf(s) for s in ('.3', '.7', '1.2')]
        best = top(ratio(iso))
        return {'a(i)': K, 'a(ii)': all(near(tri(*t)[0], tri(*t)[1]*mp.fsum(t)/2) for t in T), 'a(iii)': all(near(tri(*t)[0], t[0]*t[1]*t[2]/(4*tri(*t)[2])) for t in T), 'a(iv)': [r, R],
                'b(i)': all(near(rt(t)[2], H) and near(rt(t)[1], (mp.cos(t)+mp.sin(t)-1)/2) for t in ang), 'b(ii)': top(ratio(rt)) if all(near(ratio(rt)(t), mp.cos(t)+mp.sin(t)-1) for t in ang) else mp.nan,
                'c(i)': all(near(ratio(iso)(t), 2*mp.cos(t)*(1-mp.cos(t))) for t in ang), 'c(ii)': rat(best)}
    d_ = lambda P, Q: mp.hypot(P[0]-Q[0], P[1]-Q[1])
    M = lambda t, a, b, d: d_((0, a), (t, 0)) + d_((t, 0), (d, b))
    T = [(mp.mpf(3), mp.mpf(2), mp.mpf(7)), (mp.mpf(1), mp.mpf(4), mp.mpf(5))]
    stat = lambda f, d: bracket(lambda s: D(f, s), mp.mpf(0), mp.mpf(d))
    a, b, d = N(g.a), N(g.b), N(g.d)
    xs = stat(lambda t: M(t, a, b, d), d)
    a2, b2, d2, U, W = [N(g[k]) for k in ('a2', 'b2', 'd2', 'U', 'W')]
    time = lambda t, a=a2, b=b2, d=d2: d_((0, a), (t, 0))/U + d_((t, 0), (d, -b))/W
    best = stat(time, d2)
    far = lambda d: (lambda t: mp.degrees(mp.atan((d-t)/b2)))(d - bracket(lambda s: D(lambda e: time(d-e, a2, b2, d), s), mp.mpf(0), mp.mpf(d)))
    ang = lambda t, a, b, d: (mp.atan2(t, a), mp.atan2(d-t, b))
    ok = lambda a, b, d: near(*[mp.sin(v)/w for v, w in zip(ang(stat(lambda t: time(t, a, b, d), d), a, b, d), (U, W))], 1e-9)
    sec = lambda t, a: D(lambda s: mp.sqrt(s*s+a*a), t, 2)
    d0 = far(mp.mpf(10)**13)
    return {'a(i)': Known(lambda a, b, d, t: D(lambda s: M(s, a, b, d), t), [(mp.mpf(3), mp.mpf(2), mp.mpf(7), mp.mpf('1.5')), (mp.mpf(1), mp.mpf(4), mp.mpf(5), mp.mpf(4)), (mp.mpf(2), mp.mpf(2), mp.mpf(9), mp.mpf(1))]),
            'a(ii)': all(near(t/a_, (d_1-t)/b_, 1e-9) for a_, b_, d_1 in T for t in [stat(lambda s: M(s, a_, b_, d_1), d_1)]), 'a(iii)': all(near(M(stat(lambda s: M(s, *t), t[2]), *t), mp.hypot(t[2], t[0]+t[1]), 1e-9) for t in T), 'a(iv)': rat(mp.mpf(mp.nstr(xs, 18))) if near(xs, a*d/(a+b), 1e-12) else xs,
            'b(i)': all(ok(*t) for t in ((a2, b2, d2), (mp.mpf(20), mp.mpf(30), mp.mpf(50)))), 'b(ii)': all(near(sec(t, a_), a_**2/(t*t+a_*a_)**mp.mpf('1.5'), 1e-9) and sec(t, a_) > 0 for t in (0, 1, 4) for a_ in (2, 5)), 'b(iii)': [best, time(best)], 'b(iv)': d0}


class Near2:
    def __init__(self, f):
        self.f = f

    def agrees_with(self, e):
        n = sp.Symbol('n')
        if e.free_symbols != {n}:
            return False
        E = sp.lambdify(n, e, 'mpmath')
        return all(abs((E(mp.mpf(j)) - self.f(mp.mpf(j)))*mp.mpf(j)**2) < mp.mpf(100)/mp.mpf(j)**2 for j in (100, 1000, 10000))
