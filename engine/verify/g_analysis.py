import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan
from .e_calculus import N, fn, near, quad, rat

x, y, h, b, n, m = sp.symbols('x y h b n m')
E30 = lambda f, k=40: mp.quad(f, [0, 1, 3, 8, 20, 60, 150, 400])


class Known:
    def __init__(self, f, pts):
        self.f, self.pts = f, pts

    def agrees_with(self, e):
        v = sorted(e.free_symbols, key=str)
        F = sp.lambdify(v, e, 'mpmath')
        return all(near(F(*(p if isinstance(p, tuple) else (p,))), self.f(*(p if isinstance(p, tuple) else (p,))), 1e-10) for p in self.pts)


class Curve:
    def __init__(self, slope, x0, y0):
        self.pts, (X, Y) = [(mp.mpf(x0), mp.mpf(y0))], (mp.mpf(x0), mp.mpf(y0))
        for sg in (1, -1):
            X, Y = mp.mpf(x0), mp.mpf(y0)
            d = sg*min(mp.mpf('.01'), Y/(50*max(1, abs(slope(X, Y)))))
            for _ in range(12):
                k1 = slope(X, Y); k2 = slope(X+d/2, Y+d*k1/2); k3 = slope(X+d/2, Y+d*k2/2); k4 = slope(X+d, Y+d*k3)
                X, Y = X+d, Y + d*(k1+2*k2+2*k3+k4)/6
            self.pts.append((X, Y))

    def agrees_with(self, e):
        F = sp.lambdify((x, y), e, 'mpmath')
        size = max(abs(F(p[0]*mp.mpf('1.1'), p[1])) for p in self.pts)
        return size > 1e-3 and all(abs(F(*p)) < 1e-6*max(1, size) for p in self.pts)


def newton(f, v):
    return v - f(v)/mp.diff(f, v)


@verifier('p3.iteration')
def iteration(g, route):
    if route == 'square_roots':
        A, x0, rt = int(g.N), int(g.x0), mp.sqrt(int(g.N))
        st = lambda v, w=A: (v + mp.mpf(w)/v)/2
        x1 = (sp.Integer(x0) + sp.Rational(A, x0))/2
        seq = [mp.mpf(x0)]
        for _ in range(6):
            seq.append(st(seq[-1]))
        cases = [(2, 1), (7, 3), (A, x0), (30, 50)]
        after = []
        for w, v in cases:
            v = mp.mpf(v)
            for _ in range(3):
                v = st(v, w); after.append((w, v))
        e, k, lim = seq[1] - rt, 1, mp.mpf(10)**int(g.lim)
        while e >= lim:
            e, k = e*e/(2*rt), k+1
        cube = lambda v, w: newton(lambda t: t**3 - w, mp.mpf(v))
        M = int(g.M)
        return {'a(i)': [x1, seq[2]], 'a(ii)': near(st(rt), rt) and near(seq[-1], rt, 1e-12), 'b': all(near(newton(lambda t, w=w: t*t - w, mp.mpf(v)), st(mp.mpf(v), w)) for w, v in cases),
                'c(i)': all(near(st(v, w) - mp.sqrt(w), (v - mp.sqrt(w))**2/(2*v)) for w, v in after), 'c(ii)': all(v - mp.sqrt(w) > -1e-25 for w, v in after), 'c(iii)': all(st(v, w) < v for w, v in after if v - mp.sqrt(w) > 1e-12),
                'd(i)': all(st(v, w) - mp.sqrt(w) < (v - mp.sqrt(w))**2/(2*mp.sqrt(w)) for w, v in after if v - mp.sqrt(w) > 1e-6), 'd(ii)': k,
                'e(i)': all(near(cube(v, w), (2*mp.mpf(v)**3 + w)/(3*mp.mpf(v)**2)) for v, w in ((1, 5), (2, 9), (3, M))), 'e(ii)': cube(cube(int(g.c0), M), M),
                'e(iii)': all(near(newton(lambda t: t**j - 20, mp.mpf(2)), ((j-1)*mp.mpf(2)**j + 20)/(j*mp.mpf(2)**(j-1))) for j in (2, 3, 4, 7))}
    if route == 'tangent_method':
        f, G, K = fn(g.f), fn(g.gg), fn(g.kf)
        a0, a1 = int(g.a0), int(g.a1)
        v1 = newton(f, mp.mpf(a0))
        w1 = newton(G, mp.mpf(0))
        w2 = newton(G, w1)
        o, a, rt = int(g.o), int(g.a), N(g.rat)
        root_o = lambda t: mp.sign(t)*abs(t)**(mp.mpf(1)/o)
        kn = lambda v: v - K(v)/mp.diff(K, v)
        v, c = N(g.w0), 0
        while abs(v - a) >= N(g.tol):
            v, c = kn(v), c+1
        return {'a(i)': near(newton(mp.exp, mp.mpf(2)), 1) and near(newton(lambda t: t**3 + 1, mp.mpf(2)), 2 - mp.mpf(9)/12),
                'a(ii)': f(a0)*f(a1) < 0 and a1 == a0+1 and len(scan(f, -60, 60)) == 1 and all(mp.diff(f, mp.mpf(i)/3) > 0 for i in range(-30, 30)), 'a(iii)': [v1, newton(f, v1)],
                'b(i)': [mp.nint(w1) if near(w1, mp.nint(w1)) else w1, mp.nint(w2) if abs(w2) < 1e-12 else w2], 'b(ii)': [scan(lambda t: mp.diff(G, t), -40, 40)],
                'c(i)': all(near(newton(root_o, mp.mpf(s)), int(g.o1)*mp.mpf(s), 1e-8) for s in ('2', '-1.5', '.7')), 'c(ii)': abs(int(g.o1)) > 1,
                'd(i)': all(near(kn(mp.mpf(s)) - a, rt*(mp.mpf(s) - a), 1e-8) for s in (a+1, a-2, a+3)), 'd(ii)': c}
    f1, f2 = fn(g.g1), fn(g.g2)
    p, X0 = N(g.p), int(g.X0)
    v = mp.mpf(X0)
    if abs(p) < 1:
        for _ in range(4000):
            v = f1(v)
    L = v
    vals = [mp.mpf(X0)]
    for _ in range(8):
        vals.append(f1(vals[-1]))
    s = [mp.mpf(0)]
    for _ in range(40):
        s.append(f2(s[-1]))
    t, A, fac = int(g.t), N(g.A), int(g.fac)
    c = lambda w, k=A: k*mp.cos(w)
    lc = bracket(lambda w: c(w) - w, mp.mpf(0), mp.pi/2)
    sl = mp.diff(c, lc)
    k, d = 0, mp.mpf(1)
    while d > mp.mpf(1)/fac:
        d, k = d*abs(sl), k+1
    fixed = lambda B: bracket(lambda w: B*mp.cos(w) - w, mp.mpf(0), mp.pi/2)
    B = bracket(lambda q: B_slope(q, fixed) + 1, mp.mpf('1.05'), mp.mpf(2))
    return {'a(i)': mp.nint(L) if near(L, mp.nint(L)) else L, 'a(ii)': all(near(f1(w) - L, p*(w - L)) for w in map(mp.mpf, (2, -5, 11))), 'a(iii)': Known(lambda j: vals[int(j)], [1, 2, 3, 5, 8]),
            'b(i)': near(f2(mp.mpf(t)), t) and len(scan(lambda w: f2(w) - w, 0, 200)) == 1, 'b(ii)': all(w < t for w in s[:18]), 'b(iii)': all(s[i] < s[i+1] for i in range(16)),
            'c(i)': [lc, sl], 'c(ii)': all(abs((c(lc+e) - lc)/e - sl) < 2*abs(e) for e in map(mp.mpf, ('.01', '-.01', '.001'))), 'c(iii)': k, 'd': B}


def B_slope(B, fixed):
    w = fixed(B)
    return mp.diff(lambda t: B*mp.cos(t), w)


@verifier('p3.integrals')
def integrals(g, route):
    if route == 'factorials':
        I = lambda j, a=1: E30(lambda t: t**j*mp.exp(-a*t))
        J = sp.lambdify(b, g.J1, 'mpmath')
        w = fn(g.w)
        tot, m1, m2 = E30(w), E30(lambda t: t*w(t)), E30(lambda t: t*t*w(t))
        s = N(g.s)
        half = lambda j: 2*mp.quad(lambda u: u**(2*j+1)*mp.exp(-u*u), [0, 1, 2, 4, 8, 14])
        return {'a(i)': all(near(mp.quad(lambda t: t*mp.exp(-t), [0, B]), J(mp.mpf(B))) for B in (1, 2, 5)), 'a(ii)': rat(I(1)), 'b': all(near(I(j), j*I(j-1)) for j in (1, 2, 3, 6)), 'c': all(near(I(j), mp.factorial(j)) for j in range(8)),
                'd': all(near(I(j, a), mp.factorial(j)/mp.mpf(a)**(j+1)) for j, a in ((1, 2), (3, mp.mpf('.7')), (2, 5))), 'e(i)': rat(1/tot), 'e(ii)': rat(m1/tot), 'e(iii)': near(m2/tot - (m1/tot)**2, N(g['var']), 1e-9),
                'f(i)': near(half(mp.mpf('.5')), mp.sqrt(mp.pi)/2), 'f(ii)': half(s)}
    if route == 'sine_powers':
        base = mp.cos if r'\cos' in g._full or 'cos' in g._full else mp.sin
        S = lambda j: quad(lambda t: base(t)**j, 0, mp.pi/2, 5)
        v = {j: S(j) for j in range(0, 16)}
        Nn = int(g.N)
        ex, ap = S(Nn), mp.sqrt(mp.pi/(2*Nn))
        return {'a(i)': [v[0], v[1]], 'a(ii)': near(v[2], N(g.S2)), 'b': all(near(v[j], mp.mpf(j-1)/j*v[j-2]) for j in range(2, 14)), 'c': [v[int(g.even)], v[int(g.odd)]], 'd(i)': all(v[j+1] < v[j] for j in range(15)),
                'd(ii)': 1 if all(mp.mpf(j+1)/(j+2) < v[j+1]/v[j] < 1 for j in range(15)) else mp.nan, 'e(i)': all(near(j*v[j]*v[j-1], mp.pi/2) for j in range(1, 16)), 'e(ii)': abs(S(200)/mp.sqrt(mp.pi/400) - 1) < 2e-3, 'e(iii)': 100*(ap - ex)/ex}
    B = lambda i, j: quad(lambda t: t**i*(1-t)**j, 0, 1, 3)
    w = fn(g.w)
    tot = quad(w, 0, 1, 3)
    top = scan(lambda t: mp.diff(w, t), mp.mpf('.01'), mp.mpf('.99'), 200)
    F = lambda i, j: quad(lambda t: mp.sin(t)**i*mp.cos(t)**j, 0, mp.pi/2, 5)
    pairs = [(1, 2), (3, 3), (0, 4), (5, 2)]
    return {'a': rat(B(int(g.p), 1)), 'b': all(near(B(i, j), B(j, i)) for i, j in pairs), 'c(i)': all(near(B(i, j), mp.mpf(j)/(i+1)*B(i+1, j-1)) for i, j in pairs), 'c(ii)': Known(lambda i: B(i, 0), [1, 2, 5]),
            'c(iii)': all(near(B(i, j), mp.factorial(i)*mp.factorial(j)/mp.factorial(i+j+1)) for i, j in pairs), 'd(i)': rat(1/tot), 'd(ii)': rat(quad(lambda t: t*w(t), 0, 1, 3)/tot), 'd(iii)': rat(max(top, key=w)),
            'e(i)': all(near(F(2*i+1, 2*j+1), B(i, j)/2) for i, j in pairs), 'e(ii)': rat(F(int(g.i), int(g.j)))}


def tangent_axis(f, t):
    s = mp.diff(f, t)
    return t - f(t)/s


@verifier('p3.curves_de')
def curves_de(g, route):
    if route == 'right_angles':
        fam, de, de2 = fn(g.fam), fn(g.de, x, y), fn(g.de2, x, y)
        pts = [(mp.mpf(p), mp.mpf(q)) for p, q in ((1, 2), ('1.7', '.6'), ('.8', '3.1'))]
        circ = lambda X, Y: -(X - (X*X+Y*Y)/(2*X))/Y
        circ2 = lambda X, Y: -X/(Y - (X*X+Y*Y)/(2*Y))
        A, B = mp.mpf(int(g.a2))/2, mp.mpf(int(g.b2))/2
        t = A*B/(A*A + B*B)
        return {'a(i)': all(near(mp.diff(lambda s: Y/fam(X)*fam(s), X), de(X, Y)) for X, Y in pts), 'a(ii)': all(near(de(X, Y)*de2(X, Y), -1) for X, Y in pts), 'a(iii)': Curve(lambda X, Y: -1/mp.diff(lambda s: Y/fam(X)*fam(s), X), int(g.x1), int(g.y1)),
                'b': all(near(mp.diff(lambda s: mp.sqrt(X*X + Y*Y - s*s), X)*(Y/X), -1) for X, Y in pts), 'c(i)': all(near(mp.diff(lambda s: X*Y/s, X), -Y/X) for X, Y in pts), 'c(ii)': Curve(lambda X, Y: -1/mp.diff(lambda s: X*Y/s, X), int(g.x2), int(g.y2)),
                'd(i)': all(near(circ(X, Y), (Y*Y - X*X)/(2*X*Y)) for X, Y in pts), 'd(ii)': all(near(circ(X, Y)*circ2(X, Y), -1) for X, Y in pts), 'd(iii)': (rat(2*t*B), rat(2*t*A))}
    if route == 'step_by_step':
        K, A = N(g.K), int(g.A)

        def run(steps, better=False):
            Y, d = mp.mpf(A), mp.mpf(1)/steps
            for _ in range(steps):
                s = K*Y
                Y += d*(s + K*(Y + d*s))/2 if better else d*s
            return Y
        true = A*mp.exp(K)
        err = lambda j, z=False: 100*(true - run(j, z))/true
        im = sp.lambdify(h, g.im, 'mpmath')
        j = 1
        while err(j, True) >= N(g.lim):
            j += 1
        one = lambda d: 1 + d*(K + K*(1 + d*K))/2
        return {'a': true, 'b(i)': Known(lambda j: run(int(j)), [1, 2, 5, 9]), 'b(ii)': run(int(g.N0)), 'b(iii)': abs(run(4000) - true)/true < 1e-3 and abs(run(4000) - true) < abs(run(1000) - true)/3, 'c(i)': [err(int(g.n1)), err(int(g.n2))], 'c(ii)': all(run(j) < true for j in (1, 3, 20)),
                'd(i)': all(near(one(mp.mpf(s)), im(mp.mpf(s))) for s in ('.1', '.5', '2')), 'd(ii)': run(int(g.N0), True), 'd(iii)': all(abs(mp.exp(K*s) - one(s)) < abs(mp.exp(K*s) - 1 - K*s)/3 for s in map(mp.mpf, ('.1', '.2'))), 'e': j}
    f1 = fn(g.f1)
    nt = lambda f, t: t - tangent_axis(f, mp.mpf(t))
    d, A, e, L = int(g.d), int(g.A), int(g.e), int(g.L)
    k = rat(nt(f1, 1))
    de, sq = fn(g.de, x, y), fn(g.sq, y)
    y0 = int(g.y0)
    xv = mp.quad(lambda s: mp.sqrt(L*L - s*s)/s, mp.linspace(y0, L, 5))
    Bc = mp.mpf(int(g.y1))/mp.mpf(int(g.x1))**e
    fits = lambda t: mp.odefun(lambda X, Y: e*Y/X, int(g.x1), mp.mpf(int(g.y1)))(t)
    return {'a(i)': near(tangent_axis(lambda s: s*s, mp.mpf(3)), mp.mpf(3)/2), 'a(ii)': k if near(nt(f1, 3), k) and near(nt(f1, -2), k) else mp.nan, 'b': Known(lambda t: mp.odefun(lambda X, Y: Y/d, 0, mp.mpf(A))(t), [1, 2, mp.mpf('3.5')]),
            'c(i)': all(near(nt(lambda s: s**e, t), mp.mpf(t)/e) and near(mp.diff(lambda s: s**e, t), de(mp.mpf(t), mp.mpf(t)**e)) for t in (1, 2, 5)), 'c(ii)': Known(fits, [int(g.x1) + mp.mpf('.5'), int(g.x1) + 1]),
            'd(i)': all(near(tangent_axis(lambda s: 5/s, mp.mpf(t)), 2*t) for t in (1, 2, 3)), 'd(ii)': near(mp.odefun(lambda X, Y: -Y/X, 1, mp.mpf(5))(2)*2, 5),
            'e(i)': all(near(sq(mp.mpf(s)*L), L*mp.cos(mp.asin(mp.mpf(s)))) for s in ('.2', '.5', '.9')), 'e(ii)': xv, 'e(iii)': mp.degrees(mp.atan2(y0, mp.sqrt(L*L - y0*y0)))}
