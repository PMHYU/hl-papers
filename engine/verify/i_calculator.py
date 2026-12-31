import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan
from .a_short2 import binom_table

x, y, z, t, k, p, T = sp.symbols('x y z t k p T')
F = sp.Rational
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e, v=x: sp.lambdify(v, e, 'mpmath')
dot = lambda a, b: sum(i*j for i, j in zip(a, b))
sub = lambda a, b: [i-j for i, j in zip(a, b)]
size = lambda a: mp.sqrt(N(dot(a, a)))


def simpson(f, a, b, n=600):
    a, b = mp.mpf(a), mp.mpf(b)
    h, c = (b-a)/60, [(mp.mpf(5)/18, -mp.sqrt(mp.mpf(3)/5)), (mp.mpf(4)/9, mp.mpf(0)), (mp.mpf(5)/18, mp.sqrt(mp.mpf(3)/5))]
    v = [mp.fsum(w*f(a + h*(i + (1+s)/2)) for i in range(m) for w, s in c)*h for m, h in ((60, (b-a)/60), (120, (b-a)/120))]
    return v[1] + (v[1]-v[0])/63


def angle(a, b):
    A, B, C = size(a), size(b), size(sub(a, b))
    return mp.degrees(mp.acos((A*A + B*B - C*C)/(2*A*B)))


@verifier('vec.space_short')
def space_short(g, route):
    if route == 'meeting_lines':
        s, u = sp.symbols('s u')
        sol = sp.solve([g.a[i] + s*g.d[i] - g.b[i] - u*g.e[i] for i in range(3)], [s, u], dict=True)
        assert len(sol) == 1
        v = angle(g.d, g.e)
        return {'a': tuple(g.a[i] + sol[0][s]*g.d[i] for i in range(3)), 'b': min(v, 180-v)}
    if route == 'triangle':
        u, v = sub(g.B, g.A), sub(g.C, g.A)
        W = [sp.Matrix([u, v, [int(i == j) for j in range(3)]]).det() for i in range(3)]
        assert dot(W, u) == 0 and dot(W, v) == 0
        la, lb, lc = size(u), size(v), size(sub(u, v))
        s = (la+lb+lc)/2
        ar = mp.sqrt(s*(s-la)*(s-lb)*(s-lc))
        m = F(dot(v, u), dot(u, u))
        return {'a': tuple(W), 'b': ar, 'c': size([v[i] - m*u[i] for i in range(3)])}
    left = plane_of(g)
    s = sp.Symbol('s')
    pt = [g.A[i] + s*g.d[i] for i in range(3)]
    r, = sp.solve(dot(left, pt) - g.c, s)
    v = angle(left, g.d)
    return {'a': tuple(sp.expand(c.subs(s, r)) if hasattr(c, 'subs') else c for c in pt), 'b': abs(90 - v)}


def plane_of(g):
    import re
    from ..core import TAG
    body = re.search(r'has equation \$(.*?)\$', g._full).group(1)
    body = TAG.sub(lambda m: m.group(2), body).split('=')[0].replace(' ', '')
    out = {'x': 0, 'y': 0, 'z': 0}
    for sg, num, v in re.findall(r'([+-]?)(\d*)([xyz])', body):
        out[v] = (-1 if sg == '-' else 1)*int(num or 1)
    return [out[v] for v in 'xyz']


@verifier('alg.sequence_models')
def sequence_models(g, route):
    if route == 'rows':
        rows, tot = [], 0
        while tot < g.tot:
            rows.append(rows[-1] + g.d if rows else g.u)
            tot += rows[-1]
        assert tot == g.tot
        return {'a': rows[int(g.m)-1], 'b': len(rows), 'c': N(sum(rows[-int(g.j):]))/N(tot)*100}
    if route == 'bouncing':
        h, H = N(g.h), [N(g.h)]
        while H[-1] > mp.mpf('1e-25'):
            H.append(H[-1]*N(g.p)/100)
        first = next(i for i, v in enumerate(H) if v < N(g.lim))
        return {'a': H[int(g.m)], 'b': first, 'c': H[0] + mp.fsum(2*v for v in H[1:])}
    A, B = [g.a], [N(g.b)]
    for _ in range(60):
        A.append(A[-1] + g.d)
        B.append(B[-1] + B[-1]*N(g.p)/100)
    m = int(g.m) - 1
    return {'a': [A[m], B[m]], 'b': next(i for i in range(60) if B[i] > N(A[i])) + 1}


@verifier('alg.complex_calc')
def complex_calc(g, route):
    if route == 'adding_waves':
        a, b, al, be, w = map(N, (g.a, g.b, g.al, g.be, g.w))
        re_, im = a*mp.cos(al) + b*mp.cos(be), a*mp.sin(al) + b*mp.sin(be)
        f = lambda s: a*mp.sin(w*s + al) + b*mp.sin(w*s + be)
        per = 2*mp.pi/w
        ts = scan(lambda s: a*w*mp.cos(w*s + al) + b*w*mp.cos(w*s + be), 0, per)
        best = max(ts, key=f)
        return {'a': [mp.hypot(re_, im), mp.atan2(im, re_)], 'b': [f(best), best]}
    if route == 'turn_and_stretch':
        X, Y = N(sp.re(g.z)), N(sp.im(g.z))
        c, s, m = mp.cos(mp.radians(N(g.an))), mp.sin(mp.radians(N(g.an))), N(g.k)
        P = (m*(c*X - s*Y), m*(s*X + c*Y))
        return {'a': P, 'b': abs(X*P[1] - Y*P[0])/2, 'c': mp.hypot(P[0]-X, P[1]-Y)}
    w = mp.mpc(N(g.rho)*mp.cos(N(g.th)), N(g.rho)*mp.sin(N(g.th)))
    pw = [mp.mpc(1)]
    for _ in range(400):
        pw.append(pw[-1]*w)
    v = pw[int(g.m)]
    neg = next(i for i in range(1, 400) if pw[i].real < 0 and abs(pw[i].imag) < abs(pw[i])*mp.mpf('1e-20'))
    return {'a': (v.real, v.imag), 'b': next(i for i, v in enumerate(pw) if abs(v) > N(g.L)), 'c': neg}


@verifier('calc.areas_calc')
def areas_calc(g, route):
    if route == 'between_curves':
        f, h = fn(g.f), fn(g.g)
        d = lambda s: f(s) - h(s)
        axis = '$y$-axis' in g._full
        lo = 0 if axis or 'hi' in g or 'x\\geq' in g._full else (mp.mpf('-0.95') if g.f.has(sp.log) else -8)
        zs = scan(d, lo, N(g.hi) if 'hi' in g else 9, 1500)
        if axis:
            assert d(mp.mpf(0)) > 0
            a, b = mp.mpf(0), zs[0]
            first = b
        else:
            a, b = next((u, v) for u, v in zip(zs, zs[1:]) if d((u+v)/2) > 0)
            first = [[a, b]] if abs(a) > 1e-9 else b
            assert (abs(a) < 1e-9) == ('origin' in g._words['a'])
        cr = [a, b] + scan(lambda s: mp.diff(d, s), a + (b-a)/1000, b - (b-a)/1000, 200)
        return {'a': first, 'b': simpson(d, a, b), 'c': max(d(v) for v in cr)}
    if route == 'above_and_below':
        f = fn(g.f)
        zs = scan(f, 0, N(g.e))
        assert len(zs) == 1
        u, v = simpson(f, 0, zs[0]), simpson(f, zs[0], N(g.e))
        assert u*v < 0
        return {'a': zs[0], 'b': u+v, 'c': abs(u-v)}
    f = fn(g.f, t)
    add = simpson(f, 0, N(g.Tm))
    part = lambda s: sum(simpson(f, s*i*i/9, s*(i+1)*(i+1)/9) for i in range(3))
    G = lambda s: N(g.V0) + part(s) - N(g.goal)
    return {'a': add, 'b': N(g.V0) + add, 'c': bracket(G, mp.mpf(1), mp.mpf(90))}


@verifier('calc.de_short')
def de_short(g, route):
    if route == 'euler':
        rhs = sp.lambdify((x, y), g.rhs, 'mpmath')
        steps = (g.xe - g.x0)/g.h
        assert steps == int(steps)
        v = N(g.y0)
        for i in range(int(steps)):
            v = v + N(g.h)*rhs(N(g.x0 + i*g.h), v)
        w = sp.Symbol('w', positive=True)
        fx = sp.simplify(g.rhs.subs(y, 1)/g.rhs.subs({y: 1, x: 7}))
        fy = sp.simplify(g.rhs.subs(x, 7))
        assert sp.simplify(fx*fy - g.rhs) == 0
        left = sp.integrate(sp.expand(1/fy.subs(y, w)), w)
        right = sp.integrate(fx, (x, g.x0, x))
        c0 = left.subs(w, g.y0)
        cand = [c for c in sp.solve(left - c0 - right, w)]
        good = [sp.simplify(c) for c in cand if abs(N(c.subs(x, g.x0)) - N(g.y0)) < 1e-15]
        assert len(good) == 1
        f = fn(good[0])
        for s in (N(g.x0) + mp.mpf('.21'), N(g.x0) + mp.mpf('.83')):
            assert abs(mp.diff(f, s) - rhs(s, f(s))) < 1e-10*max(1, abs(f(s)))
        return {'a': v, 'b': good[0]}
    if route == 'approach':
        f = lambda s, r: N(g.Ta) + (N(g.T0)-N(g.Ta))*mp.mpf(2)**(-s*r)
        sol = g.sol
        ok = sp.simplify(sp.diff(sol, t) + k*(sol - g.Ta)) == 0 and sp.simplify(sol.subs(t, 0) - g.T0) == 0
        r = bracket(lambda r: f(N(g.t1), r) - N(g.T1), mp.mpf('1e-4'), mp.mpf(3))
        return {'a': bool(ok), 'b': r*mp.log(2), 'c': bracket(lambda s: f(s, r) - N(g.T2), mp.mpf('.1'), mp.mpf(400))}
    m = sp.simplify(g.P*x)
    assert m.is_Integer
    a, b, c = sp.symbols('a b c')
    q = sp.degree(g.Q, x) + 1
    part, = sp.solve(sp.simplify((sp.diff(a*x**q, x) + g.P*a*x**q - g.Q)/x**(q-1)), a)
    e = part*x**q + b*x**(-m)
    b0, = sp.solve(e.subs(x, g.x1) - g.y1, b)
    return {'a': sp.simplify(sp.diff(g.mu, x) - g.mu*g.P) == 0, 'b': e.subs(b, b0)}


@verifier('stat.random_calc')
def random_calc(g, route):
    if route == 'density':
        f, a, b = fn(sp.expand(g.f/k)), N(g.a), N(g.b)
        J = lambda h, w: simpson(lambda u: h(a + u*u)*2*u, 0, mp.sqrt(w - a))
        W = J(f, b)
        return {'a': 1/W, 'b': J(lambda v: v*f(v), b)/W, 'c': bracket(lambda w: J(f, w)/W - mp.mpf('.5'), a + mp.mpf('.01'), b)}
    if route == 'unknown_table':
        rs = [r for r in sp.roots(sp.Poly(g.c1 + p**2 + g.c2*p + g.d - 1, p)) if 0 < r < 1]
        assert len(rs) == 1
        r = rs[0]
        ps, vs = [g.c1, r**2, g.c2*r, g.d], [g[f'v{i}'] for i in range(4)]
        assert all(0 < v < 1 for v in ps) and sum(ps) == 1
        return {'a': r, 'b': sum(a*b for a, b in zip(ps, vs)), 'c': sum(ps[i]*ps[j]*(vs[i]-vs[j])**2 for i in range(4) for j in range(i))}
    d = binom_table(int(g.N), N(g.p))
    win = mp.fsum(d[int(g.K):])
    d2 = binom_table(int(g.M), win)
    return {'a': win, 'b': win*(N(g.fee) - N(g.prize)) + (1-win)*N(g.fee), 'c': 1 - mp.fsum(d2[:int(g.w)])}
