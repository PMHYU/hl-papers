import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket
from .b_long1 import normal_to, dot, sub, along, coef
from .b_long2 import taylor
from .e_calculus import near, quad, SlopeOf

x, y, z, t, th, h, v = sp.symbols('x y z t theta h v')
X = (x, y, z)
N = lambda e: mp.mpmathify(sp.N(e, 30))
fn = lambda e, w=x: sp.lambdify(w, e, 'mpmath')
size = lambda a: mp.sqrt(N(dot(a, a)))
deg = lambda a: a*180/mp.pi


def between(a, b):
    p, q, r = size(a), size(b), size(sub(a, b))
    s = (p + q + r)/2
    return deg(2*mp.atan2(mp.sqrt((s-p)*(s-q)), mp.sqrt(s*(s-r))))


def least(f, a, b, n=400):
    a, b = mp.mpf(a), mp.mpf(b)
    i = min(range(n+1), key=lambda j: f(a + (b-a)*j/n))
    lo, hi = max(a, a + (b-a)*(i-1)/n), min(b, a + (b-a)*(i+1)/n)
    g = (mp.sqrt(5) - 1)/2
    for _ in range(75):
        p, q = hi - g*(hi-lo), lo + g*(hi-lo)
        if f(p) < f(q):
            hi = q
        else:
            lo = p
    m = (lo + hi)/2
    try:
        m2 = mp.findroot(lambda s: mp.diff(f, s), m)
        m = m2 if abs(m2 - m) < 1e-5 else m
    except (ValueError, ZeroDivisionError):
        pass
    return m, f(m)


def foot(n, d, P):
    return along(P, n, sp.Rational(d - dot(n, P), dot(n, n)))


@verifier('vec.motion')
def motion(g, route):
    if route == 'two_paths':
        A, B, u, w = g.A, g.B, g.u, g.v
        a, b = sp.symbols('a b')
        s = sp.linsolve([A[i] + a*u[i] - B[i] - b*w[i] for i in range(3)], [a, b])
        (ta, tb), = s
        P = along(A, u, ta)
        gap = lambda T: mp.sqrt(sum((N(A[i]-B[i]) + T*N(u[i]-w[i]))**2 for i in range(3)))
        m = least(gap, 0, 40)
        return {'a': size(u), 'b': P, 'c': bool(ta != tb and ta > 0 and tb > 0), 'd': min(between(u, w), 180 - between(u, w)), 'e': [m[0], m[1]], 'f': size(sub(P, B))/N(ta)}
    if route == 'hillside':
        n, k, A, d, B = coef(g.n), g.k, g.A, g.d, g.B
        s = sp.Rational(k - dot(n, A), dot(n, d))
        P = along(A, d, s)
        assert s > 0 and dot(n, B) == k
        un = g.unit
        F = foot(n, k, A)
        gap = lambda T: mp.sqrt(sum((N(A[i]-B[i]) + T*N(d[i]))**2 for i in range(3)))
        ang = deg(mp.atan2(size(sub(A, F)), size(sub(P, F))))
        return {'a': N(un)*size(d), 'b': [s, P], 'c': ang, 'd': N(un)*size(sub(A, F)), 'e': N(un)*least(gap, 0, N(s))[1]}
    A, d, B = g.A, g.d, g.B
    gap = lambda T: mp.sqrt(sum((N(A[i]-B[i]) + T*N(d[i]))**2 for i in range(3)))
    m = least(gap, 0, 30)
    D2 = fn(g.D2, t)
    lo = N(g.lo)
    e = [bracket(lambda T: gap(T) - lo, mp.mpf(0), m[0]), bracket(lambda T: gap(T) - lo, m[0], mp.mpf(200))]
    n = normal_to(sub(A, B), d)
    return {'a': deg(mp.atan2(abs(N(d[2])), mp.hypot(N(d[0]), N(d[1])))), 'b': all(near(gap(mp.mpf(T))**2, D2(mp.mpf(T))) for T in ('0', '1.3', '4.7')), 'c': [m[1], m[0]], 'd': e[1] - e[0],
            'e': dot(n, X) - dot(n, B)}


@verifier('vec.solids')
def solids(g, route):
    if route == 'pyramid':
        A, C, H = g.A, g.C, g.h
        B = tuple(p + q for p, q in zip(A, C))
        V = (sp.Rational(B[0])/2, sp.Rational(B[1])/2, H)
        n = normal_to(sub(A, V), sub(B, V))
        e = sub(V, B)
        perp = lambda P: sub(sub(P, B), tuple(sp.Rational(dot(sub(P, B), e), dot(e, e))*c for c in e))
        M = along(V, sub(C, V), g.m1/(g.m1 + g.m2))
        am = sub(M, A)
        return {'a': [B, V], 'b': between(sub(A, V), sub(B, V)), 'c': dot(n, X) - dot(n, A), 'd': between(perp(A), perp(C)), 'e': abs(N(dot(n, A)))/size(n),
                'f': deg(mp.atan2(N(am[2]), mp.hypot(N(am[0]), N(am[1]))))}
    if route == 'cut_corner':
        P, Q, Rr, F = g.P, g.Q, g.R, g.F
        n = normal_to(sub(Q, P), sub(Rr, P))
        a, b, c = size(sub(Q, P)), size(sub(Rr, P)), size(sub(Rr, Q))
        s = (a + b + c)/2
        area = mp.sqrt(s*(s-a)*(s-b)*(s-c))
        k = dot(n, P)
        lam = sp.simplify(k/dot(n, F))
        vol = abs(sp.Matrix([sub(P, F), sub(Q, F), sub(Rr, F)]).det())/6
        return {'a': n, 'b': area, 'c': dot(n, X) - k, 'd': deg(mp.atan2(mp.hypot(N(n[0]), N(n[1])), abs(N(n[2])))), 'e': tuple(N(lam*c) for c in F), 'f': [N(vol), 3*N(vol)/area]}
    n, k, A, d, B = coef(g.n), g.k, g.A, g.d, g.B
    s = sp.Rational(k - dot(n, A), dot(n, d))
    P = along(A, d, s)
    F = foot(n, k, A)
    A2 = tuple(2*p - q for p, q in zip(F, A))
    w = sub(P, A2)
    c = [B[i]*1 - P[i] for i in range(3)]
    assert s > 0 and all(sp.simplify(c[i]*w[j] - c[j]*w[i]) == 0 for i in range(3) for j in range(i)) and dot(c, w) > 0
    assert (dot(n, A) - k)*(dot(n, B) - k) > 0
    return {'a': P, 'b': deg(mp.atan2(size(sub(A, F)), size(sub(P, F)))), 'c': A2, 'd': (P, w), 'e': size(sub(P, A)) + size(sub(B, P))}


class SlopeIn:
    def __init__(self, f, w, pts):
        self.f, self.w, self.p = f, w, pts

    def agrees_with(self, e):
        k = fn(e, self.w)
        return all(near(k(mp.mpf(p)), mp.diff(self.f, mp.mpf(p)), 1e-9) for p in self.p)


@verifier('geom.optimise')
def optimise(g, route):
    if route == 'corner':
        a, b = N(g.a), N(g.b)
        L = lambda s: mp.hypot(a/mp.tan(s) + b, a + b*mp.tan(s))
        pl = fn(g.L, th)
        m = least(L, '.05', '1.52')
        return {'a': all(near(L(mp.mpf(s)), pl(mp.mpf(s))) for s in ('.3', '.9', '1.3')), 'b': SlopeIn(L, th, ('.3', '.9', '1.3')), 'c': near(mp.tan(m[0])**3, a/b, 1e-9), 'd': [m[0], m[1]], 'e': L(m[0]+.1) > m[1] < L(m[0]-.1), 'f': True,
                'g': mp.hypot(m[1], N(g.h))}
    if route == 'gutter':
        a, b = N(g.a), N(g.b)
        def shoelace(s, sc=1):
            P = [(0, 0), (b, 0), (b + sc*a*mp.cos(s), sc*a*mp.sin(s)), (-sc*a*mp.cos(s), sc*a*mp.sin(s))]
            return abs(sum(p[0]*q[1] - q[0]*p[1] for p, q in zip(P, P[1:] + P[:1])))/2
        pl = fn(g.Ae, th)
        m = least(lambda s: -shoelace(s), '.05', mp.pi/2)
        t1 = N(g.t1)
        H = a*mp.sin(t1)
        k = bracket(lambda f: shoelace(t1, f) - shoelace(t1)/2, mp.mpf('.01'), mp.mpf(1))
        form = lambda d: b*d + d*d/mp.tan(t1)
        return {'a': all(near(shoelace(mp.mpf(s)), pl(mp.mpf(s))) for s in ('.3', '.9', '1.3')), 'b': SlopeIn(shoelace, th, ('.3', '.9', '1.3')), 'c': [m[0], -m[1]], 'd': -m[1]*N(g.lt)*100/1000,
                'e': all(near(shoelace(t1, f), form(f*H)) for f in (mp.mpf('.2'), mp.mpf('.7'))), 'f': k*H}
    p, w, c1, c2 = N(g.p), N(g.w), N(g.c1), N(g.c2)
    C = lambda s: c1*mp.hypot(s, p) + c2*(w - s)
    pl = fn(g.Ce)
    m = least(C, 0, w)
    far = least(lambda s: c1*mp.hypot(s, p) + c2*(50*w - s), 0, 50*w, 4000)
    assert near(far[0], m[0], 1e-9)
    direct = c1*mp.hypot(p, w)
    return {'a': all(near(C(mp.mpf(s)), pl(mp.mpf(s))) for s in ('3', '90', '500')), 'b': SlopeIn(C, x, ('30', '90', '500')), 'c': [m[0], m[1]], 'd': 100*(1 - m[1]/direct), 'e': near(m[0]/mp.hypot(m[0], p), N(g.sa), 1e-9), 'f': m[0]}


@verifier('calc.motion_study')
def motion_study(g, route):
    if route == 'terminal_velocity':
        rate = fn(g.rate, v)
        v0 = N(g.get('v0', 0))
        sol = fn(g.sol, t)
        ok = near(sol(mp.mpf(0)), v0) and all(near(mp.diff(sol, mp.mpf(s)), rate(sol(mp.mpf(s)))) for s in ('.4', '1.7', '5'))
        lim = bracket(rate, mp.mpf(-1), mp.mpf(400))
        s = lambda T: quad(sol, 0, T, 7)
        hit = bracket(lambda T: s(T) - N(g.H), mp.mpf('.01'), mp.mpf(60))
        return {'a': ok and all(near(taylor(lambda T, w: rate(w), 0, v0, mp.mpf(T), 12), sol(mp.mpf(T)), 1e-12) for T in ('1', '3')), 'b': lim, 'c': bracket(lambda T: sol(T) - lim*N(g.pc)/100, mp.mpf(0), mp.mpf(80)), 'd': s(N(g.T)), 'e': hit, 'f': mp.diff(sol, hit)}
    if route == 'braking':
        res, u = fn(g.res, v), N(g.u)
        s = lambda w: quad(lambda k: k/res(k), w, u)
        ps = fn(g.s, v)
        D = s(mp.mpf(0))
        T = quad(lambda k: 1/res(k), 0, u)
        assert abs(2*D/u - T) > T/100
        return {'a': all(near(s(mp.mpf(w)), ps(mp.mpf(w))) for w in ('0', '4', '11')), 'b': D, 'c': T, 'd': bracket(lambda w: s(w) - D/2, mp.mpf(0), u), 'e': u*u/(2*D)}
    f = fn(g.v, t)
    T = N(g.T)
    zs = [s for s in scan(f, 0, T, 600)]
    assert len(zs) == 2
    s = lambda T_: quad(f, 0, T_, 9)
    pts = [abs(s(k)) for k in zs + [T]]
    lo = least(f, zs[0], zs[1])
    qd = lambda k: N(g.D0) - N(g.w)*k
    run = [mp.mpf(0)]
    for i in range(60):
        run.append(run[-1] + mp.quad(f, [T*i/60, T*(i+1)/60]))
    gap = [run[i] - qd(T*i/60) for i in range(61)]
    c = [i for i in range(60) if gap[i]*gap[i+1] < 0]
    assert len(c) == 1
    k = T*(2*c[0]+1)/120
    for _ in range(9):
        k -= (run[c[0]] + mp.quad(f, [T*c[0]/60, k]) - qd(k))/(f(k) + N(g.w))
    assert T*c[0]/60 <= k <= T*(c[0]+1)/60
    tot = sum(abs(quad(f, a, b)) for a, b in zip([0] + zs, zs + [T]))
    return {'a': [zs], 'b': mp.diff(f, N(g.t0)), 'c': -lo[1], 'd': tot, 'e': s(T), 'f': max(pts), 'g': k}
