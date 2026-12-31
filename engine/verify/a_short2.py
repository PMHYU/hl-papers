import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

t, n, k, x = sp.symbols('t n k x')
N = lambda v: mp.mpmathify(sp.N(v, 30))


def area(z):
    z = mp.mpf(z)
    v = mp.quad(lambda u: mp.exp(-u*u/2), mp.linspace(0, abs(z), 5)) / mp.sqrt(2*mp.pi)
    return mp.mpf(1)/2 + (v if z > 0 else -v)


def quantile(p):
    return bracket(lambda z: area(z) - p, mp.mpf(-6), mp.mpf(6))


def binom_table(nn, p):
    d = [mp.mpf(1)]
    for _ in range(nn):
        d = [(d[i] if i < len(d) else 0)*(1-p) + (d[i-1]*p if i else 0) for i in range(len(d)+1)]
    return d


@verifier('stat.normal')
def normal(g, route):
    if route == 'find_parameters':
        z1, z2 = quantile(N(g.p1)/100), quantile(1 - N(g.p2)/100)
        sd = (N(g.b) - N(g.a)) / (z2 - z1)
        mu = N(g.b) - z2*sd
        pl = area((N(g.c) - mu)/sd)
        return {'a': (mu, sd), 'b': pl if g._words['b'].count('less') else 1 - pl}
    mu, sd = N(g.mu), N(g.sd)
    if route == 'conditional_binomial':
        lo, hi = area((N(g.a)-mu)/sd), area((N(g.b)-mu)/sd)
        assert lo < hi
        d = binom_table(int(g.n), 1-lo)
        assert abs(sum(d) - 1) < 1e-20
        return {'a': 1-lo, 'b': (hi-lo)/(1-lo), 'c': sum(d[int(g.k):])}
    w = bracket(lambda u: area(u/sd) - area(-u/sd) - N(g.p), mp.mpf(0), 6*sd)
    m, none = 0, mp.mpf(1)
    while 1 - none <= N(g.q):
        m, none = m + 1, none*N(g.p)
        assert m < 2000
    return {'a': w, 'b': m}


def simpson_path(f, T, m=1200):
    X = [mp.mpf(0), mp.sqrt(5-2*mp.sqrt(mp.mpf(10)/7))/3, -mp.sqrt(5-2*mp.sqrt(mp.mpf(10)/7))/3,
         mp.sqrt(5+2*mp.sqrt(mp.mpf(10)/7))/3, -mp.sqrt(5+2*mp.sqrt(mp.mpf(10)/7))/3]
    a, b = (322+13*mp.sqrt(70))/900, (322-13*mp.sqrt(70))/900
    W = [mp.mpf(128)/225, a, a, b, b]
    h, s = mp.mpf(1)/m, [mp.mpf(0)]
    for i in range(m):
        c = (i + mp.mpf(1)/2)*h
        s.append(s[-1] + h/2*sum(w*f(T*(c+h/2*y)**2)*2*T*(c+h/2*y) for w, y in zip(W, X)))
    return s


@verifier('calc.kinematics')
def kinematics(g, route):
    if route == 'two_particles':
        d = sp.lambdify(t, g.vP - g.vQ, 'mpmath')
        z = [u for u in scan(d, 0, 60, 600) if u > 1e-6]
        assert len(z) == 1
        gap = simpson_path(d, z[0], 60)[-1]
        F = lambda T: simpson_path(d, T, 40)[-1]
        return {'a': z[0], 'b': abs(gap), 'c': bracket(F, z[0]*mp.mpf('1.05'), mp.mpf(60))}
    v, T = sp.lambdify(t, g.v, 'mpmath'), N(g.T)
    z = scan(v, 0, T, 700)
    cuts = [mp.mpf(0)] + z + [T]
    def between(a, b):
        shift = lambda u: v(a + u)
        return simpson_path(shift, b - a, 24)[-1]
    seg = [between(cuts[i], cuts[i+1]) for i in range(len(cuts)-1)]
    if route == 'rest_and_distance':
        h = mp.mpf('1e-6')
        acc = (8*(v(z[0]+h) - v(z[0]-h)) - (v(z[0]+2*h) - v(z[0]-2*h)))/(12*h)
        return {'a': [z], 'b': acc, 'c': sum(abs(s) for s in seg)}
    pos = [N(g.s0)]
    for s in seg:
        pos.append(pos[-1] + s)
    return {'a': pos[-1], 'b': max(abs(p) for p in pos)}


@verifier('geom.triangles_circles')
def geometry(g, route):
    if route == 'two_triangles':
        c, a, al = N(g.c), N(g.a), N(g.al)*mp.pi/180
        disc = (c*mp.cos(al))**2 - (c*c - a*a)
        bs = [c*mp.cos(al) + e*mp.sqrt(disc) for e in (1, -1)]
        assert min(bs) > 0
        ang = [mp.acos((a*a + b*b - c*c)/(2*a*b))*180/mp.pi for b in bs]
        ar = [abs(c*b*mp.sin(al))/2 for b in bs]
        return {'a': [ang], 'b': abs(ar[0] - ar[1])}
    if route == 'segment_equation':
        r, A = N(g.r), N(g.A)
        seg = lambda th: 2*mp.quad(lambda y: mp.sqrt(r*r - y*y), [r*mp.cos(th/2), r])
        th = bracket(lambda u: seg(u) - A, mp.mpf('0.05'), mp.pi - mp.mpf('1e-9'))
        P, Q = (r, mp.mpf(0)), (r*mp.cos(th), r*mp.sin(th))
        return {'a': th, 'b': r*th + mp.hypot(P[0]-Q[0], P[1]-Q[1])}
    be, de = N(g.B)*mp.pi/180, N(g.D)*mp.pi/180
    A, C = (N(g.AB), mp.mpf(0)), (N(g.BC)*mp.cos(be), N(g.BC)*mp.sin(be))
    AC, cd = mp.hypot(A[0]-C[0], A[1]-C[1]), N(g.CD)
    disc = (cd*mp.cos(de))**2 - (cd*cd - AC*AC)
    ads = [u for u in (cd*mp.cos(de) + mp.sqrt(disc), cd*mp.cos(de) - mp.sqrt(disc)) if u > 0]
    assert len(ads) == 1
    return {'a': AC, 'b': abs(A[0]*C[1] - A[1]*C[0])/2 + ads[0]*cd*mp.sin(de)/2}


@verifier('alg.proof')
def proof(g, route):
    if route == 'divisibility':
        return {'a': bool(all(g.f.subs(n, i) % g.d == 0 for i in range(1, 41)) and g.d > 1)}
    if route == 'series':
        r, tot = sp.Symbol('r'), sp.Integer(0)
        for i in range(1, 26):
            tot += g.u.subs(r, i)
            if sp.nsimplify(tot - g.U.subs(n, i)) != 0:
                return {'a': False}
        return {'a': True}
    if route == 'nth_derivative':
        ok, y, p = True, g.y, sp.Rational(2, 7)
        for i in range(1, 7):
            y = sp.diff(y, x)
            ok &= abs(sp.N(y.subs(x, p) - g.yn.subs(n, i).subs(x, p), 25)) < sp.Float('1e-12')*abs(sp.N(y.subs(x, p), 25))
        return {'a': bool(ok)}
    if 'c' in g:
        return {'a': all((i*i - int(g.c)) % 4 != 0 for i in range(4))}
    a, b = int(g.a), int(g.b)
    fa, fb = sp.factorint(a), sp.factorint(b)
    return {'a': set(fa) != set(fb) or len({sp.Rational(fa[q], fb[q]) for q in fa}) > 1}
