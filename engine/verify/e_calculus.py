import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

x, n = sp.symbols('x n')
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e, *v: sp.lambdify(v or (x,), e, 'mpmath')
near = lambda a, b, t=1e-10: abs(a - b) <= t*max(1, abs(a), abs(b))
quad = lambda f, a, b, k=9: mp.quad(f, mp.linspace(a, b, k))
rat = lambda v: sp.nsimplify(sp.Float(str(mp.re(v)), 22), rational=True, tolerance=1e-14)


def matches(f, g, pts):
    return all(near(f(mp.mpf(p)), g(mp.mpf(p))) for p in pts)


def fitted(f, m, at=0):
    M, rad = 64, mp.mpf('.05')
    vals = [mp.mpc(f(rad*mp.expjpi(mp.mpf(2)*j/M))) for j in range(M)]
    return [rat(sum(v*mp.expjpi(-mp.mpf(2)*j*i/M) for j, v in enumerate(vals))/M/rad**i) for i in range(m+1)]


def limit0(f):
    M, rad = 64, mp.mpf('.04')
    return rat(sum(mp.mpc(f(rad*mp.expjpi(mp.mpf(2)*(j+mp.mpf('.5'))/M))) for j in range(M))/M)


@verifier('calc.curve_study')
def curve_study(g, route):
    f = fn(g.f)
    d1, d2 = (lambda u: mp.diff(f, u)), (lambda u: mp.diff(f, u, 2))
    if route == 'log_quotient':
        P = scan(d1, mp.mpf('.0403'), 6, 500)
        W = scan(d2, mp.mpf('.0403'), 9, 700)
        z = scan(f, mp.mpf('.0403'), 6, 500)
        assert len(P) == len(W) == len(z) == 1
        return {'a': matches(d1, fn(g.f1), ('.3', '1.7', '4.1')), 'b': (P[0], f(P[0])), 'c': matches(d2, fn(g.f2), ('.3', '1.7', '4.1')), 'd': W[0], 'e': True,
                'f': quad(f, z[0], N(g.u))}
    if route == 'quadratic_exponential':
        T = scan(lambda u: mp.atan(d1(u)), mp.mpf('-12.013'), mp.mpf('12.017'), 1201)
        assert len(T) == 2
        T.sort(key=f)
        W = scan(lambda u: mp.atan(d2(u)), min(T) - 4, max(T) + 4, 900)
        assert len(W) == 2 and abs(f(T[0])) < 1e-18
        side = 1 if T[1] > T[0] else -1
        assert f(T[1] + side*60) < f(T[1])/50 and f(T[0] - side*60) > f(T[1])*3
        a, b = sorted((mp.mpf(0), T[0]))
        return {'a': SlopeOf(g.f), 'b': [(T[1], f(T[1])), (rat(T[0]), 0)], 'c': [W], 'd': True, 'e': (0, f(T[1])), 'f': quad(f, a, b)}
    m = [b for b in range(1, 9) if abs(f(mp.pi/b)) < 1e-20][-1]
    T = mp.pi/m
    assert all(f(T*(i+mp.mpf('.5')))*(-1)**i > 0 for i in range(6))
    A = [abs(quad(f, i*T, (i+1)*T)) for i in range(4)]
    s = [t for t in scan(d1, mp.mpf('.0101'), T, 300)]
    G, h = fn(g.G), fn(g.h)
    return {'a': SlopeOf(g.f), 'b': s[0], 'c': matches(lambda u: mp.diff(G, u), h, ('.2', '1.1', '2.9')), 'd': A[0], 'e': all(near(A[i+1], N(g.rt)*A[i]) for i in range(3)),
            'f': quad(lambda t: abs(f(t)), 0, 12*T, 13)/(1 - mp.exp(-12*T*(-mp.log(A[1]/A[0])/T)))}


class SlopeOf:
    def __init__(self, e):
        self.f = fn(e)

    def agrees_with(self, a):
        return matches(fn(a), lambda u: mp.diff(self.f, u), ('.21', '.83', '1.37', '2.3'))


@verifier('calc.reduction')
def reduction(g, route):
    if route == 'logarithm':
        w = fn(g.w) if 'w' in g else (lambda u: mp.mpf(1))
        I = lambda m: quad(lambda u: w(u)*mp.log(u)**m, 1, mp.e)
        v = [I(m) for m in range(7)]
        y = fn(g.y)
        k, lb, ub = fn(g.nk, n), fn(g.lb, n), fn(g.ub, n)
        return {'a': v[0], 'b': all(near(v[m], N(g.bd) - k(m)*v[m-1]) for m in range(1, 7)), 'c': v[2], 'd': mp.pi*quad(lambda u: y(u)**2, 1, mp.e),
                'e': all(v[i+1] < v[i] for i in range(6)), 'f': all(lb(m) < v[m] < ub(m) for m in range(1, 7))}
    if route == 'tangent':
        I = lambda m: quad(lambda u: mp.tan(N(g.kx.coeff(x, 1))*u)**m, 0, N(g.up))
        v = [I(m) for m in range(9)]
        M = int(re.search(r'I_(\d)', g._asked['c'])[1])
        y, rr, lb, ub = fn(g.y), fn(g.rr, n), fn(g.lb, n), fn(g.ub, n)
        return {'a': v[1], 'b': all(near(v[m] + v[m-2], rr(m)) for m in range(2, 9)), 'c': v[M], 'd': mp.pi*quad(lambda u: y(u)**2, 0, N(g.up)),
                'e': all(v[m] < v[m-2] for m in range(2, 9)), 'f': all(lb(m) < v[m] < ub(m) for m in range(2, 9))}
    h, a = fn(g.h), N(g.a)
    v = [quad(lambda u: u**m*h(u), 0, a) for m in range(8)]
    M = int(re.search(r'I_(\d)', g._asked['c'])[1])
    nk, bd, ub = fn(g.nk, n), fn(g.bd, n), fn(g.ub, n)
    k = N(g.get('k', 1))
    s = N(g.s)
    form = lambda m: mp.factorial(m)/k**(m+1)*(1 - N(g.es)*sum(s**r/mp.factorial(r) for r in range(m+1)))
    return {'a': v[0], 'b': all(near(v[m], nk(m)*v[m-1] - bd(m)) for m in range(1, 8)), 'c': v[M], 'd': all(near(v[m], form(m)) for m in range(8)),
            'e': all(0 < v[m] < ub(m) for m in range(8)), 'f': near(sum(s**r/mp.factorial(r) for r in range(80)), N(g.lim))}


@verifier('calc.series_study')
def series_study(g, route):
    poly = lambda c: sum(a*x**i for i, a in enumerate(c))
    if route == 'logarithm_of_sine':
        f, f2 = fn(g.f), fn(g.f2)
        P = ('.05', '-.11', '.2')
        d = lambda j: (lambda u: mp.diff(f, u, j))
        fc = fitted(fn(g.fc), 3)
        return {'a': matches(d(2), f2, P), 'b': matches(d(3), lambda u: -d(1)(u)*d(2)(u), P), 'c': poly(fitted(f, 3)), 'd(i)': poly(fitted(fn(g.f3), 3)),
                'd(ii)': sp.expand(poly(fc) - g.sc) == 0, 'e': limit0(fn(g.lim))}
    if route == 'from_an_equation':
        f = fn(g.f)
        P = ('.1', '-.31', '.52')
        s = 1 if re.search(r'\+x', g._words['a']) else -1
        sg = lambda w: -1 if re.search(r"=\s*-", w) else 1
        tau, lm = N(g.tau) if 'tau' in g else sg(g._words['a']), N(g.lm) if 'lm' in g else sg(g._words['b'])
        c = fitted(f, 3)
        e = fitted(fn(g.gs), 2)
        return {'a': matches(lambda u: (1 + s*u*u)*mp.diff(f, u, 2) + s*u*mp.diff(f, u), lambda u: tau*f(u), P), 'b': near(6*N(c[3]), lm*N(c[1])), 'c': poly(c), 'd': limit0(fn(g.lim)),
                'e': next(a*x**i for i, a in enumerate(e) if a != 0) if 'first non-zero' in g._words['e'] else poly(e)}
    G = fn(g.g)
    c = fitted(G, 4)
    k = mp.sqrt(-N(c[2]))
    return {'a(i)': poly(c), 'a(ii)': (-1/k, 1/k), 'b': poly(fitted(fn(g.at), 5)), 'c': limit0(fn(g.lim)), 'd': near(mp.atan(N(g.u)) + mp.atan(N(g.v)), N(g.qp)),
            'e': 4*sum(sp.Rational(w) - sp.Rational(w)**3/3 for w in (g.u, g.v))}
