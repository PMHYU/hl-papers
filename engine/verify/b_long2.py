import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

t, x, y, v, k, Sg, Pp, h, u, N_, a, b, c = sp.symbols('t x y v k S P h u N a b c')
N = lambda e: mp.mpmathify(sp.N(e, 30))


def taylor(f, x0, y0, x1, steps=60):
    x0, x1, yv = mp.mpf(x0), mp.mpf(x1), mp.mpf(y0)
    H = (x1 - x0)/steps
    for i in range(steps):
        X, T = x0 + i*H, []
        for j in range(1, 8):
            n = 2*j
            hh = H/n
            z0, z1 = yv, yv + hh*f(X, yv)
            for m in range(1, n):
                z0, z1 = z1, z0 + 2*hh*f(X + m*hh, z1)
            row = [(z0 + z1 + hh*f(X+H, z1))/2]
            for q in range(1, j):
                row.append(row[-1] + (row[-1] - T[-1][q-1])/((mp.mpf(j)/(j-q))**2 - 1))
            T.append(row)
        yv = T[-1][-1]
    return yv


def euler(f, x0, y0, h_, x1):
    X, Yv = sp.Rational(x0), N(y0)
    assert h_ > 0 and (x1 - X) / h_ < 500
    while X < x1:
        Yv += N(h_)*f(N(X), Yv)
        X += h_
    assert X == x1
    return Yv


@verifier('calc.differential_equations')
def de(g, route):
    if route == 'mixing_tank':
        vol = lambda T: N(g.V0) + (N(g.inn) - N(g.out))*T
        model = lambda T, s: N(g.c)*N(g.inn) - N(g.out)*s/vol(T)
        printed = sp.lambdify((t, Sg), g.rate, 'mpmath')
        agree = all(abs(model(T, s) - printed(T, s)) < 1e-18 for T, s in ((mp.mpf(1), 3), (mp.mpf(7), 40), (mp.mpf('2.5'), 11)))
        S0 = g.get('S0', sp.Integer(0))
        full = sp.Rational(g.full - g.V0, g.inn - g.out)
        ev = euler(model, 0, S0, g.h, g.te)
        tv = taylor(model, 0, S0, N(g.te), 6)
        return {'a': agree, 'b': NumericSolution(model, 0, S0), 'c': taylor(model, 0, S0, N(full), 24), 'd(i)': ev, 'd(ii)': abs(ev - tv)}
    if route == 'logistic':
        cap = [r for r in sp.solve(g.rate.subs(k, 1), Pp) if r != 0][0]
        pf = all(abs(N(cap/(p*(cap-p)) - g.pf.subs(Pp, p))) < 1e-18 for p in (sp.Integer(7), sp.Rational(31, 2)))
        f = lambda kk: (lambda T, p: kk*p*(1 - p/N(cap)))
        kk = _k(f, g)
        sol = sp.lambdify((t, k), g.sol, 'mpmath')
        good = all(abs(sol(T, kk) - taylor(f(kk), 0, g.P0, T, 8)) < 1e-9 for T in (mp.mpf(1), mp.mpf(4)))
        when = lambda level: mp.quad(lambda p: 1/f(kk)(0, p), mp.linspace(N(g.P0), level, 7))
        best = bracket(lambda p: mp.diff(lambda s: f(kk)(0, s), p), mp.mpf(1), N(cap) - 1)
        return {'a': pf, 'b': good and abs(sol(0, kk) - N(g.P0)) < 1e-20, 'c': kk, 'd': when(best), 'e': when(N(g.pc)*N(cap)/100)}
    f = sp.lambdify((x, y), g.f, 'mpmath')
    ev = euler(f, 1, g.y0, g.h, g.xe)
    tv = taylor(f, 1, g.y0, N(g.xe), 12)
    red = sp.lambdify(v, g.rhs, 'mpmath')
    sub_ok = all(abs(f(X, V*X) - V - red(V)) < 1e-18 for X, V in ((mp.mpf('1.3'), mp.mpf('.7')), (mp.mpf(2), mp.mpf('1.9'))))
    pts = [taylor(f, 1, g.y0, 1 + (N(g.xe)-1)*i/5, 4) if i else N(g.y0) for i in range(6)]
    gr = [f(1 + (N(g.xe)-1)*i/5, p) for i, p in enumerate(pts)]
    up = all(gr[i] < gr[i+1] for i in range(5))
    down = all(gr[i] > gr[i+1] for i in range(5))
    said = 'less than the exact' in g._words['e']
    return {'a': ev, 'b': sub_ok, 'c': NumericSolution(f, 1, g.y0), 'd': abs(ev - tv), 'e': (up and said and ev < tv) or (down and not said and ev > tv)}


def _k(f, g):
    unit = f(mp.mpf(1))
    return mp.quad(lambda p: 1/unit(0, p), mp.linspace(N(g.P0), N(g.P1), 7))/N(g.t1)


class NumericSolution:
    def __init__(self, f, x0, y0):
        self.f, self.x0, self.y0 = f, x0, y0

    def agrees_with(self, expr):
        s = sorted(expr.free_symbols, key=str)
        assert len(s) == 1
        F = sp.lambdify(s[0], expr, 'mpmath')
        return abs(F(mp.mpf(self.x0)) - N(self.y0)) < 1e-15 and all(
            abs(F(p) - taylor(self.f, self.x0, self.y0, p, 6)) < 1e-10*max(1, abs(F(p))) for p in (self.x0 + mp.mpf('.08'), self.x0 + mp.mpf('.17'), self.x0 + mp.mpf('.21')))


def chord(f, p, q):
    F, p, q = sp.lambdify(x, f, 'mpmath'), mp.mpf(p), mp.mpf(q)
    g = (F(q) - F(p))/(q - p)
    return bracket(lambda m: mp.diff(F, m) - g, p, q)


@verifier('p3.chord_mean')
def chord_mean(g, route):
    pairs = [(1, 3), (mp.mpf('.6'), mp.mpf('2.2')), (2, 7)]
    is_mean = lambda f, m: all(abs(chord(f, p, q) - sp.lambdify((a, b), m, 'mpmath')(mp.mpf(p), mp.mpf(q))) < 1e-14 for p, q in pairs)
    if route == 'logarithmic':
        L = lambda p, q: chord(g.f3, p, q)
        H, Hp = sp.lambdify(u, g.H, 'mpmath'), sp.lambdify(u, g.Hp, 'mpmath')
        grid = [1 + mp.mpf(i)/7 for i in range(1, 60)]
        v2 = L(int(g.p2), int(g.w2))
        lim = Limit(lambda A: L(A, A + mp.mpf('1e-7')))
        return {'a(i)': chord(g.f1, int(g.p), int(g.w)), 'a(ii)': is_mean(g.f1, g.m1), 'b': is_mean(g.f2, g.m2), 'c(i)': is_mean(g.f3, g.L),
                'c(ii)': v2 if mp.sqrt(int(g.p2)*int(g.w2)) < v2 < mp.mpf(int(g.p2)+int(g.w2))/2 else mp.nan,
                'd(i)': all(abs(mp.diff(H, s) - Hp(s)) < 1e-14 for s in grid[::6]), 'd(ii)': all(H(s) > 0 for s in grid),
                'e': all(mp.sqrt(mp.mpf(p)*q) < L(p, q) for p, q in pairs + [(1, 50), (3, mp.mpf('3.1'))]), 'f': lim}
    if route == 'exponential':
        E = lambda p, q: chord(g.f2, p, q)
        d = sp.lambdify(h, g.d, 'mpmath')
        gap = lambda A, B: E(A, B) - (mp.mpf(A)+B)/2
        core = lambda s: (mp.exp(s/2) - mp.exp(-s/2))/s
        ser = sp.lambdify(h, g.ser, 'mpmath')
        q = lambda s: gap(1, 1 + s)/s**2
        coef = (4*q(mp.mpf('.01')) - q(mp.mpf('.02')))/3
        Nn = int(mp.nint(1/coef))
        assert abs(1/coef - Nn) < 1e-3
        return {'a': is_mean(g.f1, g.m1), 'b(i)': is_mean(g.f2, g.E), 'b(ii)': [E(int(g.p), int(g.w)), E(int(g.ps), int(g.ws))],
                'c(i)': all(abs(E(int(g.ps), int(g.ws)) - E(int(g.p), int(g.w)) - (int(g.ps) - int(g.p))) < 1e-14 for _ in (0,)), 'c(ii)': all(abs(E(p+s, q_+s) - E(p, q_) - s) < 1e-14 for p, q_ in pairs for s in (1, mp.mpf('2.5'))), 'd': all(abs(gap(p, p+s) - d(s)) < 1e-14 for p in (1, 2) for s in (mp.mpf('.4'), 1, 3)),
                'e(i)': all(abs((core(mp.mpf(s)) - ser(mp.mpf(s)))/mp.mpf(s)**6 - mp.mpf(1)/322560) < 1e-8 for s in ('.1', '.2')), 'e(ii)': all(gap(1, 1+mp.mpf(i)/3) > 0 for i in range(1, 30)),
                'f(i)': h**2/Nn, 'f(ii)': mp.sqrt(Nn*N(g.dl)), 'f(iii)': bracket(lambda s: gap(1, 1 + s) - N(g.dl), mp.mpf(1), mp.mpf(4))}
    P, W = int(g.p), int(g.w)
    M = lambda e, p=P, q=W: chord(x**e, p, q)
    half = sp.Rational(1, 2)
    order = [M(-1), M(half), M(2), M(3), M(int(g.N))]
    return {'a': is_mean(x**2, g.m1), 'b(i)': is_mean(x**3, g.m3), 'b(ii)': M(3), 'c': all(M(3, p, q) > M(2, p, q) for p, q in pairs + [(5, mp.mpf('5.2'))]), 'd(i)': is_mean(x**half, g.mh),
            'd(ii)': MeanOf(lambda p, q: M(-1, p, q)), 'e': all(abs(M(e, s*mp.mpf(p), s*mp.mpf(q)) - s*M(e, p, q)) < 1e-14 for e in (3, -2, half) for p, q in pairs for s in (2, mp.mpf('.7'))),
            'f(i)': [M(-1), M(2), M(int(g.N))], 'f(ii)': all(order[i] < order[i+1] for i in range(4)), 'g(i)': chord(g.gx, P, W), 'g(ii)': M(half) < chord(g.gx, P, W) < M(2)}


class MeanOf:
    def __init__(self, f):
        self.f = f

    def agrees_with(self, expr):
        F = sp.lambdify(sorted(expr.free_symbols, key=str), expr, 'mpmath')
        return all(abs(F(mp.mpf(p), mp.mpf(q)) - self.f(p, q)) < 1e-14 for p, q in ((1, 3), (2, 7), (mp.mpf('.6'), mp.mpf('2.2'))))


class Limit:
    def __init__(self, f):
        self.f = f

    def agrees_with(self, expr):
        F = sp.lambdify(sorted(expr.free_symbols, key=str), expr, 'mpmath')
        return all(abs(F(mp.mpf(s)) - self.f(mp.mpf(s))) < 1e-6 for s in (1, 2, 5))
