from fractions import Fraction as Fr
import itertools
import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket
from .d_statistics import least_squares, spread
from .e_calculus import near, rat as ratf
from .e_statistics import left, frac, rat, tail

n = sp.symbols('n')
N = lambda v: mp.mpmathify(sp.N(v, 30))


@verifier('stat.data_study')
def data_study(g, route):
    if route == 'two_lines':
        idx = sorted(int(w[1:]) for w in g if re.fullmatch(r'x\d', w))
        assert len(idx) == int(g.N)
        X, Y = [N(g[f'x{i}']) for i in idx], [N(g[f'y{i}']) for i in idx]
        a, b = least_squares(X, Y)
        c, d = least_squares(Y, X)
        meet = mp.lu_solve(mp.matrix([[a, -1], [1, -c]]), mp.matrix([-b, d]))
        return {'a': mp.sign(a)*mp.sqrt(a*c), 'b': (a, b), 'c': a*N(g.v) + b, 'd': c*N(g.w) + d, 'e': (meet[0], meet[1]), 'f': True}
    if route == 'frequency_table':
        val = [int(g[f'v{k}']) for k in range(6)]
        gap = [k for k in range(6) if f'f{k}' not in g]
        T, M = int(g.N), sp.Rational(g.mean)
        assert len(gap) == 2
        fits = []
        for p in range(T + 1):
            f = [int(g.get(f'f{k}', 0)) for k in range(6)]
            f[gap[0]], f[gap[1]] = p, T - sum(f) - p
            if f[gap[1]] >= 0 and sum(u*v for u, v in zip(f, val)) == M*T:
                fits.append(f)
        assert len(fits) == 1
        f = fits[0]
        raw = [v for v, u in zip(val, f) for _ in range(u)]
        k = int(g.k)
        both = sum(1 for i, j in itertools.permutations(range(T), 2) if raw[i] >= k and raw[j] >= k)
        s = spread([mp.mpf(v) for v in raw])[1]
        new = spread([N(g.a)*v + N(g.b) for v in raw])
        return {'a': [sp.Integer(f[gap[0]]), sp.Integer(f[gap[1]])], 'b': s, 'c': mp.mpf(both)/(T*(T-1)), 'd': [ratf(new[0]), new[1]], 'e': tail(g.M, mp.mpf(sum(1 for v in raw if v >= k))/T, g.c)}
    n1, n2, m1, m2, s1, s2 = (N(g[w]) for w in ('n1', 'n2', 'm1', 'm2', 's1', 's2'))
    W, V = [n1/2, n1/2, n2/2, n2/2], [m1-s1, m1+s1, m2-s2, m2+s2]
    mu = sum(w*v for w, v in zip(W, V))/sum(W)
    sd = mp.sqrt(sum(w*(v-mu)**2 for w, v in zip(W, V))/sum(W))
    a = N(g.Sn)/sd
    return {'a': mu, 'b': sd, 'c': [a, N(g.Mn) - a*mu], 'd': [(N(g.x0)-m1)/s1, (N(g.x0)-m2)/s2], 'e': left((m1 - N(g.lim))/s1)}


@verifier('stat.conditional_study')
def conditional_study(g, route):
    if route == 'day_by_day':
        a, b = frac(g.a), frac(g.b)
        def paths(k):
            for w in itertools.product((1, 0), repeat=k-1):
                w, p = (1,) + w, Fr(1)
                for u, v in zip(w, w[1:]):
                    p *= (a if u else b) if v else 1 - (a if u else b)
                yield w, p
        pr = [sum(p for w, p in paths(k) if w[-1]) for k in range(1, 9)]
        mid = sum(p for w, p in paths(3) if w[2] and w[1])
        form = [frac(g.form.subs(n, k)) for k in range(1, 9)]
        lim = sp.Rational(b.numerator, b.denominator)/(1 - rat(a) + rat(b))
        p = mp.mpf(1)
        for _ in range(3000):
            p = p*N(rat(a)) + (1-p)*N(rat(b))
        assert near(p, N(lim))
        return {'a': rat(pr[2]), 'b': rat(mid/pr[2]), 'c': all(v == frac(g.k)*u + frac(g.b2) for u, v in zip(pr, pr[1:])), 'd': form == pr, 'e': lim}
    if route == 'moving_counters':
        def play(extra=0):
            A = [1]*int(g.r1) + [0]*int(g.w1)
            B = [1]*int(g.r2) + [0]*(int(g.w2) + extra)
            return [(u, v) for u in A for v in B + [u]]
        P = play()
        pr = lambda c, S=P: Fr(sum(1 for w in S if c(w)), len(S))
        e = pr(lambda w: w[1])
        bk = pr(lambda w: w[0] and w[1])/e
        fit = [k for k in range(1, 60) if pr(lambda w: w[1], play(k)) == frac(g.new)]
        assert len(fit) == 1
        X = [pr(lambda w, k=k: sum(w) == k) for k in range(3)]
        return {'a': rat(e), 'b': rat(bk), 'c': bool(bk != pr(lambda w: w[0])), 'd': [tuple(rat(v) for v in X), rat(Fr(sum(sum(w) for w in P), len(P)))], 'e': sp.Integer(fit[0])}
    k, u, c = frac(g.k), frac(g.u), frac(g.c)
    top = min(mp.mpf(1), 1/N(g.k))
    x = ratf(bracket(lambda s: 1 - (1-s)*(1 - N(g.k)*s) - N(g.u), mp.mpf(0), top))
    X = frac(x)
    Y = k*X
    cell = {(i, j): (X if i else 1-X)*(Y if j else 1-Y) for i in (0, 1) for j in (0, 1)}
    assert 1 - cell[0, 0] == u
    one = cell[1, 0] + cell[0, 1]
    q = X.denominator*c.denominator
    ok = [Fr(i, q) for i in range(q+1) if all(v >= 0 for v in (X - Fr(i, q), c - Fr(i, q), 1 - X - c + Fr(i, q)))]
    return {'a': x, 'b': rat(one), 'c': rat(cell[1, 0]/one), 'd': True, 'e': [rat(min(ok)), rat(max(ok))], 'f': rat(1 - (1-X)*(1-c))}
