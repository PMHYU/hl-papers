import itertools, math
import mpmath as mp
import sympy as sp
from ..core import verifier

x, k, n, r_ = sp.symbols('x k n r')
N = lambda v: mp.mpmathify(sp.N(v, 30))


def scrub(v):
    return mp.mpf(0) if abs(v) < mp.mpf('1e-22') else v


@verifier('alg.binomial')
def binomial(g, route):
    if route == 'unknown_coefficient':
        P = sp.Poly(1, x)
        for _ in range(int(g.n)):
            P = P*sp.Poly(g.a + k*x, x)
        s = [v for v in sp.solve(P.coeff_monomial(g.xi) - g.m*P.coeff_monomial(g.xj), k) if v.is_real and v > 0]
        assert len(s) == 1
        return {'a': s[0]}
    if route == 'product':
        return {'a': sp.expand(sp.expand(g.P*sp.expand(g.Q**int(g.n)))).as_independent(x)[0]}
    f = sp.lambdify(x, g.f, 'mpmath')
    c = mp.taylor(f, 0, 2)
    c = [sp.nsimplify(sp.Float(str(mp.chop(v)), 22), rational=True, tolerance=1e-14) for v in c]
    inner = next(p.base for p in g.f.atoms(sp.Pow) if p.exp.is_Rational and not p.exp.is_Integer)
    R = abs(sp.solve(inner, x)[0])
    X = g.X
    ratio = sp.nsimplify(sp.Float(str(N(g.goal)/f(N(X))), 20), rational=True, tolerance=1e-14)
    return {'a': c[0] + c[1]*x + c[2]*x**2, 'b': (-R, R), 'c': ratio*(c[0] + c[1]*X + c[2]*X**2)}


@verifier('alg.counting')
def counting(g, route):
    if route == 'row':
        m, w = int(g.m), int(g.w)
        fm = math.factorial(m)*math.factorial(w)
        pats = [set(c) for c in itertools.combinations(range(m+w), w)]
        block = lambda c: max(c) - min(c) == len(c) - 1
        t = g._words['c']
        if 'no two' in t:
            ok = [c for c in pats if not any(i+1 in c for i in c)]
        elif 'each end' in t:
            ok = [c for c in pats if 0 not in c and m+w-1 not in c]
        else:
            ok = [c for c in pats if block(c) and block(set(range(m+w)) - c)]
        return {'a': len(pats)*fm, 'b': sum(map(block, pats))*fm, 'c': len(ok)*fm}
    if route == 'committee':
        m, w, c = int(g.m), int(g.w), int(g.c)
        cnt = [0]*(c+1)
        for t in itertools.combinations(range(m+w), c):
            cnt[sum(i < m for i in t)] += 1
        last = sum(cnt[int(g.l):]) if 'l' in g else sum(v for i, v in enumerate(cnt) if i > c-i)
        assert ('at least' in g._words['c']) == ('l' in g)
        return {'a': sum(cnt), 'b': cnt[int(g.j)], 'c': last}
    ps = list(itertools.permutations(range(int(g.lo), int(g.top)+1), int(g.d)))
    val = lambda t: int(''.join(map(str, t)))
    return {'a': len(ps), 'b': sum(t[-1] % 2 == 0 for t in ps), 'c': sum(t[-1] % 2 and val(t) > int(g.lim) for t in ps)}


@verifier('alg.partial_fractions')
def partial(g, route):
    if route == 'expansion':
        f = g.num/(g.u*g.v)
        d = [sp.diff(f, x, i).subs(x, 0)/math.factorial(i) for i in range(3)]
        R = min(abs(t) for t in sp.solve(g.u*g.v, x))
        return {'a': f, 'b': sum(c*x**i for i, c in enumerate(d)), 'c': (-R, R)}
    if route == 'integral':
        f = g.num/g.den
        return {'a': f, 'b': mp.quad(sp.lambdify(x, f, 'mpmath'), mp.linspace(N(g.lo), N(g.hi), 6))}
    u = g.c/((g.u if 'u' in g else r_)*g.v)
    class Sum:
        def agrees_with(self, e):
            tot = 0
            for i in range(1, 9):
                tot += u.subs(r_, i)
                if sp.simplify(e.subs(n, i) - tot) != 0:
                    return False
            return e.free_symbols == {n}
    return {'a': u, 'b': Sum(), 'c': mp.nsum(lambda i: sp.lambdify(r_, u, 'mpmath')(mp.mpf(i)), [1, mp.inf], method='euler-maclaurin')}


@verifier('alg.complex_forms')
def complex_forms(g, route):
    if route == 'roots':
        w, m = N(g.w), int(g.n)
        z = mp.polyroots([1] + [0]*(m-1) + [-w], maxsteps=400, extraprec=300)
        z = sorted(z, key=mp.arg)
        pts = [(mp.re(v), mp.im(v)) for v in z]
        nxt = list(zip(pts, pts[1:] + pts[:1]))
        area = abs(sum(a[0]*b[1] - a[1]*b[0] for a, b in nxt))/2
        per = sum(mp.hypot(a[0]-b[0], a[1]-b[1]) for a, b in nxt)
        return {'a': [z], 'b': area if 'area' in g._words['b'] else per}
    z = N(g.z)
    def first(v, ok):
        p = mp.mpc(1)
        for i in range(1, 60):
            p *= v/abs(v)
            if ok(p):
                return i
    if route == 'mod_arg':
        w = z/N(g.w)
        real = (lambda p: abs(p.imag) < 1e-15 and p.real > 0) if 'positive real' in g._words['c'] else (lambda p: abs(p.imag) < 1e-15)
        return {'a': [z, N(g.w)], 'b': w, 'c': first(w, real)}
    p = mp.mpc(1)
    for _ in range(int(g.n)):
        p *= z
    return {'a': z, 'b': mp.mpc(scrub(p.real), scrub(p.imag)), 'c': first(z, lambda v: abs(v.real) < 1e-15)}


@verifier('alg.systems')
def systems(g, route):
    X, Y, Z, a, b, c = sp.symbols('x y z a b c')
    if route == 'infinite_solutions':
        A, B = sp.symbols('A B')
        rows = [[e.coeff(v) for v in (X, Y, Z)] for e in (sp.expand(g.e1), sp.expand(g.e2))] + [[sp.expand(g.e3).coeff(X), sp.expand(g.e3).coeff(Y), A]]
        av = sp.solve(sp.Matrix(rows).det(), A)
        assert len(av) == 1
        M = sp.Matrix(rows).subs(A, av[0])
        null = M.T.nullspace()[0]
        bv = sp.solve((null.T*sp.Matrix([g.b1, g.b2, B]))[0], B)
        s = sp.solve([g.e1 - g.b1, g.e2 - g.b2], [X, Y], dict=True)[0]
        p = [s[X].subs(Z, 0), s[Y].subs(Z, 0), 0]
        q = [s[X].subs(Z, 1), s[Y].subs(Z, 1), 1]
        return {'a': av[0], 'b': bv[0], 'c': [(p, [u-v for u, v in zip(q, p)])]}
    if route == 'curve_fit':
        return {'a': fit(g)}
    M = sp.Matrix(3, 3, lambda i, j: g.get(f'm{i}{j}', 0))
    return {'a': True, 'b': tuple(M.inv()*sp.Matrix([g.t0, g.t1, g.t2]))}


def fit(g):
    a, b, c = sp.symbols('a b c')
    f = a*x**int(g.deg) + b*x + c
    s = sp.solve([f.subs(x, g.x1) - g.y1, f.subs(x, g.x2) - g.y2, sp.diff(f, x).subs(x, g.x3) - g.m], [a, b, c], dict=True)
    assert len(s) == 1 and len(s[0]) == 3
    return tuple(s[0][v] for v in (a, b, c))


@verifier('alg.finance')
def finance(g, route):
    def steps(v, move, goal):
        i = 0
        while v <= goal:
            v, i = move(v), i + 1
            assert i < 5000
        return i
    if route == 'compound':
        t = g._text
        m = 4 if 'quarterly' in t else 12 if 'monthly' in t else 2
        j = 1 + N(g.rate)/(100*m)
        v = N(g.P)
        for _ in range(m*int(g.yrs)):
            v *= j
        return {'a': v, 'b': steps(N(g.P), lambda u: u*j, N(g.goal))}
    if route == 'deposits':
        j = 1 + N(g.rate)/100
        v = mp.mpf(0)
        for _ in range(int(g.n)):
            v = (v + N(g.D))*j
        assert abs(N(g.g) - j) < 1e-15
        return {'a': True, 'b': v, 'c': steps(mp.mpf(0), lambda u: (u + N(g.D))*j, N(g.goal))}
    if route == 'depreciation':
        d, u = 1 - N(g.d)/100, 1 + N(g.up)/100
        v = N(g.P)
        for _ in range(int(g.yrs)):
            v *= d
        from .a_short1 import bracket
        return {'a': v, 'b': bracket(lambda t: N(g.W)*u**t - N(g.P)*d**t, mp.mpf(0), mp.mpf(200))}
    from .a_short1 import bracket
    f = lambda t: mp.log(N(g.N0)) + t/N(g.mins)*mp.log(2)
    return {'a': mp.exp(f(60*N(g.hrs))), 'b': bracket(lambda t: f(t) - N(g.goal)*mp.log(10), mp.mpf(0), mp.mpf(10000))}
