import itertools
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket, scan
from .e_calculus import N, fn, near, quad, rat
from .g_analysis import Known

x, n, r, m, y, z = sp.symbols('x n r m y z')
F = sp.Rational


def zeros(e, v=x):
    return mp.polyroots([N(c) for c in sp.Poly(e, v).all_coeffs()], maxsteps=400, extraprec=200)


def whole(v):
    v = mp.re(v)
    return int(mp.nint(v)) if abs(v - mp.nint(v)) < 1e-9*max(1, abs(v)) else mp.nan


@verifier('p3.polynomial_roots')
def polynomial_roots(g, route):
    if route == 'cubic_graphs':
        f = fn(g.f)
        a, b = int(g.a), int(g.b)
        rts = sorted(whole(v) for v in zeros(g.f))
        assert a in rts and b in rts
        other = sum(rts) - a - b
        M = mp.mpf(a + b)/2
        sl = mp.diff(f, M)
        cub = lambda t, al, be, ga: (t-al)*(t-be)*(t-ga)
        trip = [(1, 4, -2), (-3, 2, mp.mpf('5.5')), (0, 1, 7)]
        infl = lambda F_, lo, hi: bracket(lambda t: mp.diff(F_, t, 2), mp.mpf(lo), mp.mpf(hi))
        G = lambda t, c: t**3 + c[0]*t**2 + c[1]*t + c[2]
        sets = [(1, -4, 2), (-6, 2, 5), (mp.mpf('2.5'), 3, -1)]
        b0, e0 = int(g.b0), int(g.e0)
        u = -mp.mpf(b0)/3
        dd = [t for t in scan(lambda s: (u-s)*u*(u+s) + e0, mp.mpf('.01'), 30) if t > 0]
        assert len(dd) == 1
        return {'a(i)': rat(infl(f, -40, 41)), 'a(ii)': all(near(infl(lambda t, w=w: cub(t, *w), -40, 41), mp.fsum(w)/3) for w in trip), 'b(i)': rat(sl)*x + rat(f(M) - sl*M), 'b(ii)': near(M - f(M)/sl, other) and abs(f(other)) < 1e-15,
                'c(i)': all(near(cub(t, *w), ((t - mp.mpf(w[0]+w[1])/2)**2 - (mp.mpf(w[1]-w[0])/2)**2)*(t - w[2])) for w in trip for t in (mp.mpf(3), mp.mpf('-1.3'))),
                'c(ii)': all(near(c_ - cub(c_, *w)/mp.diff(lambda t: cub(t, *w), c_), w[2]) for w in trip for c_ in [mp.mpf(w[0]+w[1])/2]),
                'd(i)': all(near(G(t - mp.mpf(c[0])/3, c) - G(-mp.mpf(c[0])/3, c), t**3 + (c[1] - mp.mpf(c[0])**2/3)*t) for c in sets for t in (mp.mpf(2), mp.mpf('-.7'))),
                'd(ii)': all(near(G(i_+t, c) + G(i_-t, c), 2*G(i_, c)) for c in sets for i_ in [-mp.mpf(c[0])/3] for t in (1, mp.mpf('2.3'))), 'e(i)': near(sum([mp.mpf(2), 5, 8])/3, 5), 'e(ii)': [[whole(u - dd[0]), whole(u), whole(u + dd[0])]]}
    if route == 'power_sums':
        ps = lambda e, j: whole(mp.fsum(v**j for v in zeros(e)))
        s, k = ps(g.f, 1), int(g.N)
        r2 = sorted((mp.re(v) for v in zeros(g.f2)), reverse=True)
        tests = [(3, 1), (-2, 5), (4, -3)]
        S = lambda c, j: mp.fsum(v**j for v in zeros(x**2 - c[0]*x + c[1]))
        lim, j = mp.mpf(10)**int(g.ks), 1
        while abs(r2[0]**j - mp.nint(r2[0]**j)) >= lim or abs(r2[1]) >= 1 or j < 3 and abs(r2[1])**j >= lim:
            j += 1
        while j > 1 and abs(r2[1])**(j-1) < lim:
            j -= 1
        U1, U2, U3 = int(g.U1), int(g.U2), int(g.U3)
        e2 = F(U1**2 - U2, 2)
        e3 = F(U1**3 - 3*U1*U2 + 2*U3, 6)
        c3 = [(2, -3, 4), (1, 5, -2)]
        T = lambda c, i: mp.fsum(v**i for v in zeros(x**3 - c[0]*x**2 + c[1]*x - c[2]))
        return {'a(i)': [s, ps(g.f, 2)], 'a(ii)': all(near(S(c, i+2), c[0]*S(c, i+1) - c[1]*S(c, i), 1e-9) for c in tests for i in (0, 1, 4)), 'a(iii)': ps(g.f, k), 'b': all(abs(S(c, i) - mp.nint(mp.re(S(c, i)))) < 1e-8 for c in tests for i in range(7)),
                'c(i)': [r2], 'c(ii)': abs(r2[1]) < 1, 'c(iii)': j, 'd(i)': all(near(T(c, 2), c[0]**2 - 2*c[1], 1e-9) for c in c3), 'd(ii)': all(near(T(c, i+3), c[0]*T(c, i+2) - c[1]*T(c, i+1) + c[2]*T(c, i), 1e-9) for c in c3 for i in (0, 1, 2)),
                'd(iii)': [e3, whole(mp.fsum(v**4 for v in zeros(x**3 - U1*x**2 + e2*x - e3)))]}
    w = mp.expjpi(mp.mpf(2)/3)
    c, K = mp.mpc(N(g.c)), int(g.K)
    rts = mp.polyroots([1, -3*c, 3*c*c, -c**3 - K], maxsteps=500, extraprec=300)
    sides = [abs(rts[i] - rts[j]) for i, j in ((0, 1), (1, 2), (0, 2))]
    a, b = rts[1] - rts[0], rts[2] - rts[0]
    A, B = mp.mpc(N(g.A)), mp.mpc(N(g.B))
    d = abs(A - B)
    mid, up = (A + B)/2, (B - A)/d*mp.mpc(0, 1)*d*mp.sqrt(3)/2
    third = [mid + up, mid - up]
    ok3 = lambda t: near(abs(t - A), d) and near(abs(t - B), d)
    assert all(map(ok3, third))
    tri = [(0, 1, mp.expjpi(mp.mpf(1)/3)), (A, B, third[0]), tuple(rts)]
    form = lambda p_, q_, r_: sorted([abs(u - v) for u, v in itertools.combinations(mp.polyroots([1, p_, q_, r_], maxsteps=500, extraprec=300), 2)])
    shown = lambda s: s[2] - s[0] < 1e-8 < s[0]
    return {'a(i)': near(w**3, 1) and abs(1 + w + w*w) < 1e-25, 'a(ii)': w*w, 'b(i)': [rts], 'b(ii)': max(sides) - min(sides) < 1e-12, 'b(iii)': abs(mp.im(mp.conj(a)*b))/2,
            'c': all(near((-3*s)**2, 3*(3*s*s)) for s in (c, A)), 'd(i)': all(near((t + mp.mpf(p_)/3)**3 - mp.mpf(p_)**3/27 + 4, t**3 + p_*t*t + mp.mpf(p_)**2/3*t + 4) for p_ in (3, -6) for t in (mp.mpf(2), mp.mpc(1, 2))),
            'd(ii)': shown(form(3, 3, 7)) and shown(form(-6, 12, 1)), 'e(i)': all(near(t - A, (B - A)*mp.expjpi(s*mp.mpf(1)/3)) for s, t in ((1, third[0]), (-1, third[1]))), 'e(ii)': [third],
            'f': all(abs(u*u + v*v + t*t - u*v - v*t - t*u) < 1e-12*max(1, abs(u)**2) for u, v, t in tri)}


@verifier('p3.sum_patterns')
def sum_patterns(g, route):
    if route == 'polygonal_numbers':
        P = lambda k, j: sum(1 + (k-2)*i for i in range(j))
        k1, V, j = int(g.k1), int(g.V), 1
        while P(k1, j) < V:
            j += 1
        assert P(k1, j) == V
        D, X = int(g.D), int(g.X)
        assert g.Dm == D*m**2 and int(g.D2) == 2*D
        nx, ny = fn(g.nx, x, y), fn(g.ny, x, y)
        sols = [(X, 2)]
        for _ in range(3):
            sols.append((int(nx(*sols[-1])), int(ny(*sols[-1]))))
        good = [u*u - 2*D*v*v == 1 and u % 2 == 1 and v % 2 == 0 for u, v in sols]
        tri = [sum(range(1, (u-1)//2 + 1)) if u < 10**5 else (u*u-1)//8 for u, v in sols]
        sq = all(D*(v//2)**2 == t for (u, v), t in zip(sols, tri))
        return {'a(i)': P(int(g.k0), int(g.n0)), 'a(ii)': all(2*P(k, j) == j*((k-2)*j - (k-4)) for k in range(3, 9) for j in range(1, 9)), 'a(iii)': j, 'b(i)': all(P(k, i) == (k-2)*P(3, i-1) + i for k in range(3, 9) for i in range(2, 9)),
                'b(ii)': all(P(6, i) == P(3, 2*i-1) for i in range(1, 20)), 'c(i)': all((2*i+1)**2 - 1 == 8*P(3, i) for i in range(1, 20)) and sq, 'c(ii)': all(good) and all(nx(u, v)**2 - 2*D*ny(u, v)**2 == u*u - 2*D*v*v for u, v in ((1, 1), (3, 5), (7, 2))),
                'c(iii)': [tri[1], tri[2]] if X*X - 8*D == 1 else mp.nan, 'c(iv)': all(good) and tri == sorted(set(tri))}
    if route == 'differences':
        f = fn(g.F, n)
        S = lambda t, j: sum(t(i) for i in range(1, j+1))
        d, e = int(g.d), int(g.e)
        s = mp.nsum(lambda t: 1/((t+d)*(t+e)), [1, mp.inf])
        base = fn(g.gp, n)
        dF = fn(g.dF, n)
        c = F(int(2*base(2) - base(1) - dF(1)), int(base(2) - base(1)))
        assert all((i+1-c)*base(i+1) - (i-c)*base(i) == dF(i) for i in range(1, 9))
        gr = fn(g.gr, r)
        pts = [2, 3, 5, 9]
        ff = lambda i: i*(i-1)*(i-2)
        return {'a(i)': Known(lambda i: f(i+1) - f(i), pts), 'a(ii)': all(sum(f(i+1) - f(i) for i in range(1, j+1)) == f(j+1) - f(1) for j in range(1, 9)), 'b(i)': all(2*S(lambda i: i, j) == j*(j+1) for j in range(1, 20)), 'b(ii)': all(6*S(lambda i: i*i, j) == j*(j+1)*(2*j+1) for j in range(1, 20)),
                'c(i)': all(ff(i+1) - ff(i) == 3*i*(i-1) for i in range(1, 20)), 'c(ii)': [Known(lambda j: S(lambda i: i*(i-1), int(j)), pts), Known(lambda j: S(ff, int(j)), pts)],
                'd(i)': rat(1/(mp.mpf(1)/(4+d) - mp.mpf(1)/(4+e))/((4+d)*(4+e))), 'd(ii)': rat(s), 'e(i)': c, 'e(ii)': Known(lambda j: S(lambda i: i*gr(i), int(j)), pts)}
    C = lambda a, b: int(sp.binomial(a, b))
    Nn, M = int(g.N), int(g.M)
    odd = 'odd' in g._words['a(ii)']
    ways = sum(1 for bits in range(2**Nn) if bin(bits).count('1') % 2 == odd)
    w = fn(g.w, r)
    p, W, amt = F(g.pr), int(g.W), int(g.amt)
    dist = [F(1)] + [F(0)]*W
    for _ in range(W):
        dist = [dist[i]*(1-p) + (dist[i-1]*p if i else 0) for i in range(W+1)]
    bi = lambda j, q: [C(j, i)*q**i*(1-q)**(j-i) for i in range(j+1)]
    rng = range(2, 11)
    q = F(3, 10)
    return {'a(i)': all(sum(C(j, i) for i in range(j+1)) == 2**j and sum((-1)**i*C(j, i) for i in range(j+1)) == 0 for j in range(1, 12)), 'a(ii)': ways, 'b(i)': all(sum(i*C(j, i) for i in range(j+1)) == j*2**(j-1) for j in rng),
            'b(ii)': all(sum(i*(i-1)*C(j, i) for i in range(j+1)) == j*(j-1)*2**(j-2) and sum(i*i*C(j, i) for i in range(j+1)) == j*(j+1)*2**(j-2) for j in rng), 'b(iii)': sum(C(M, i)*int(w(i)) for i in range(M+1)),
            'c': all(sum(F(C(j, i), i+1) for i in range(j+1)) == F(2**(j+1) - 1, j+1) for j in rng), 'd(i)': all(sp.expand((1-q+q*x)**j - sum(v*x**i for i, v in enumerate(bi(j, q)))) == 0 for j in (1, 4)), 'd(ii)': all(sum(i*v for i, v in enumerate(bi(j, q))) == j*q for j in rng),
            'e(i)': all(sum(v/(i+1) for i, v in enumerate(bi(j, q))) == (1 - (1-q)**(j+1))/((j+1)*q) for j in rng), 'e(ii)': N(sum(v*F(amt, i+1) for i, v in enumerate(dist)))}


@verifier('p3.waiting')
def waiting(g, route):
    if route == 'first_success':
        p, q, a = N(g.p), 1 - N(g.p), N(g.a)
        P = lambda k, p_=p: p_*mp.fprod([1-p_]*(k-1))
        cum, k = mp.mpf(0), 0
        while cum <= N(g.lv):
            k += 1
            cum += P(k)
        big = lambda f, p_: mp.nsum(lambda t: f(t)*p_*(1-p_)**(t-1), [1, mp.inf])
        mean, sq = big(lambda t: t, p), big(lambda t: t*t, p)

        def first(a_, b_):
            alive, win = mp.mpf(1), mp.mpf(0)
            for _ in range(3000):
                win += alive*a_
                alive *= (1-a_)*(1-b_)
            return win
        fair = bracket(lambda b_: first(a, b_) - mp.mpf('.5'), a, mp.mpf(1))
        some = [mp.mpf('.2'), mp.mpf('.55')]
        return {'a(i)': P(int(g.k0)), 'a(ii)': k if near(N(g.q), q) else mp.nan, 'b(i)': all(near(big(lambda t: 1, s), 1, 1e-9) for s in some), 'b(ii)': all(near(mp.fsum(P(i, s) for i in range(6, 400))/mp.fsum(P(i, s) for i in range(4, 400)), mp.fsum(P(i, s) for i in range(3, 400)), 1e-12) for s in some),
                'c(i)': all(near(mp.nsum(lambda t: (t+1)*s**t, [0, mp.inf]), 1/(1-s)**2, 1e-9) for s in some), 'c(ii)': all(near(big(lambda t: t, s), 1/s, 1e-9) for s in some), 'c(iii)': all(near(big(lambda t: t*t, s) - big(lambda t: t, s)**2, (1-s)/s**2, 1e-8) for s in some),
                'c(iv)': [mean, mp.sqrt(sq - mean**2)], 'd(i)': all(near(first(s, t), s/(1 - (1-s)*(1-t))) for s in some for t in some), 'd(ii)': fair}
    if route == 'full_collection':
        def chain(nn, steps):
            st = [mp.mpf(1)] + [mp.mpf(0)]*nn
            for _ in range(steps):
                st = [st[j]*mp.mpf(j)/nn + (st[j-1]*mp.mpf(nn-j+1)/nn if j else 0) for j in range(nn+1)]
            return st[nn]

        def expect(nn):
            v = mp.mpf(0)
            for j in range(nn-1, -1, -1):
                v = (1 + (1 - mp.mpf(j)/nn)*v)/(1 - mp.mpf(j)/nn)
            return v
        n0, n1, n2 = int(g.n0), int(g.n1), int(g.n2)
        H = lambda j: mp.fsum(mp.mpf(1)/i for i in range(1, j+1))
        ap = n2*(mp.log(n2) + N(g.eg))
        k = 3
        while chain(3, k) <= N(g.lv):
            k += 1
        j = sp.Symbol('j')
        cnt = lambda k_: F(sum(1 for t in itertools.product(range(3), repeat=k_) if len(set(t)) == 3), 3**k_)
        return {'a(i)': chain(n0, n0), 'a(ii)': 1 - j/n, 'b(i)': all(near(mp.nsum(lambda t: t*s*(1-s)**(t-1), [1, mp.inf]), 1/s, 1e-9) for s in (mp.mpf('.3'), mp.mpf('.7'))), 'b(ii)': all(near(expect(i), i*H(i)) for i in (2, 5, 9)), 'b(iii)': expect(n1),
                'c(i)': all(mp.log(i+1) < H(i) < 1 + mp.log(i) for i in range(2, 60)), 'c(ii)': [ap, 100*(expect(n2) - ap)/expect(n2)], 'd(i)': all(cnt(i) == 1 - 3*F(2, 3)**i + 3*F(1, 3)**i for i in range(1, 8)), 'd(ii)': k}
    p = N(g.p)

    def play(p_, stop=2, limit=1200):
        st, win, mean, end = {0: mp.mpf(1)}, mp.mpf(0), mp.mpf(0), {}
        for i in range(1, limit):
            new, e = {}, mp.mpf(0)
            for l, v in st.items():
                for l2, pr in ((l+1, p_), (l-1, 1-p_)):
                    if abs(l2) == 2:
                        e += v*pr
                        win += v*pr if l2 > 0 else 0
                    else:
                        new[l2] = new.get(l2, 0) + v*pr
            st, end[i], mean = new, e, mean + i*e
            if sum(st.values()) < mp.mpf(10)**-28:
                break
        return win, mean, end
    W = lambda s: play(mp.mpf(s))[0]
    short = lambda s: s*s + s*(1-s)*s + (1-s)*s*s
    some = [mp.mpf('.2'), mp.mpf('.5'), mp.mpf('.65'), mp.mpf('.9')]
    form = lambda s: s*s/(s*s + (1-s)**2)
    slope = (W(mp.mpf('.5001')) - W(mp.mpf('.4999')))/mp.mpf('.0002')
    s2 = mp.nint(slope) if abs(slope - mp.nint(slope)) < 1e-6 else slope
    ends = play(p)[2]
    return {'a(i)': all(v == 0 for i, v in ends.items() if i % 2), 'a(ii)': ends[4], 'b(i)': all(near(W(s), form(s)) for s in some), 'b(ii)': bracket(lambda s: W(s) - N(g.lv), mp.mpf('.01'), mp.mpf('.99')),
            'c(i)': all(near(mp.diff(form, s), 2*s*(1-s)/(s*s + (1-s)**2)**2) for s in some), 'c(ii)': [s2, mp.mpf('.5') + s2*(N(g.ph) - N(g.hf))],
            'd': whole(max(play(mp.mpf(i)/20)[1] for i in range(1, 20))) if all(near(play(s)[1], 2/(2*s*s - 2*s + 1)) for s in some) else mp.nan, 'e(i)': all(near(short(s), s*s*(3 - 2*s)) for s in some),
            'e(ii)': all((W(s) - short(s))*(2*s - 1) >= -1e-20 for s in some) and all(near(W(s) - short(s), 2*s*s*(1-s)**2*(2*s-1)/(2*s*s - 2*s + 1), 1e-9) or s == mp.mpf('.5') for s in some)}
