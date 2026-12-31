import itertools
import math
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import bracket
from .a_short2 import binom_table
from .i_calculator import N, fn
from .j_exact import rat
from .o_calc import slope, peak
from .q_invest import near

x, y, n, k, t = sp.symbols('x y n k t')
F = sp.Rational
quad = mp.quad


def misplaced(m):
    return sum((-1)**j*math.comb(m, j)*math.factorial(m-j) for j in range(m+1))


def spaced(m, j, ring=False):
    c = 0
    for w in itertools.combinations(range(m), j):
        if all(b-a > 1 for a, b in zip(w, w[1:])) and not (ring and j > 1 and w[0] == 0 and w[-1] == m-1):
            c += 1
    return c


@verifier('p3.counting')
def counting(g, route):
    if route == 'everything_misplaced':
        D = [None]+[sum(all(e != i for i, e in enumerate(w)) for w in itertools.permutations(range(m))) for m in range(1, 8)]
        assert all(D[m] == misplaced(m) for m in range(1, 8))
        E = lambda m: mp.mpf(misplaced(m))/math.factorial(m)
        fix = [sum(e == i for i, e in enumerate(w)) for w in itertools.permutations(range(5))]
        part = lambda m: sum(F((-1)**j, math.factorial(j)) for j in range(m+1))
        return {'a(i)': (D[1], D[2], D[3]), 'a(ii)': all(D[m] == (m-1)*(D[m-1]+D[m-2]) for m in range(3, 8)), 'a(iii)': misplaced(int(g.N)), 'b(i)': all(misplaced(m) == m*misplaced(m-1)+(-1)**m for m in range(2, 30)),
                'b(ii)': all(F(misplaced(m), math.factorial(m)) == part(m) for m in range(1, 20)), 'b(iii)': E(60), 'c(i)': sum(binom_table(int(g.K), E(int(g.m)))[int(g.kk)+1:]), 'c(ii)': F(sum(fix), len(fix))}
    if route == 'common_factors':
        ph = lambda m: sum(math.gcd(i, m) == 1 for i in range(1, m+1))
        nn = int(g.nn)
        d = next(i for i in range(2, nn) if nn % i == 0)
        assert (d-1)*(nn//d-1) == g.pp and sp.isprime(nn//d)
        L = [int(g[f'l{i}']) for i in range(3)]
        free = mp.mpf(1)
        for e in L:
            free *= 1-mp.mpf(sum(a == 0 and b == 0 for a in range(e) for b in range(e)))/e**2
        lim = 1/mp.zeta(2)
        good = lambda m: [i for i in range(1, m+1) if math.gcd(i, m) == 1]
        return {'a(i)': sum(i % g.p == 0 or i % g.s == 0 for i in range(1, int(g.M)+1)), 'a(ii)': ph(int(g.w)), 'b(i)': all(ph(e**a) == e**a-e**(a-1) for e in (2, 3, 5, 7) for a in (1, 2, 3)),
                'b(ii)': all(ph(m) == m*(1-F(1, u))*(1-F(1, v)) for m, u, v in ((12, 2, 3), (45, 3, 5), (98, 2, 7), (225, 3, 5))), 'b(iii)': ph(int(g.N0)), 'c': all(2*sum(good(m)) == m*ph(m) for m in range(3, 80)),
                'd': [[d, nn//d]], 'e(i)': free, 'e(ii)': (free-lim)/lim*100}
    tot = lambda m: sum(spaced(m, j) for j in range(m+1))
    a, b = int(g.Nn), int(g.Kk)
    st = {(0, 0): 1}
    for _ in range(a):
        nx = {}
        for (j, u), c in st.items():
            nx[j, 0] = nx.get((j, 0), 0)+c
            if not u:
                nx[j+1, 1] = nx.get((j+1, 1), 0)+c
        st = nx
    lot = st.get((b, 0), 0)+st.get((b, 1), 0)
    m = int(g.m)
    c1, c2 = int(g.c1), int(g.c2)
    T = [tot(i) for i in range(1, 13)]
    H = [F(sum('HH' not in ''.join(s) for s in itertools.product('HT', repeat=i)), 2**i) for i in range(1, 11)]
    return {'a(i)': spaced(int(g.n1), 2), 'a(ii)': all(spaced(i, j) == math.comb(i-j+1, j) for i in range(1, 10) for j in range(0, (i+1)//2+1)), 'a(iii)': 1-mp.mpf(lot)/math.comb(a, b),
            'b(i)': T[0] == 2 and T[1] == 3 and all(T[i+2] == T[i+1]+T[i] for i in range(10)), 'b(ii)': tot(m), 'b(iii)': mp.mpf(spaced(m, int(g.mj)))/tot(m),
            'c(i)': all(spaced(i, j, True) == math.comb(i-j, j)+math.comb(i-j-1, j-1) for i in range(3, 11) for j in range(1, i//2+1)), 'c(ii)': mp.mpf(spaced(c1, c2, True))/math.comb(c1, c2),
            'd(i)': all(H[i] == F(T[i], 2**(i+1)) for i in range(10)), 'd(ii)': all(H[i+2] == H[i+1]/2+H[i]/4 and H[i+2] <= F(3, 4)*H[i] for i in range(8))}


@verifier('p3.endless_sums')
def endless_sums(g, route):
    if route == 'arctangents':
        at = lambda s: quad(lambda e: 1/(1+e*e), [0, s])
        s = lambda m, z: mp.fsum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(m+1))
        pts = [mp.mpf('.3'), mp.mpf('.8'), mp.mpf('1.4')]
        geo = all(near(mp.fsum((-1)**i*z**(2*i) for i in range(m+1)), 1/(1+z*z)+(-1)**m*z**(2*m+2)/(1+z*z)) for z in pts for m in range(6))
        m = 0
        while 4/mp.mpf(2*m+3) >= N(g.e):
            m += 1
        b = bracket(lambda z: at(z)+at(1/N(g.m))-mp.pi/4, mp.mpf(0), mp.mpf(1))
        h, th = mp.mpf(1)/2, at(mp.mpf(1)/3)
        return {'a(i)': geo, 'a(ii)': all(near(s(m_, z)-at(z), (-1)**m_*quad(lambda e: e**(2*m_+2)/(1+e*e), [0, z])) for z in pts for m_ in range(4)), 'a(iii)': all(abs(s(m_, z)-at(z)) <= z**(2*m_+3)/(2*m_+3) for z in pts for m_ in range(5)),
                'b(i)': m, 'b(ii)': all(near(at(u)+at(v), at((u+v)/(1-u*v))) for u, v in ((h, mp.mpf(1)/3), (mp.mpf('.2'), mp.mpf(3)))), 'b(iii)': rat(b), 'b(iv)': abs(4*(s(int(g.j), h)+s(int(g.j), mp.mpf(1)/3))-mp.pi),
                'c(i)': near(mp.tan(2*at(mp.mpf('.2'))), mp.mpf(5)/12) and near(mp.tan(4*at(mp.mpf('.2'))), mp.mpf(120)/119), 'c(ii)': near(4*at(mp.mpf('.2'))-at(mp.mpf(1)/239), mp.pi/4)}
    if route == 'logarithms':
        ln = lambda v: quad(lambda e: 1/e, [1, v])
        ser = lambda z, m: 2*mp.fsum(z**(2*i+1)/(2*i+1) for i in range(m))
        f = lambda z: ln((1+z)/(1-z))
        X = bracket(lambda z: (1+z)/(1-z)-N(g.M), mp.mpf(0), mp.mpf('.95'))
        ap, tr = ser(X, 3), ln(N(g.M))
        XA = bracket(lambda z: (1+z)/(1-z)-N(g.A), mp.mpf(0), mp.mpf('.95'))
        bd = lambda j, z=XA: 2*z**(2*j+1)/((2*j+1)*(1-z*z))
        j = 1
        while bd(j) >= mp.mpf(10)**-int(g.ex):
            j += 1
        a, b = N(g.n0), N(g.n9)
        return {'a(i)': near(mp.log(1+mp.mpf('.001')), mp.mpf('.001')-mp.mpf('.001')**2/2+mp.mpf('.001')**3/3, '1e-12'), 'a(ii)': all(near(ser(z, 200), f(z)) for z in (mp.mpf('.3'), mp.mpf('.7'))),
                'b(i)': rat(X), 'b(ii)': [ap, (tr-ap)/tr*100], 'c(i)': all(f(z)-ser(z, i) < bd(i, z) for z in (mp.mpf('.3'), mp.mpf('.8')) for i in range(1, 6)), 'c(ii)': j,
                'd(i)': all(near(f(1/mp.mpf(2*i+1)), ln(mp.mpf(i+1)/i)) for i in range(1, 8)), 'd(ii)': ser((b-a)/(b+a), 2), 'd(iii)': all((i+mp.mpf('.5'))*ln(mp.mpf(i+1)/i) > 1 for i in range(1, 20))}
    H = [mp.mpf(0)]
    for i in range(1, 2001):
        H.append(H[-1]+mp.mpf(1)/i)
    d = lambda m: H[m]-mp.log(m)
    I = lambda a, b: quad(lambda e: 1/e, [a, b])
    e = next(i for i in range(1, 60) if mp.log(mp.mpf(10)**i+1) > N(g.M))
    alt = mp.nsum(lambda i: 1/((2*i-1)*(2*i)), [1, mp.inf])
    return {'a(i)': sum(F(1, i) for i in range(1, int(g.a)+1)), 'a(ii)': all(mp.mpf(1)/(i+1) < I(i, i+1) < mp.mpf(1)/i for i in range(1, 12)), 'a(iii)': all(mp.log(i+1) < H[i] < 1+mp.log(i) for i in range(2, 900)), 'a(iv)': True,
            'a(v)': e, 'b(i)': all(d(i+1) < d(i) for i in range(1, 900)), 'b(ii)': all(0 < d(i) for i in range(1, 900)), 'b(iii)': d(int(g.w)), 'b(iv)': mp.log(mp.mpf(10)**int(g.g))+d(int(g.w)),
            'c(i)': all(near(mp.fsum((-1)**(j+1)/mp.mpf(j) for j in range(1, 2*i+1)), H[2*i]-H[i]) for i in range(1, 30)), 'c(ii)': alt}


@verifier('p3.touching_curves')
def touching_curves(g, route):
    if route == 'sliding_ladder':
        def top(L, d):
            h = lambda a: (L*mp.cos(a)-d)*mp.tan(a)
            a = peak(h, mp.mpf('1e-6'), mp.acos(d/L))
            return a, h(a)
        L, d = mp.mpf(5), mp.mpf('1.3')
        a, h = top(L, d)
        C = lambda s: top(L, s)[1]
        gap = lambda a_: N(g.u)/mp.sin(a_)+N(g.v)/mp.cos(a_)
        am = peak(lambda s: -gap(s), mp.mpf('.02'), mp.pi/2-mp.mpf('.02'))
        L2 = N(g.L2)
        ar = quad(lambda s: 3*s*s*(L2**(mp.mpf(2)/3)-s*s)**mp.mpf(1.5), [0, mp.cbrt(L2)])
        ar2 = 3*L2**2*quad(lambda s: mp.sin(s)**4*mp.cos(s)**2, [0, mp.pi/2])
        r3 = mp.mpf(2)/3
        return {'a(i)': near((L*mp.cos(a)-d)*mp.tan(a), L*mp.sin(a)-d*mp.tan(a)), 'a(ii)': near(mp.cos(a)**3, d/L), 'a(iii)': near(h, L*mp.sin(a)**3), 'b(i)': near(d**r3+h**r3, L**r3), 'b(ii)': near(slope(C, d), -mp.tan(a), '1e-6'),
                'b(iii)': top(N(g.L), N(g.d))[1], 'c': gap(am), 'd(i)': near(ar, ar2), 'd(ii)': ar}

    def circle(f, s, h=mp.mpf('1e-8')):
        P = [(s+e, f(s+e)) for e in (-h, mp.mpf(0), h)]
        A = mp.matrix([[2*(P[i][0]-P[1][0]), 2*(P[i][1]-P[1][1])] for i in (0, 2)])
        b = mp.matrix([P[i][0]**2+P[i][1]**2-P[1][0]**2-P[1][1]**2 for i in (0, 2)])
        with mp.workdps(60):
            c = mp.lu_solve(A, b)
        return c[0], c[1], mp.hypot(c[0]-P[1][0], c[1]-P[1][1])
    if route == 'closest_circle':
        with mp.workdps(60):
            f0, fl = fn(g.f0), fn(g.fl)
            o = circle(f0, mp.mpf(0))[2]
            z = mp.mpf('1.7')
            tst = circle(mp.exp, z)
            m = mp.exp(z)
            ok1 = near(m-tst[1], -(1+m*m)/m, '1e-7') and near(z-tst[0], 1+m*m, '1e-7')
            ok2 = near(tst[2], (1+m*m)**mp.mpf(1.5)/m, '1e-7')
            r_ = lambda s: circle(fl, s, mp.mpf('1e-10'))[2]
            a, b = mp.mpf('.3'), mp.mpf(12)
            for _ in range(60):
                u, v = a+(b-a)/3, b-(b-a)/3
                a, b = (a, v) if r_(u) < r_(v) else (u, b)
            m0, h = (a+b)/2, mp.mpf('.000003')
            p, q, s = r_(m0-h), r_(m0), r_(m0+h)
            xm = m0+h*(p-s)/(2*(p-2*q+s))
            hill = lambda s: N(g.h)-N(g.h)*s*s/N(g.W2)
            T = [mp.mpf(1)/2, mp.mpf(1), mp.mpf('-1.6')]
            ce = [circle(lambda s: s*s, e) for e in T]
            c = [e[0]**2/(e[1]-mp.mpf(1)/2)**3 for e in ce]
            return {'a(i)': near(slope(lambda s: 3-mp.sqrt(9-s*s), mp.mpf(0)), 0) and near(slope(lambda e: slope(lambda s: 3-mp.sqrt(9-s*s), e), mp.mpf(0)), mp.mpf(1)/3, '1e-6'), 'a(ii)': F(1, int(mp.nint(1/o))),
                    'b(i)': ok1, 'b(ii)': ok2, 'c(i)': r_(N(g.x0)), 'c(ii)': [xm, r_(xm)], 'd': mp.sqrt(mp.mpf('9.8')*circle(hill, mp.mpf(0))[2]),
                    'e(i)': all(near(e[0], -4*s**3, '1e-6') and near(e[1], 3*s*s+mp.mpf(1)/2, '1e-6') for e, s in zip(ce, T)), 'e(ii)': sp.nsimplify(sp.Float(str(c[1]), 12), rational=True, tolerance=1e-7)}

    def walk(f, a, b, m=1500):
        def once(m):
            P = [(a+(b-a)*i/m, f(a+(b-a)*mp.mpf(i)/m)) for i in range(m+1)]
            return mp.fsum(mp.hypot(q[0]-p[0], q[1]-p[1]) for p, q in zip(P, P[1:]))
        u, v = once(m//2), once(m)
        return v+(v-u)/3
    f = fn(g.fp)
    hb, s = N(g.w)/2, N(g.s)
    cable = lambda c: (lambda z: c/2*(mp.exp(z/c)+mp.exp(-z/c)))
    cc = bracket(lambda c: cable(c)(hb)-cable(c)(mp.mpf(0))-s, hb/6, hb*60)
    Y = cable(mp.mpf(3))
    L3 = walk(Y, mp.mpf(0), mp.mpf(4))
    l1 = 2*walk(cable(cc), mp.mpf(0), hb)
    l2 = 2*walk(lambda z: s*z*z/hb**2, mp.mpf(0), hb)
    return {'a(i)': near(walk(lambda z: mp.mpf('1.4')*z, mp.mpf(0), mp.mpf(3), 10), 3*mp.sqrt(1+mp.mpf('1.4')**2)), 'a(ii)': walk(f, mp.mpf(0), N(g.b)),
            'b(i)': all(near(1+slope(Y, z)**2, Y(z)**2/9, '1e-8') for z in (mp.mpf(1), mp.mpf('2.6'))), 'b(ii)': near(L3, mp.mpf(3)/2*(mp.exp(mp.mpf(4)/3)-mp.exp(-mp.mpf(4)/3)), '1e-8'), 'b(iii)': near(quad(Y, [0, 4]), 3*L3, '1e-8'),
            'c(i)': cc, 'c(ii)': l1, 'c(iii)': l2, 'c(iv)': abs(l2-l1)/l1*100}
