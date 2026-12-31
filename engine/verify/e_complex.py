import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan
from .e_calculus import near, quad, rat

x, z, n, th = sp.symbols('x z n theta')
N = lambda v: mp.mpmathify(sp.N(v, 30))
fn = lambda e, *v: sp.lambdify(v or (x,), e, 'mpmath')
proots = lambda e, v: mp.polyroots([N(c) for c in sp.Poly(e, v).all_coeffs()], maxsteps=500, extraprec=400)
PT = [mp.mpf(s) for s in ('.31', '1.27', '2.6', '-.83')]


@verifier('alg.de_moivre')
def de_moivre(g, route):
    if route == 'multiple_angle':
        m, F = int(g.N), (mp.cos if r'\cos' in g._asked['b'].split('=')[0] else mp.sin)
        idf = fn(g.id, th)
        lo, hi = (0, mp.pi) if F is mp.cos else (-mp.pi/2, mp.pi/2)
        e = mp.mpf('1e-9')
        sol = scan(lambda t: F(m*t) - N(g.c), lo - e, hi + e, 1201)
        rts = sorted(mp.re(v) for v in proots(g.P, x))
        assert all(near(a, b) for a, b in zip(rts, sorted(F(t) for t in sol))) and len(rts) == len(sol) == m
        return {'a': all(near(F(m*t), idf(t)) for t in PT), 'b': [sol], 'c': [rts], 'd': mp.fprod(rts) if 'product' in g._words['d'] else mp.fsum(v*v for v in rts), 'e': quad(idf, 0, N(g.b))}
    if route == 'powers':
        m = int(g.N)
        F = mp.cos if r'\cos' in g._asked['c'].split('=')[0] else mp.sin
        s = 1 if F is mp.cos else -1
        w = [mp.expj(t) for t in PT]
        pair = all(near(v**k + s*v**-k, 2*F(k*t)*(1 if s > 0 else 1j)) for v, t in zip(w, PT) for k in (1, 2, 5))
        idf, lhs = fn(g.id, th), fn(g.lhs, th)
        e = mp.mpf('1e-9')
        sol = scan(lambda t: lhs(t) - N(g.get('rhs', 0)), -e, mp.pi + e, 1201)
        out = {'a': pair, 'b': sp.expand((z + sp.Integer(s)/z)**m), 'c': all(near(F(t)**m, idf(t)) for t in PT), 'd': quad(lambda t: F(t)**m, 0, N(g.b))}
        if 'y' in g:
            y = fn(g.y)
            out['e'] = mp.pi*quad(lambda t: y(t)**2, 0, N(g.b))
            out['f'] = [sol]
        else:
            out['e'] = [sol]
        return out
    r = N(g.r)
    ser = lambda t: mp.fsum(r**k*mp.expj(k*t) for k in range(400))
    tot, C = fn(g.tot, th), fn(g.C, th)
    class S_:
        def agrees_with(self, a):
            h = fn(a, th)
            return all(near(h(t), mp.im(ser(t))) for t in PT)
    f = lambda t: abs(1/(1 - r*mp.expj(t)))
    sol = scan(lambda t: mp.re(1/(1 - r*mp.expj(t))) - 1, mp.mpf('.001'), mp.pi, 500)
    assert len(sol) == 1
    vals = [f(mp.pi*k/200) for k in range(401)]
    return {'a': all(near(ser(t), tot(t)) for t in PT), 'b': all(near(mp.re(ser(t)), C(t)) for t in PT), 'c': S_(), 'd': mp.re(ser(N(g.t0))), 'e': sol[0], 'f': [max(vals), min(vals)]}


@verifier('alg.argand')
def argand(g, route):
    if route == 'midpoint_polygon':
        m = int(g.N)
        rt = sorted(proots(z**m - 1, z), key=mp.arg)
        rt = sorted((mp.mpc(v) for v in mp.polyroots([1] + [0]*(m-1) + [-N(g.w)], maxsteps=500, extraprec=400)), key=mp.arg)
        nx = rt[1:] + rt[:1]
        area = abs(sum(mp.im(mp.conj(a)*b) for a, b in zip(rt, nx)))/2
        mid = [(a + b)/2 for a, b in zip(rt, nx)]
        v = mid[0]**m
        assert all(near(u**m, v) for u in mid)
        clean = lambda t: mp.mpf(0) if abs(t) < 1e-18 else t
        first = min((u for u in rt if mp.arg(u) > 1e-12), key=mp.arg)
        k = next(k for k in range(1, 99) if abs(mp.im(first**k)) < 1e-15*abs(first)**k)
        return {'a': [rt], 'b': True, 'c': area, 'd(i)': abs(mid[0]), 'd(ii)': mp.mpc(clean(v.real), clean(v.imag)), 'e': sp.Integer(k)}
    if route == 'roots_of_unity':
        m = int(g.N)
        w = mp.expjpi(mp.mpf(2)/m)
        A = [int(re.sub(r'\D', '', s) or 1) for s in re.search(r'\\alpha=(.*?)\$', g._full).group(1).split('+')]
        B = [int(re.sub(r'\D', '', s) or 1) for s in re.search(r'\\beta=(.*?)\$', g._full).group(1).split('+')]
        a, b = sum(w**k for k in A), sum(w**k for k in B)
        al, be = sp.symbols('alpha beta')
        r1, r2 = fn(g.l1, al)(a), fn(g.l2, be)(b)
        quadr = lambda u, v: x**2 - rat(mp.re(u+v))*x + rat(mp.re(u*v))
        return {'a': abs(sum(w**k for k in range(m))) < 1e-25, 'b': rat(mp.re(a*b)) if abs(a + b + 1) < 1e-25 else sp.nan, 'c': quadr(a, b),
                'd': mp.cos(2*mp.pi/5) if m == 5 else mp.im(a), 'e': quadr(r1, r2)}
    rt = proots(g.P, z)
    z1 = N(g.z1)
    assert min(abs(v - z1) for v in rt) < 1e-20
    oth = [v for v in rt if abs(v - z1) > 1e-9 and abs(v - mp.conj(z1)) > 1e-9]
    pts = [z1, mp.conj(z1)] + sorted(oth, key=mp.im)
    area = abs(sum(mp.im(mp.conj(a)*b) for a, b in zip(pts, pts[1:] + pts[:1])))/2
    (x1, y1), (x2, y2), (x3, y3) = [(v.real, v.imag) for v in pts[:3]]
    M = mp.matrix([[2*(x2-x1), 2*(y2-y1)], [2*(x3-x1), 2*(y3-y1)]])
    c = mp.lu_solve(M, mp.matrix([x2**2+y2**2-x1**2-y1**2, x3**2+y3**2-x1**2-y1**2]))
    rad = mp.hypot(x1-c[0], y1-c[1])
    assert all(near(mp.hypot(v.real-c[0], v.imag-c[1]), rad) for v in pts) and abs(c[1]) < 1e-15
    qf = fn(g.q1, z)
    return {'a': mp.conj(z1), 'b': abs(qf(z1)) < 1e-20 and abs(qf(mp.conj(z1))) < 1e-20, 'c': [oth], 'd(i)': True, 'd(ii)': area, 'e': [c[0], rad]}


@verifier('alg.recurrences')
def recurrences(g, route):
    if route == 'linear_rule':
        u = [sp.Rational(g.u1)]
        for _ in range(300):
            u.append(g.a*u[-1] + g.b if len(u) < 40 else sp.Float(str(N(g.a)*N(u[-1]) + N(g.b)), 30))
        class Tot:
            def agrees_with(self, e):
                return all(sp.simplify(e.subs(n, m) - sum(u[:m])) == 0 for m in (1, 2, 3, 5, 9))
        lim = rat(N(u[300]))
        return {'a': (u[1], u[2]), 'b': all(sp.simplify(g.gen.subs(n, m) - u[m-1]) == 0 for m in range(1, 15)), 'c': lim, 'd': Tot(),
                'e': sp.Integer(next(m for m in range(1, 200) if abs(u[m-1] - g.L) < g.lim))}
    if route == 'arithmetic_and_geometric':
        U, p, q = g.U, int(g.p), int(g.q)
        d = sp.Symbol('d')
        ok = [s for s in sp.solve((U + (p-1)*d)**2 - U*(U + (q-1)*d), d) if s != 0]
        assert ok == [g.d]
        t = [U + k*g.d for k in range(400)]
        r = sp.Rational(t[p-1], t[0])
        assert sp.Rational(t[q-1], t[p-1]) == r
        s, part = 0, []
        for v in t:
            s += v
            part.append(s)
        return {'a': True, 'b': r, 'c': rat(mp.nsum(lambda k: N(U)*N(r)**k, [0, mp.inf])), 'd': [[sp.Integer(k+1) for k, v in enumerate(part) if v == g.Sn]], 'e': max(part)}
    m = {'square': 4, 'triangle': 3, 'hexagon': 6}[re.search(r'(square|triangle|hexagon)', g._text)[1]]
    a, b = N(g.get('ra', 1)), N(g.get('rb', 1))
    V = [mp.expjpi(mp.mpf(2)*k/m)*N(g.s0)/(2*mp.sin(mp.pi/m)) for k in range(m)]
    side, area = [], []
    for _ in range(260):
        W = V[1:] + V[:1]
        side.append(abs(V[1] - V[0]))
        area.append(abs(sum(mp.im(mp.conj(p)*q) for p, q in zip(V, W)))/2)
        V = [(b*p + a*q)/(a + b) for p, q in zip(V, W)]
    class Side:
        def agrees_with(self, e):
            return all(near(N(e.subs(n, k)), side[k-1]) for k in (1, 2, 3, 7))
    return {'a': near(N(g.l2), side[1]), 'b': Side(), 'c': mp.fsum(area), 'd': m*mp.fsum(side), 'e': sp.Integer(next(k+1 for k, v in enumerate(area) if v < N(g.lim)*area[0]*(1 - mp.mpf('1e-15'))))}
