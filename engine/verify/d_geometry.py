import re
import mpmath as mp
import sympy as sp
from ..core import verifier
from .a_short1 import scan, bracket

x = sp.Symbol('x')
N = lambda v: mp.mpmathify(sp.N(v, 30))
D = lambda v: v*180/mp.pi
sub = lambda a, b: [u - v for u, v in zip(a, b)]
dot = lambda a, b: sum(u*v for u, v in zip(a, b))
nm = lambda a: mp.sqrt(dot(a, a))
cross = lambda a, b: [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
ang = lambda a, b: D(mp.atan2(nm(cross(a, b)), dot(a, b)))


@verifier('geom.solids')
def solids(g, route):
    if route == 'pyramid':
        a, b, h = N(g.a), N(g.b), N(g.h)
        A, B, C, V = [0, 0, 0], [a, 0, 0], [a, b, 0], [a/2, b/2, h]
        t = g._words['c']
        f = [V, B, C] if 'VBC' in t else [V, A, B]
        n = cross(sub(f[1], f[0]), sub(f[2], f[0]))
        last = nm(n)/2 if 'area' in t else min(ang(n, [0, 0, 1]), 180 - ang(n, [0, 0, 1]))
        return {'a': nm(sub(V, A)), 'b': 90 - ang(sub(V, A), [0, 0, 1]), 'c': last}
    if route == 'composite':
        r, h = N(g.r), N(g.h)
        cone = 'cone' in g._text
        low = (lambda z: r*z/h) if cone else (lambda z: r)
        cap = lambda z: mp.sqrt(max(r*r - z*z, 0))
        V = mp.pi*mp.quad(lambda z: low(z)**2, [0, h]) + mp.pi*mp.quad(lambda z: r*r - z*z, [0, r])
        side = 2*mp.pi*mp.quad(lambda z: low(z)*mp.sqrt(1 + mp.diff(low, z)**2), [0, h])
        dome = 2*mp.pi*mp.quad(lambda th: r*mp.sin(th)*r, [0, mp.pi/2])
        return {'a': V, 'b': side + dome + (0 if cone else mp.pi*r*r)}
    A, B = [g.a1, g.a2, g.a3], [g.b1, g.b2, g.b3]
    d = [N(v) for v in sub(B, A)]
    L = nm(d)
    w = 90 - ang(d, [0, 0, 1])
    if 'sphere' in g._text:
        c = tuple((u + v)/sp.Integer(2) for u, v in zip(A, B))
        return {'a': c, 'b': L, 'c': mp.quad(lambda z: mp.pi*(L*L/4 - z*z), [-L/2, L/2]), 'd': w}
    s = sp.Symbol('s')
    k = sp.solve(A[2] + s*(B[2]-A[2]) - g.hh, s)[0]
    assert 0 < k < 1
    return {'a': L, 'b': w, 'c': tuple(u + k*(v-u) for u, v in zip(A, B))}


@verifier('geom.navigation')
def navigation(g, route):
    if route == 'bearings':
        step = lambda d, b: [N(d)*mp.sin(N(b)*mp.pi/180), N(d)*mp.cos(N(b)*mp.pi/180), 0]
        B = step(g.d1, g.b1)
        C = [u + v for u, v in zip(B, step(g.d2, g.b2))]
        return {'a': abs(ang([-u for u in B], sub(C, B)) - N(g.ang)) < 1e-15, 'b': nm(C), 'c': D(mp.atan2(C[0], C[1])) % 360}
    if route == 'elevation':
        T = lambda v: mp.tan(N(v)*mp.pi/180)
        gap = lambda h: mp.hypot(h/T(g.al), h/T(g.be)) - N(g.d)
        h = bracket(gap, mp.mpf(0), mp.mpf(2000))
        A, B = [0, -h/T(g.al)], [h/T(g.be), 0]
        return {'a': True, 'b': h, 'c': D(mp.atan2(B[0]-A[0], B[1]-A[1]))}
    a, b, c = N(g.a), N(g.b), N(g.c)
    ax = (c*c + b*b - a*a)/(2*b)
    A, C, B = [0, 0, 0], [b, 0, 0], [ax, mp.sqrt(c*c - ax*ax), 0]
    assert 0 < ax < b
    return {'a': ang(sub(A, B), sub(C, B)), 'b': nm(cross(sub(A, B), sub(C, B)))/2, 'c': B[1]}


@verifier('trig.models')
def trig_models(g, route):
    if route == 'tide':
        a, d = sp.symbols('a d')
        s = sp.solve([d + a - g.hi, d - a - g.lo], [a, d])
        b = mp.acos(-1)/N(g.t2 - g.t1)
        f = lambda t: N(s[a])*mp.cos(b*(t - N(g.t1))) + N(s[d]) - N(g.H)
        T = 2*N(g.t2 - g.t1)
        z = scan(f, N(g.t1) - T/2, N(g.t1) + T/2, 700)
        assert len(z) == 2 and f(N(g.t1)) > 0
        assert abs(mp.diff(lambda t: mp.cos(b*(t - N(g.t1))), N(g.t2))) < 1e-12 and all(mp.sin(b*N(g.t2-g.t1)*i/20) > 0 for i in range(1, 20))
        return {'a': (s[a], s[d]), 'b': b, 'c': z[1] - z[0]}
    if route == 'wheel':
        rr, T = g.dia/sp.Integer(2), N(g.T)
        def height(t):
            th = -mp.pi/2 + 2*mp.pi*t/T
            return N(g.base) + N(rr) + N(rr)*mp.sin(th)
        z = scan(lambda t: height(t) - N(g.H), 0, T, 700)
        assert len(z) == 2
        p = height(mp.mpf(0)) - height(T/2)
        return {'a': (p/2, 2*mp.pi/T, (height(mp.mpf(0)) + height(T/2))/2), 'b': z[0], 'c': (z[1]-z[0])/T*100}
    f = lambda t: N(g.A)*mp.sin(N(g.w)*(t - N(g.c))) + N(g.C)
    days = [f(mp.mpf(t)) for t in range(1, 366)]
    top = f(N(g.c) + mp.mpf(365)/4)
    assert max(days) <= top
    return {'a': top, 'b': sum(v > N(g.H) for v in days), 'c': mp.diff(f, N(g.t0))}


@verifier('trig.values')
def trig_values(g, route):
    if route == 'two_angles':
        A, B = mp.pi - mp.asin(N(g.sA)), mp.acos(N(g.cB))
        m = re.search(r'\\(sin|cos)\(A([+-])B\)', g._words['b'])
        v = getattr(mp, m[1])(A + B if m[2] == '+' else A - B)
        return {'a': (mp.cos(A), mp.sin(B)), 'b': v, 'c': mp.sin(2*A)}
    if route == 'symmetry':
        T = g._text
        base = re.search(r'\\(sin|cos|tan)\\theta=p', T)[1]
        head = T.split('Find each')[0]
        lo, hi = (mp.pi, 3*mp.pi/2) if re.search(r'\\pi(<|&lt;)\\theta', head) else (mp.pi/2, mp.pi) if re.search(r'\\theta(<|&lt;)\\pi', head) else (mp.mpf(0), mp.pi/2)
        F = {'sin': mp.sin, 'cos': mp.cos, 'tan': mp.tan, 'sec': mp.sec, 'operatorname{cosec}': mp.csc, 'cot': mp.cot}

        class At:
            def __init__(self, w):
                w = w.replace('$.', '$')
                m = re.search(r'\\(sin|cos|tan|sec|cot|operatorname\{cosec\})(.*?)\$', w)
                self.f, a = F[m[1]], m[2]
                self.a = (lambda t: 2*t) if self.double(w) else \
                    (lambda t: mp.pi + t) if r'\pi+' in a else (lambda t: mp.pi/2 - t) if r'\frac' in a else (lambda t: mp.pi - t) if r'\pi-' in a else (lambda t: t)

            @staticmethod
            def double(w):
                return bool(re.search(r'\\(sin|cos) \\theta', w))

            def agrees_with(self, e):
                p = sp.Symbol('p')
                for i in range(1, 8):
                    th = lo + (hi - lo)*mp.mpf(i)/mp.mpf('8.3')
                    if abs(self.f(self.a(th)) - N(e.subs(p, sp.Float(str(F[base](th)), 28)))) > 1e-14*max(1, abs(self.f(self.a(th)))):
                        return False
                return True
        return {k: At(w) for k, w in g._words.items()}
    if route == 'inverse':
        s = mp.atan(N(g.m)) + mp.atan(N(g.n))
        z = scan(lambda u: mp.atan(u) + mp.atan(N(g.k)*u) - mp.pi/4, -20, 20, 1501)
        assert len(z) == 1
        return {'a': abs(mp.tan(s) - N(g['T'])) < 1e-20, 'b': s, 'c': z[0]}
    F = mp.sin if r'\sin' in g._text.split('is shown')[0] else mp.cos
    half = abs(N(g.xl) - N(g.xh))
    a, d, b = sp.symbols('a d b')
    s = sp.solve([d + a - g.yh, d - a - g.yl], [a, d])
    bv = mp.pi/half
    f = lambda t: N(s[a])*F(bv*t) + N(s[d])
    assert abs(f(N(g.xh)) - N(g.yh)) < 1e-18 and abs(f(N(g.xl)) - N(g.yl)) < 1e-18 and abs(N(g.per) - 2*half) < 1e-18
    return {'a': (s[a], bv, s[d]), 'b': [scan(lambda t: f(t) - N(g.y0), 0, N(g.per), 701)]}


@verifier('vec.basics')
def vec_basics(g, route):
    if route == 'parallelogram':
        A, B, C = [[g[f'{n}{i}'] for i in (1, 2, 3)] for n in 'abc']
        M = [(u+v)/sp.Integer(2) for u, v in zip(A, C)]
        Dd = tuple(2*m - b for m, b in zip(M, B))
        a, b, c = [mp.sqrt(sum(N(u-v)**2 for u, v in zip(P, Q))) for P, Q in ((B, C), (A, C), (A, B))]
        s = (a+b+c)/2
        return {'a': Dd, 'b': (a*a + c*c - b*b)/(2*a*c), 'c': 2*mp.sqrt(s*(s-a)*(s-b)*(s-c))}
    if route == 'ratio':
        a, b = sp.symbols('a b')
        O, A, B = sp.Matrix([0, 0]), sp.Matrix([sp.Rational(7, 2), sp.Rational(1, 3)]), sp.Matrix([sp.Rational(4, 5), 3])
        P = A*g.p1/(g.p1+g.p2)
        M = (A*g.m2 + B*g.m1)/(g.m1+g.m2)
        def express(v):
            s = sp.Matrix.hstack(A, B).inv()*v
            return s[0]*a + s[1]*b
        d1, d2 = M, P - B
        det = lambda u, v: u[0]*v[1] - u[1]*v[0]
        return {'a': express(M), 'b': express(P - B), 'c': det(B, d2)/det(d1, d2)}
    k = sp.Symbol('k')
    u = [g.get(f'u{i}', k) for i in range(3)]
    v = g.v
    s = sp.solve(sum(p*q for p, q in zip(u, v)), k)
    z = sp.solve(sum(p*p for p in u) - g.L2, k)
    L = mp.sqrt(sum(N(e)**2 for e in v))
    sg = -1 if 'opposite' in g._words['c'] else 1
    return {'a': s[0], 'b': [z], 'c': tuple(sg*N(g.m)*N(e)/L for e in v)}
