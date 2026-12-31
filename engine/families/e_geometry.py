import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane

R, pi = sp.Rational, sp.pi
x, y, z, t, th = sp.symbols('x y z t theta')
LT, GT = '&lt;', '&gt;'
F_ = lambda v: mp.mpf(str(sp.N(v, 30))) if isinstance(v, sp.Basic) else mp.mpf(v)
V = lambda *a: sp.Matrix(a)
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
co = lambda v: '(' + r',\,'.join(tx(c) for c in v) + ')'
col = lambda v: tx(tuple(v))
plane = lambda n: lin([(n[0], 'x'), (n[1], 'y'), (n[2], 'z')])
cf = lambda c: '' if c == 1 else '-' if c == -1 else tx(c)
deg = lambda v: v*180/mp.pi
norm = lambda v: mp.sqrt(F_(v.dot(v)))
prim = lambda n: n/sp.gcd_list(list(n))
posn = lambda n: n if next(c for c in n if c) > 0 else -n
dec = lambda v: tx(v) if sp.sympify(v).q == 1 else str(float(v))
root_ = lambda n: rf'\sqrt{{{n}}}'
DEG = r'^\circ'


def move(P, d, v='t'):
    return r'\begin{pmatrix}' + r'\\'.join(lin([(P[i], ''), (d[i], v)]) for i in range(3)) + r'\end{pmatrix}'


def sq(P, d, B, v='t'):
    out = []
    for i in range(3):
        c, k = P[i] - B[i], d[i]
        out.append(rf'\left({lin([(c, ""), (k, v)])}\right)^2' if c or k else '')
    return '+'.join(o for o in out if o)


@family('vec.motion', 'Movement in three dimensions',
        {'two_paths': ['AHL3.15', 'AHL3.14', 'AHL3.13', 'SL5.8'], 'hillside': ['AHL3.18', 'AHL3.17', 'AHL3.14', 'AHL3.15'], 'within_range': ['AHL3.14', 'AHL3.13', 'AHL3.17', 'AHL3.16', 'AHL2.15']},
        (2,), 'B', {'two_paths': 4, 'hillside': 4, 'within_range': 4}, points='ABPQMO')
def motion(q, r, route):
    if route == 'two_paths':
        thing, L, T = r.choice([('drones', 'metres', 'seconds'), ('model aircraft', 'metres', 'seconds'), ('helicopters', 'kilometres', 'minutes')])
        u = V(r.nz(-5, 5), r.nz(-5, 5), r.int(-1, 2))
        v = V(r.nz(-5, 5), r.nz(-5, 5), r.int(-1, 2))
        need(any(u.cross(v)) and u[2]**2 + v[2]**2 > 0)
        ta, tb = r.int(2, 8), r.int(2, 8)
        need(abs(ta - tb) >= 2)
        P = V(r.int(-6, 12), r.int(-6, 12), r.int(6, 16))
        A, B = P - ta*u, P - tb*v
        need(A[2] > 0 and B[2] > 0 and max(map(abs, list(A) + list(B))) <= 45)
        W, D = B - A, v - u
        ts = -R(W.dot(D), D.dot(D))
        need(ts > R(1, 2) and ts < 20 and ts not in (ta, tb))
        ds = norm(W + ts*D)
        need(ds > .5)
        need(sp.sqrt(u.dot(u)).is_rational is not True)
        U1 = {'metres': 'm', 'kilometres': 'km'}[L]
        end = max(ta, tb, int(ts) + 1) + r.int(1, 3)
        need(all(X[2] + end*w[2] >= 0 for X, w in ((A, u), (B, v))))
        su = {'seconds': r'\text{ s}^{-1}', 'minutes': r'\text{ min}^{-1}'}[T]
        q.stem = (f'<p>Two {thing}, $A$ and $B$, move with constant velocity. Positions are measured in {L} from an origin $O$ on horizontal ground, and the $z$-axis points vertically upwards. At time $t$ {T}, where ${S("0")}\\leq t\\leq {q.g("end", end)}$, their position vectors are</p>'
                  f'<p class="eq">$\\boldsymbol{{r}}_A={q.g("A", tuple(A), col(A))}+t{q.g("u", tuple(u), col(u))}\\quad\\text{{and}}\\quad\\boldsymbol{{r}}_B={q.g("B", tuple(B), col(B))}+t{q.g("v", tuple(v), col(v))}$.</p>')
        a = q.part('<p>Find the speed of $A$.</p>', 2).ans('value', norm(u), sf=True).step(f'${root_("+".join(f"({c})^2" if c < 0 else f"{c}^2" for c in u))}$', '(M1)').step(f'${approx(norm(u))}\\;(\\text{{{U1}}}{su})$', 'A1', (norm(u)**2, u.dot(u))).slip(norm(A), 'You used the starting position. Speed is the magnitude of the vector that multiplies t.')
        a.note('Speed is the magnitude of the velocity vector: the vector multiplied by t.', 'Calculation → vectors: norm of the column vector.')
        b = q.part('<p>Show that the paths of $A$ and $B$ intersect at a point $P$, and find the coordinates of $P$.</p>', 5).ans('tuple', tuple(P), co(P))
        eq = lambda i: f'{lin([(A[i], ""), (u[i], "t")])}={lin([(B[i], ""), (v[i], "s")])}'
        b.step('uses different parameters for the two paths and equates components', 'M1').step(f'${eq(0)}$, &nbsp; ${eq(1)}$', 'A1', (A[0]+ta*u[0], B[0]+tb*v[0]), (A[1]+ta*u[1], B[1]+tb*v[1])).step(f'$t={ta},\\;s={tb}$', 'A1')
        b.step(f'checks the third components: ${lin([(A[2], ""), (u[2], "t")]) if u[2] else A[2]}={P[2]}$ and ${lin([(B[2], ""), (v[2], "s")]) if v[2] else B[2]}={P[2]}$, so the paths intersect', 'R1', (A[2]+ta*u[2], P[2]), (B[2]+tb*v[2], P[2])).step(f'$P{co(P)}$', 'A1')
        b.note('Paths can cross even if the objects are there at different times, so use two different letters for the time. Solve two equations and check the third.', 'Equations → system of two linear equations in t and s.')
        c = q.part('<p>State, with a reason, whether $A$ and $B$ collide.</p>', 1).proof().step(f'they do not collide, because they are at $P$ at different times ($t={ta}$ and $t={tb}$)', 'R1', lambda: ta != tb).note('A collision needs the same place at the same time. Compare the two times you found.')
        cs = abs(F_(u.dot(v)))/(norm(u)*norm(v))
        an = deg(mp.acos(cs))
        need(5 < an < 88)
        d = q.part('<p>Find the acute angle between the two paths, in degrees.</p>', 3).ans('value', an, sf3(an) + DEG, sf=True)
        d.step(rf'attempt to use $\cos\theta=\frac{{\left|\boldsymbol{{u}}\cdot\boldsymbol{{v}}\right|}}{{|\boldsymbol{{u}}||\boldsymbol{{v}}|}}$', 'M1').step(rf'$\frac{{{abs(u.dot(v))}}}{{\sqrt{{{u.dot(u)}}}\sqrt{{{v.dot(v)}}}}}$', '(A1)', (abs(u.dot(v)), abs(sum(i*j for i, j in zip(u, v))))).step(f'$\\theta={approx(an, DEG)}$', 'A1')
        d.slip(180 - an, 'That is the obtuse angle. Subtract it from 180°, or take the absolute value of the scalar product.').note('Use the velocity vectors, not the position vectors. Taking the absolute value gives the acute angle directly.')
        e = q.part(f'<p>Find the value of $t$ at which $A$ and $B$ are closest to each other, and the distance between them at this time.</p>', 5)
        e.ans('value', F_(ts), sf3(ts) if sp.sympify(ts).q not in (1, 2, 4, 5) else dec(ts), sf=True, names=('t',)).ans('value', ds, sf=True, names=('distance',))
        e.step(rf'$\boldsymbol{{r}}_B-\boldsymbol{{r}}_A={col(W)}+t{col(D)}$', 'M1A1').step(f'distance $=\\sqrt{{{sq(W, D, V(0, 0, 0))}}}$', '(A1)').step(f'$t={approx(F_(ts)) if sp.sympify(ts).q not in (1, 2, 4, 5) else dec(ts)}$', 'A1', (W.dot(D) + ts*D.dot(D), 0)).step(f'distance $={approx(ds)}\\;(\\text{{{U1}}})$', 'A1')
        e.note('Subtract the position vectors at the same time t. Then minimize the length of the difference.', 'Grapher: enter the distance as a function of t, then Calculate → Minimum.')
        nv = norm(P - B)/ta
        f = q.part(f'<p>Both journeys are repeated from the same starting points at the same time. $A$ moves as before. $B$ moves in the same direction as before, but with a different constant speed. Find the speed of $B$ for which $A$ and $B$ meet at $P$.</p>', 2).ans('value', nv, sf=True)
        f.step(f'$B$ must travel ${dots(norm(P-B))}$ in ${ta}$ {T}', '(M1)', (norm(P-B)**2, tb**2*v.dot(v))).step(f'speed $={approx(nv)}\\;(\\text{{{U1}}}{su})$', 'A1').slip(norm(P-A)/tb, 'You used the distance for A and the time for B. They have to be the other way round.').note('B has to cover its own distance to P in the time that A needs.')
    elif route == 'hillside':
        n = V(r.nz(-3, 3), r.nz(-4, 4), r.int(3, 9))
        need(sp.gcd_list(list(n)) == 1)
        d = V(r.nz(-4, 4), r.nz(-4, 4), r.choice([-1, 0, 1]))
        T0 = r.int(3, 9)
        P = V(r.int(2, 14), r.int(2, 14), r.int(3, 9))
        A = P - T0*d
        k = n.dot(P)
        need(sp.sqrt(d.dot(d)).is_rational is not True)
        need(n.dot(d) != 0 and A[2] > 1 and k > 0 and n.dot(A) > k and max(map(abs, A)) <= 40 and abs(n.dot(d)) <= 40)
        spots = [(b0, b1) for b0 in range(-8, 13) for b1 in range(-8, 13) if (k - n[0]*b0 - n[1]*b1) % n[2] == 0 and 0 <= k - n[0]*b0 - n[1]*b1 <= 12*n[2]
                 and 0 < sum(w*e for w, e in zip((b0 - A[0], b1 - A[1], (k - n[0]*b0 - n[1]*b1)/n[2] - A[2]), d)) < (T0 - R(1, 2))*d.dot(d)]
        need(spots)
        b0, b1 = r.choice(spots)
        B = V(b0, b1, R(k - n[0]*b0 - n[1]*b1, n[2]))
        W = B - A
        ts = R(W.dot(d), d.dot(d))
        need(0 < ts < T0 - R(1, 2))
        ds = norm(A + ts*d - B)
        need(ds > 1)
        thing = r.choice(['drone', 'rescue drone', 'survey drone'])
        U1, L, T = ('m', 'metres', 'seconds')
        unit = r.choice([2, 4, 5])
        scale = f'where one unit represents ${q.g("unit", unit)}$ {"metre" if unit == 1 else "metres"}'
        q.stem = (f'<p>A hillside is modelled by part of the plane $\\Pi$ with equation ${q.g("n", n.dot(V(x, y, z)), plane(n))}={q.g("k", k)}$, {scale} and the $z$-axis points vertically upwards.</p>'
                  f'<p>A {thing} starts at the point $A{q.g("A", tuple(A), co(A))}$ and moves with constant velocity. Its position vector after $t$ {T} is $\\boldsymbol{{r}}=\\overrightarrow{{OA}}+t{q.g("d", tuple(d), col(d))}$.</p>')
        a = q.part(f'<p>Find the speed of the {thing}, in metres per second.</p>', 2).ans('value', unit*norm(d), sf=True).step(f'${"" if unit == 1 else str(unit) + chr(92) + "times"}\\sqrt{{{d.dot(d)}}}$', '(M1)').step(f'$={approx(unit*norm(d))}\\;(\\text{{m s}}^{{-1}})$', 'A1')
        if unit > 1:
            a.slip(norm(d), f'One unit represents {unit} metres, so multiply by {unit}.')
        a.note('Speed is the magnitude of the velocity vector. Check what one unit stands for.')
        b = q.part(f'<p>If the {thing} does not change course, it will hit the hillside at the point $P$. Find the value of $t$ when this happens and the coordinates of $P$.</p>', 4).ans('value', sp.Integer(T0), f't={T0}').ans('tuple', tuple(P), co(P))
        b.step('attempt to substitute the general point of the path into the equation of $\\Pi$', 'M1')
        ins = lin([(c, rf'\left({lin([(A[i], ""), (d[i], "t")])}\right)') for i, c in enumerate(n)])
        b.step(f'${ins}={k}$', 'A1', (n.dot(A + T0*d), k)).step(f'$t={T0}$', 'A1').step(f'$P{co(P)}$', 'A1').note('A point of the path is on the plane when its coordinates satisfy the equation of the plane. Solve for t, then go back to the path.')
        s_ = abs(F_(n.dot(d)))/(norm(n)*norm(d))
        an = deg(mp.asin(s_))
        need(4 < an < 85)
        c = q.part(f'<p>Find the acute angle between the path of the {thing} and the hillside, in degrees.</p>', 4).ans('value', an, sf3(an) + DEG, sf=True)
        c.step('attempt to use the scalar product of the direction of the path and the normal to $\\Pi$', 'M1').step(rf'$\frac{{{abs(n.dot(d))}}}{{\sqrt{{{n.dot(n)}}}\sqrt{{{d.dot(d)}}}}}$', 'A1', (n.dot(n), sum(i*i for i in n))).step('recognises that this is the sine of the angle between the path and the plane', '(M1)').step(f'${approx(an, DEG)}$', 'A1')
        c.slip(90 - an, 'That is the angle with the normal. The angle with the plane is 90° minus this.').note('The normal is perpendicular to the plane, so the scalar product gives the sine of the angle with the plane.')
        dd = unit*abs(F_(n.dot(A) - k))/norm(n)
        e = q.part(f'<p>Find the shortest distance, in metres, from $A$ to the plane $\\Pi$.</p>', 3).ans('value', dd, sf=True)
        e.step(rf'attempt to use a triangle with hypotenuse $AP$ and the angle in part (c), or the line through $A$ perpendicular to $\Pi$', 'M1').step(rf'${"" if unit == 1 else str(unit) + chr(92) + "times"}{T0}\sqrt{{{d.dot(d)}}}\times\sin {dots(an)}{DEG}$ &nbsp; <b>or</b> &nbsp; ${"" if unit == 1 else str(unit) + chr(92) + "times"}\frac{{{abs(n.dot(A)-k)}}}{{\sqrt{{{n.dot(n)}}}}}$', 'A1', (unit*T0*norm(d)*s_, dd)).step(f'${approx(dd)}\\;(\\text{{m}})$', 'A1')
        e.slip(unit*T0*norm(d), 'That is the distance along the path. The shortest distance is measured at right angles to the plane.').note('Shortest means perpendicular to the plane. You already know the distance AP and the angle at P.')
        f = q.part(f'<p>The base of a radio mast is at the point $B{q.g("B", tuple(B), co(B))}$. Find the shortest distance, in metres, between the {thing} and this point during its flight from $A$ to $P$.</p>', 5).ans('value', unit*ds, sf=True)
        f.step(rf'$\overrightarrow{{BA}}+t\boldsymbol{{d}}={move(A-B, d)}$', 'M1A1').step(f'attempt to minimize $\\sqrt{{{sq(A, d, B)}}}$, or to use a scalar product equal to zero', 'M1').step(f'$t={approx(F_(ts)) if ts.q not in (1, 2, 4, 5) else dec(ts)}$', '(A1)', ((A + ts*d - B).dot(d), 0)).step(f'distance $={approx(unit*ds)}\\;(\\text{{m}})$', 'A1')
        f.slip(unit*norm(A-B), 'That is the distance at the start. The distance changes along the path.').note('Write the vector from B to the moving point in terms of t. Its length is least when it is perpendicular to the path.', 'Grapher: enter the distance as a function of t, then Calculate → Minimum.')
    else:
        d = V(r.nz(-4, 4), r.nz(-4, 4), r.choice([-1, 1]))
        A = V(r.int(-15, 15), r.int(-15, 15), r.int(1, 12))
        B = V(r.int(-9, 9), r.int(-9, 9), 0)
        W = A - B
        a2, b2, c2 = d.dot(d), 2*W.dot(d), W.dot(W)
        tm = -R(b2, 2*a2)
        need(1 < tm < 12)
        ds = norm(W + tm*d)
        lo = int(mp.ceil(ds)) + r.int(1, 4)
        need(ds > 2 and lo < .85*mp.sqrt(c2))
        disc = F_(b2)**2 - 4*a2*(c2 - lo**2)
        t1, t2 = (-F_(b2) - mp.sqrt(disc))/(2*a2), (-F_(b2) + mp.sqrt(disc))/(2*a2)
        need(t1 > .3 and 0 < A[2] + d[2]*t2 < 13 and a2 >= 9)
        su, st = r.choice([('aircraft', 'a radar station'), ('aircraft', 'a control tower'), ('jet', 'a radar station'), ('plane', 'a weather station')])
        st1 = st.split(' ', 1)[1]
        q.stem = (f'<p>The position vector of {"an" if su[0] == "a" else "a"} {su}, in kilometres, relative to a fixed point $O$ on horizontal ground is</p><p class="eq">$\\boldsymbol{{r}}={q.g("A", tuple(A), col(A))}+t{q.g("d", tuple(d), col(d))}$,</p>'
                  f'<p>where $t$ is the time in minutes after {S("12")}:{S("00")} and the $z$-axis points vertically upwards. The ground is the plane $z={S("0")}$.</p><p>There is {st} at the point $B{q.g("B", tuple(B), co(B))}$.</p>')
        a = q.part(f'<p>Find the angle that the path of the {su} makes with the horizontal, in degrees.</p>', 3)
        an = deg(mp.asin(abs(F_(d[2]))/norm(d)))
        a.ans('value', an, sf3(an) + DEG, sf=True).step(rf'horizontal component of the velocity is $\sqrt{{{d[0]**2}+{d[1]**2}}}$', '(A1)', (d[0]**2 + d[1]**2, a2 - d[2]**2)).step(rf'$\tan\theta=\frac{{{abs(d[2])}}}{{\sqrt{{{d[0]**2+d[1]**2}}}}}$ &nbsp; <b>or</b> &nbsp; $\sin\theta=\frac{{{abs(d[2])}}}{{\sqrt{{{a2}}}}}$', 'M1').step(f'$\\theta={approx(an, DEG)}$', 'A1')
        a.slip(90 - an, 'That is the angle with the vertical.').note('Compare the vertical part of the velocity with its horizontal part, or use the vertical direction as the normal to the ground.')
        qt = lin([(a2, 't^2'), (b2, 't'), (c2, '')])
        b = q.part(f'<p>Show that the distance, $D$ km, between the {su} and the {st1} at time $t$ is given by $D=\\sqrt{{{q.g("D2", a2*t**2 + b2*t + c2, qt)}}}$.</p>', 3).proof()
        b.step(rf'$\overrightarrow{{B\!R}}={move(W, d)}$, where $R$ is the position of the {su}'.replace(r'B\!R', 'BR'), 'A1').step(f'attempt to find the magnitude: $D^2={sq(W, d, V(0,0,0))}$', 'M1', (sp.expand((W + t*d).dot(W + t*d)), a2*t**2 + b2*t + c2))
        b.step('expands all three squares: $' + '+'.join(rf'\left({lin([(d[i]**2, "t^2"), (2*W[i]*d[i], "t"), (W[i]**2, "")])}\right)' for i in range(3)) + '$', 'A1', (sum(W[i]*d[i]*2 for i in range(3)), b2)).step(f'$D=\\sqrt{{{qt}}}$', 'AG').note('Subtract the position vectors, then square and add the three components. Show each square before you collect terms.')
        c = q.part(f'<p>Find the least distance between the {su} and the {st1}, and the value of $t$ at which it occurs.</p>', 3).ans('value', ds, sf=True, names=('distance',)).ans('value', F_(tm), sf3(tm) if tm.q not in (1, 2, 4, 5) else dec(tm), sf=True, names=('t',))
        c.step('attempt to minimize $D$ or $D^2$', '(M1)').step(f'$t={approx(F_(tm)) if tm.q not in (1, 2, 4, 5) else dec(tm)}$', 'A1', (2*a2*tm + b2, 0)).step(f'least distance $={approx(ds)}\\;(\\text{{km}})$', 'A1').note('D is least when D² is least, and D² is a quadratic in t.', 'Grapher: enter D(t), then Calculate → Minimum.')
        e = q.part(f'<p>The {st1} can detect the {su} when it is less than ${q.g("lo", lo)}$ km away. Find the length of time, in minutes, for which the {su} can be detected.</p>', 4).ans('value', t2 - t1, sf=True)
        e.step(f'attempt to solve ${qt}={lo**2}$', 'M1').step(f'$t={dots(t1)}$ and $t={dots(t2)}$', 'A1A1', (a2*t1**2 + b2*t1 + c2, lo**2), (a2*t2**2 + b2*t2 + c2, lo**2)).step(f'${approx(t2-t1)}$ minutes', 'A1').slip(t2, 'That is the time when detection stops. Subtract the time when it starts.').note('Find both times when the distance equals the range. The answer is the difference between them.', 'Grapher: intersect D(t) with the horizontal line, or use Equations.')
        n = W.cross(d)
        need(any(n))
        n = posn(prim(n))
        need(max(map(abs, n)) <= 60)
        kk = n.dot(B)
        pe = f'{plane(n)}={kk}'
        f = q.part(f'<p>Find the Cartesian equation of the plane that contains the path of the {su} and the point $B$.</p>', 4).ans('eqn', n.dot(V(x, y, z)) - kk, pe)
        cr = W.cross(d)
        f.step(f'attempt to find a normal vector using a vector product', 'M1').step(rf'${col(W)}\times{col(d)}={col(cr)}$', 'A1', (cr.dot(W), 0), (cr.dot(d), 0)).step('attempt to use a point in the plane to find the constant', '(M1)').step(f'${pe}$', 'A1', (n.dot(A), kk), (n.dot(A + d), kk)).note('You need two directions in the plane: the velocity, and the vector from B to a point on the path.', 'Calculation → cross(u, v).')


@family('vec.solids', 'Solids, planes and mirrors',
        {'pyramid': ['AHL3.17', 'AHL3.18', 'AHL3.16', 'AHL3.13', 'SL3.1'], 'cut_corner': ['AHL3.17', 'AHL3.18', 'AHL3.16', 'AHL3.14'], 'mirror': ['AHL3.18', 'AHL3.14', 'AHL3.17', 'AHL3.13']},
        (2,), 'B', {'pyramid': 4, 'cut_corner': 3, 'mirror': 5}, points='ABCDOVPQRFMXGE')
def solids(q, r, route):
    proj = lambda p: (p[0] + .42*p[1], p[2] + .30*p[1])
    if route == 'pyramid':
        a, c, h = 2*r.int(2, 6), 2*r.int(2, 6), r.int(4, 12)
        need(a != c)
        O, A, B, C, Vv = V(0, 0, 0), V(a, 0, 0), V(a, c, 0), V(0, c, 0), V(R(a, 2), R(c, 2), h)
        p = {k: proj([float(i) for i in v]) for k, v in dict(O=O, A=A, B=B, C=C, V=Vv).items()}
        pic = Plane(300, 230)
        for s, e, ds in (('O', 'A', 0), ('A', 'B', 0), ('B', 'C', 1), ('C', 'O', 1), ('O', 'V', 0), ('A', 'V', 0), ('B', 'V', 0), ('C', 'V', 1)):
            pic.seg(p[s], p[e], bool(ds))
        for k, dx, dy in (('O', -11, 6), ('A', 6, 12), ('B', 12, 2), ('C', -12, -6), ('V', 0, -12)):
            pic.text(p[k], k, dx, dy)
        q.figure = pic.svg()
        q.stem = (f'<p>The diagram shows a right pyramid $OABCV$ with a horizontal rectangular base. The coordinates of three of its vertices are $O({S("0")},\\,{S("0")},\\,{S("0")})$, $A{q.g("A", tuple(A), co(A))}$ and $C{q.g("C", tuple(C), co(C))}$. '
                  f'The vertex $V$ is directly above the centre of the base, at a height of ${q.g("h", h)}$ units.</p>{{FIG}}')
        P = q.part('<p>Write down the coordinates of $B$ and the coordinates of $V$.</p>', 2).ans('tuple', tuple(B), 'B' + co(B)).ans('tuple', tuple(Vv), 'V' + co(Vv)).step(f'$B{co(B)}$', 'A1').step(f'$V{co(Vv)}$', 'A1').note('V is above the centre of the base, so its first two coordinates are half those of B.')
        va, vb = A - Vv, B - Vv
        an = deg(mp.acos(F_(va.dot(vb))/(norm(va)*norm(vb))))
        P = q.part(r'<p>Find $\mathrm{A\hat{V}B}$, in degrees.</p>', 4).ans('value', an, sf3(an) + DEG, sf=True)
        P.step(rf'$\overrightarrow{{VA}}={col(va)}$ and $\overrightarrow{{VB}}={col(vb)}$', 'A1').step('attempt to use the scalar product', 'M1').step(rf'$\cos\mathrm{{A\hat{{V}}B}}=\frac{{{va.dot(vb)}}}{{\sqrt{{{va.dot(va)}}}\sqrt{{{vb.dot(vb)}}}}}$', 'A1', (va.dot(va), vb.dot(vb))).step(f'${approx(an, DEG)}$', 'A1').note('Both vectors must start at the vertex of the angle, which is V.')
        n1 = va.cross(vb)
        n1 = posn(prim(n1))
        k1 = n1.dot(A)
        pe = f'{plane(n1)}={k1}'
        P = q.part('<p>Find the Cartesian equation of the plane that contains the face $VAB$.</p>', 4).ans('eqn', n1.dot(V(x, y, z)) - k1, pe)
        cr = va.cross(vb)
        P.step(r'attempt to find $\overrightarrow{VA}\times\overrightarrow{VB}$', 'M1').step(f'$={col(cr)}$', 'A1', (cr.dot(va), 0), (cr.dot(vb), 0)).step('attempt to use the coordinates of a point on the face', '(M1)').step(f'${pe}$', 'A1', (n1.dot(B), k1), (n1.dot(Vv), k1)).note('Check with the third point: all three vertices of the face must satisfy your equation.', 'Calculation → cross(u, v).')
        vc = C - Vv
        n2 = vb.cross(vc)
        ca = F_(cr.dot(n2))/(norm(cr)*norm(n2))
        A1 = deg(mp.acos(abs(ca)))
        need(3 < A1 < 88)
        P = q.part('<p>Find the obtuse angle between the faces $VAB$ and $VBC$, in degrees.</p>', 4).ans('value', 180 - A1, sf3(180-A1) + DEG, sf=True)
        P.step(rf'normal vector to the face $VBC$: ${col(n2)}$', 'A1', (n2.dot(vb), 0), (n2.dot(vc), 0)).step('attempt to use the scalar product of the two normal vectors', 'M1').step(f'acute angle between the planes is ${dots(A1)}{DEG}$', '(A1)').step(f'angle between the faces is ${approx(180-A1, DEG)}$', 'A1')
        P.slip(A1, 'That is the acute angle between the planes. The question asks for the obtuse angle, inside the pyramid.').note('The angle between two planes is the angle between their normals, or 180° minus it. Read which one is wanted.')
        ds = abs(F_(k1))/norm(n1)
        P = q.part('<p>Find the shortest distance from $O$ to the plane that contains the face $VAB$.</p>', 2).ans('value', ds, sf=True)
        P.step(rf'$\frac{{{abs(k1)}}}{{\sqrt{{{n1.dot(n1)}}}}}$', '(M1)').step(f'$={approx(ds)}$', 'A1', (ds**2*n1.dot(n1), k1**2)).note('Write the plane as r·n = d. The distance from the origin is |d| divided by the magnitude of n.')
        m1, m2 = r.choice([(1, 1), (1, 2), (2, 1), (1, 3), (3, 1)])
        M = Vv + R(m1, m1+m2)*(C - Vv)
        ang = deg(mp.asin(abs(F_(M[2]))/norm(M - A)))
        P = q.part(f'<p>The point $M$ lies on the edge $[VC]$ such that $VM:MC={q.g("m1", m1)}:{q.g("m2", m2)}$. Find the angle between the line $(AM)$ and the base of the pyramid, in degrees.</p>', 4).ans('value', ang, sf3(ang) + DEG, sf=True)
        am = M - A
        P.step('attempt to find the coordinates of $M$', 'M1').step(f'$M\\left({tx(M[0])},\\,{tx(M[1])},\\,{tx(M[2])}\\right)$', 'A1', (m2*(M-Vv)[0], m1*(C-M)[0]), (m2*(M-Vv)[2], m1*(C-M)[2])).step(rf'$\sin\theta=\frac{{{tx(M[2])}}}{{{sf3(norm(am)) if False else dots(norm(am))}}}$', '(A1)', (norm(am)**2, am.dot(am))).step(f'$\\theta={approx(ang, DEG)}$', 'A1').slip(90 - ang, 'That is the angle with the vertical.').note('The base is horizontal, so compare the height of M with the length AM.')
    elif route == 'cut_corner':
        a, b, c = r.int(5, 12), r.int(5, 12), r.int(4, 10)
        p, s, w = r.int(2, a-1), r.int(2, b-1), r.int(2, c-1)
        need(len({a, b, c}) == 3 and len({p, s, w}) >= 2)
        Fp = V(a, b, c)
        P, Q, Rr = V(a-p, b, c), V(a, b-s, c), V(a, b, c-w)
        N = (Q-P).cross(Rr-P)
        n = posn(prim(N))
        k = n.dot(P)
        need(max(map(abs, n)) <= 60)
        lam = R(k, n.dot(Fp))
        X = lam*Fp
        crn = dict(O=(0, 0, 0), A=(a, 0, 0), B=(a, b, 0), C=(0, b, 0), D=(0, 0, c), E=(a, 0, c), F=(a, b, c), G=(0, b, c), P=P, Q=Q, R=Rr)
        pp = {i: proj([float(j) for j in v]) for i, v in crn.items()}
        pic = Plane(300, 230)
        for s0, e, ds in (('O', 'A', 0), ('A', 'B', 0), ('B', 'C', 1), ('C', 'O', 1), ('O', 'D', 0), ('A', 'E', 0), ('B', 'F', 0), ('C', 'G', 1), ('D', 'E', 0), ('E', 'F', 0), ('F', 'G', 0), ('G', 'D', 0), ('P', 'Q', 0), ('Q', 'R', 0), ('P', 'R', 1)):
            pic.seg(pp[s0], pp[e], bool(ds))
        far = lambda e, k: tuple(crn['O'][i] + k*(crn[e][i] - crn['O'][i]) for i in range(3))
        for e, k_, nm_ in (('A', 1 + 2/a, 'x'), ('C', 1 + 2.5/b, 'y'), ('D', 1 + 2/c, 'z')):
            pic.seg(pp[e], proj([float(j) for j in far(e, k_)]), e == 'C').text(proj([float(j) for j in far(e, k_)]), nm_, 8, -2, True)
        for i, dx, dy in (('O', -10, 8), ('F', 9, -9), ('P', 0, -11), ('Q', 3, 17), ('R', 12, 2)):
            pic.text(pp[i], i, dx, dy)
        q.figure = pic.svg()
        q.stem = (f'<p>The diagram shows a solid cuboid with three edges along the coordinate axes. One vertex is the origin $O$ and the opposite vertex is $F{q.g("F", tuple(Fp), co(Fp))}$.</p>'
                  f'<p>The points $P{q.g("P", tuple(P), co(P))}$, $Q{q.g("Q", tuple(Q), co(Q))}$ and $R{q.g("R", tuple(Rr), co(Rr))}$ lie on the three edges that meet at $F$. The corner of the cuboid at $F$ is cut off by the plane $\\Pi$ that passes through $P$, $Q$ and $R$.</p>{{FIG}}')
        A1 = q.part(r'<p>Find $\overrightarrow{PQ}\times\overrightarrow{PR}$.</p>', 3).ans('tuple', tuple(N), col(N)).step(rf'$\overrightarrow{{PQ}}={col(Q-P)}$ and $\overrightarrow{{PR}}={col(Rr-P)}$', 'A1').step('attempt to find the vector product', 'M1').step(f'$={col(N)}$', 'A1', (N.dot(Q-P), 0), (N.dot(Rr-P), 0)).slip(tuple(-N), 'You found the product in the other order, which changes the sign.').note('Find the two vectors first. The order matters: swapping them changes every sign.', 'Calculation → cross(u, v).')
        ar = norm(N)/2
        B1 = q.part('<p>Find the area of triangle $PQR$.</p>', 2).ans('value', ar, sf=True).step(rf'$\frac{{1}}{{2}}\sqrt{{{N.dot(N)}}}$', '(M1)').step(f'$={approx(ar)}$', 'A1').slip(2*ar, 'That is the area of the parallelogram. Halve it.').note('The area of a triangle is half the magnitude of the vector product.')
        pe = f'{plane(n)}={k}'
        C1 = q.part(r'<p>Find the Cartesian equation of $\Pi$.</p>', 2).ans('eqn', n.dot(V(x, y, z)) - k, pe).step('attempt to use their normal vector and a point on the plane', 'M1').step(f'${pe}$', 'A1', (n.dot(Q), k), (n.dot(Rr), k)).note('Use the vector product as the normal. Dividing it by a common factor keeps the numbers small.')
        an = deg(mp.acos(abs(F_(n[2]))/norm(n)))
        D1 = q.part(r'<p>Find the acute angle between $\Pi$ and the horizontal base of the cuboid, in degrees.</p>', 3).ans('value', an, sf3(an) + DEG, sf=True).step('recognises that the normal to the base is parallel to the $z$-axis', '(M1)').step(rf'$\cos\theta=\frac{{{abs(n[2])}}}{{\sqrt{{{n.dot(n)}}}}}$', 'A1').step(f'$\\theta={approx(an, DEG)}$', 'A1').slip(90 - an, 'You used the sine. Between two planes, use the cosine of the angle between the normals.').note('The angle between two planes is the angle between their normals. The normal to a horizontal plane is vertical.')
        E1 = q.part(r'<p>The diagonal $[OF]$ of the cuboid meets $\Pi$ at the point $X$. Find the coordinates of $X$.</p>', 4)
        ct = '(' + r',\,'.join(sf3(v) for v in X) + ')'
        E1.ans('tuple', tuple(F_(v) for v in X), ct, sf=True)
        E1.step(rf'line $(OF)$: $\boldsymbol{{r}}=\lambda{col(Fp)}$', '(A1)').step(r'attempt to substitute into the equation of $\Pi$', 'M1').step(rf'${n.dot(Fp)}\lambda={k}$, so $\lambda={tx(lam)}$', 'A1', (n.dot(Fp)*lam, k)).step(f'$X{ct}$', 'A1').note('Write a general point of the diagonal with one parameter, then make it satisfy the equation of the plane.')
        ds = abs(F_(n.dot(Fp) - k))/norm(n)
        vol = R(p*s*w, 6)
        G1 = q.part(f'<p>Find the volume of the corner that is cut off, and hence find the shortest distance from $F$ to $\\Pi$.</p>', 4).ans('value', F_(vol), tx(vol) if vol.q == 1 else sf3(vol), sf=True, names=('volume',)).ans('value', ds, sf=True, names=('distance',))
        G1.step(rf'$V=\frac{{1}}{{3}}\times\left(\frac{{1}}{{2}}\times {p}\times {s}\right)\times {w}$', 'M1').step(f'$={approx(F_(vol)) if vol.q > 1 else vol}$', 'A1', (R(1, 6)*p*s*w, vol)).step(rf'uses the triangle $PQR$ as the base: $\frac{{1}}{{3}}\times {dots(ar) if ar != int(ar) else int(ar)}\times d=V$', 'M1', (ar*ds/3, F_(vol))).step(f'$d={approx(ds)}$', 'A1')
        G1.note('The corner is a pyramid with three edges at right angles. Work out its volume once with an easy base, then again with PQR as the base.')
    else:
        for _ in range(60):
            n = V(r.int(-2, 3), r.int(-2, 3), r.int(1, 3))
            if sp.gcd_list(list(n)) == 1 and list(n).count(0) <= 1:
                break
        d = V(r.int(-3, 3), r.int(-3, 3), r.int(-4, -1))
        need(any(d) and n.dot(d) != 0 and sp.gcd_list(list(d)) == 1)
        T0 = r.int(1, 4)
        P = V(r.int(-4, 6), r.int(-4, 6), r.int(-3, 5))
        A = P - T0*d
        k = n.dot(P)
        mu = R(k - n.dot(A), n.dot(n))
        A2 = A + 2*mu*n
        need(all(v.is_integer for v in A2) and max(map(abs, A2)) <= 20 and max(map(abs, A)) <= 14 and n.dot(d) < 0)
        e = P - A2
        ep = prim(e)
        need(any(ep) and any(ep.cross(d)))
        s1 = r.int(1, 3)
        B = P + s1*ep
        need(max(map(abs, B)) <= 20)
        F0 = A + mu*n
        q.stem = (f'<p>A plane mirror is part of the plane $\\Pi$ with equation ${q.g("n", n.dot(V(x, y, z)), plane(n))}={q.g("k", k)}$. A ray of light starts at the point $A{q.g("A", tuple(A), co(A))}$ and travels in the direction of the vector ${q.g("d", tuple(d), col(d))}$. It meets the mirror at the point $P$ and is reflected.</p>'
                  "<p>Let $A'$ be the reflection of $A$ in $\\Pi$. The reflected ray lies on the line through $A'$ and $P$.</p>")
        a1 = q.part('<p>Find the coordinates of $P$.</p>', 4).ans('tuple', tuple(P), co(P)).step(rf'$\boldsymbol{{r}}={col(A)}+\lambda{col(d)}$', '(A1)').step(r'attempt to substitute into the equation of $\Pi$', 'M1')
        a1.step('$' + lin([(c, rf'\left({lin([(A[i], ""), (d[i], chr(92)+"lambda")])}\right)') for i, c in enumerate(n) if c]) + rf'={k}$, so $\lambda={T0}$', 'A1', (n.dot(A + T0*d), k)).step(f'$P{co(P)}$', 'A1').note('Write the general point on the ray, put it into the equation of the plane and solve for the parameter.')
        an = deg(mp.asin(abs(F_(n.dot(d)))/(norm(n)*norm(d))))
        need(5 < an < 85)
        b1 = q.part('<p>Find the acute angle between the ray and the mirror, in degrees.</p>', 3).ans('value', an, sf3(an) + DEG, sf=True).step('attempt to use the scalar product of the direction of the ray and the normal vector', 'M1').step(rf'$\sin\theta=\frac{{{abs(n.dot(d))}}}{{\sqrt{{{n.dot(n)}}}\sqrt{{{d.dot(d)}}}}}$', 'A1').step(f'$\\theta={approx(an, DEG)}$', 'A1').slip(90 - an, 'That is the angle with the normal. Subtract it from 90°.').note('With a plane, the scalar product with the normal gives the sine of the angle.')
        c1 = q.part("<p>Find the coordinates of $A'$.</p>", 5).ans('tuple', tuple(A2), co(A2))
        c1.step(rf'line through $A$ perpendicular to $\Pi$: $\boldsymbol{{r}}={col(A)}+\mu{col(n)}$', 'M1').step(rf'substitutes into the equation of $\Pi$: ${n.dot(A)}{signed(n.dot(n))}\mu={k}$', 'M1', (n.dot(A) + n.dot(n)*mu, k)).step(rf'$\mu={tx(mu)}$', 'A1').step(rf"uses the doubled parameter $\mu={tx(2*mu)}$ for $A'$", '(M1)', ((A + A2)[0], 2*F0[0]), ((A + A2)[2], 2*F0[2])).step(f"$A'{co(A2)}$", 'A1')
        c1.slip(tuple(F0), 'That is the point of the plane closest to A. The reflection is the same distance again on the other side.').note('Go from A to the plane along the normal, then the same distance again. So the parameter doubles.')
        dl = rf'\boldsymbol{{r}}={col(P)}+\lambda{col(ep)}'
        d1 = q.part('<p>Find a vector equation of the line that contains the reflected ray.</p>', 2).ans('line', (tuple(P), tuple(ep)), dl).step(rf"$\overrightarrow{{A'P}}={col(e)}$", '(M1)', (e.cross(ep)[0], 0), (e.cross(ep)[1], 0)).step(f'${dl}$ &nbsp; (or equivalent)', 'A1').note('The reflected ray seems to come from A′. Use the direction from A′ to P, and write r = … in full.')
        tot = norm(P-A) + norm(B-P)
        e1 = q.part(f'<p>The reflected ray passes through the point $B{q.g("B", tuple(B), co(B))}$. Find the total distance travelled by the light from $A$ to $B$.</p>', 3).ans('value', tot, sf=True)
        e1.step(f"recognises that $AP=A'P$, so the distance is $A'B$ &nbsp; <b>or</b> &nbsp; attempts to find $AP+PB$", 'M1', (norm(P-A), norm(P-A2)), (norm(B-A2), tot)).step(rf'$\sqrt{{{(B-A2).dot(B-A2)}}}$', '(A1)').step(f'$={approx(tot)}$', 'A1').slip(norm(B-A), 'That is the direct distance from A to B. The light goes by way of the mirror.').note('Reflection keeps lengths the same, so the bent path has the same length as the straight line from A′ to B.')


@family('geom.optimise', 'Optimization with angles and lengths',
        {'corner': ['SL5.8', 'AHL3.9', 'SL5.6', 'SL3.1'], 'gutter': ['SL5.8', 'SL3.2', 'SL3.6', 'SL2.10'], 'cable': ['SL5.8', 'SL5.6', 'SL3.2', 'SL2.10']},
        (2,), 'B', {'corner': 4, 'gutter': 4, 'cable': 4}, points='PQRST')
def optimise(q, r, route):
    if route == 'corner':
        a, b = [R(v, 10) for v in (r.int(8, 30), r.int(8, 30))]
        need(abs(a - b) >= R(3, 10))
        h = R(r.int(20, 32), 10)
        thing = r.choice(['thin pipe', 'thin metal pole', 'thin wooden beam'])
        A_, B_ = float(a), float(b)
        pic = Plane(300, 240)
        L0 = 2.6*max(A_, B_)
        T0 = math.atan((A_/B_)**(1/3))
        p1, p2 = (B_, B_*math.tan(T0)), (-A_/math.tan(T0), -A_)
        top, left = max(L0, p1[1]*1.25), max(L0, -p2[0]*1.2)
        pic.seg((-left, 0), (0, 0)).seg((0, 0), (0, top)).seg((-left, -A_), (B_, -A_)).seg((B_, -A_), (B_, top)).seg(p2, p1)
        pic.dot((0, 0)).text((0, 0), 'R', -10, -11).text(p2, 'P', -4, 13).text(p1, 'Q', 13, 0)
        pic.angle(p2, (p2[0]+1, p2[1]), p1, 'θ', 24, 1.5)
        pic.text((-left*.9, -A_/2), f'{dec(a)} m', 8, 0).text((B_/2, top*.93), f'{dec(b)} m', 0, 0)
        q.figure = pic.svg()
        q.stem = (f'<p>Two corridors with horizontal floors meet at a right angle. Their widths are ${q.g("a", dec(a))}$ m and ${q.g("b", dec(b))}$ m. The diagram shows the view from above.</p><p>A straight line $[PQ]$ touches the inner corner $R$ and has its ends on the outer walls. '
                  rf'It makes an angle $\theta$ with the wall of the first corridor, where ${S("0")}<\theta<\dfrac{{\pi}}{{{S("2")}}}$. The length of $[PQ]$ is $L$ metres.</p>{{FIG}}')
        L = a/sp.sin(th) + b/sp.cos(th)
        Lt = rf'\frac{{{dec(a)}}}{{\sin\theta}}+\frac{{{dec(b)}}}{{\cos\theta}}'
        P = q.part(rf'<p>Show that $L={q.g("L", L, Lt)}$.</p>', 3).proof()
        P.step('splits $[PQ]$ at $R$ and attempts to use a right-angled triangle on each side', 'M1').step(rf'$PR=\frac{{{dec(a)}}}{{\sin\theta}}$', 'A1').step(rf'$RQ=\frac{{{dec(b)}}}{{\cos\theta}}$', 'A1').step(rf'$L=PR+RQ={Lt}$', 'AG').note('Draw a perpendicular from R to each outer wall. Each corridor width is then a side of a right-angled triangle.')
        d1 = sp.diff(L, th)
        dt = rf'-\frac{{{dec(a)}\cos\theta}}{{\sin^2\theta}}+\frac{{{dec(b)}\sin\theta}}{{\cos^2\theta}}'
        P = q.part(r'<p>Find $\dfrac{\mathrm{d}L}{\mathrm{d}\theta}$.</p>', 3).ans('expr', d1, dt).step('attempt to use the chain rule or the quotient rule', 'M1').step(f'${dt}$', 'A1A1', (d1.subs(th, R(1, 2)), (-a*sp.cos(th)/sp.sin(th)**2 + b*sp.sin(th)/sp.cos(th)**2).subs(th, R(1, 2)))).slip(-d1, 'Check the signs: 1/sin θ decreases and 1/cos θ increases on this interval.').note('Write each fraction as a power −1 and use the chain rule, or use the derivatives of sec and cosec from the booklet.')
        P = q.part(rf'<p>Show that $L$ has a stationary value when $\tan^{S("3")}\theta=\dfrac{{{q.g("a", dec(a))}}}{{{q.g("b", dec(b))}}}$.</p>', 3).proof()
        P.step(r'sets $\frac{\mathrm{d}L}{\mathrm{d}\theta}=0$', 'M1').step(rf'${dec(b)}\sin^3\theta={dec(a)}\cos^3\theta$', 'A1').step(rf'divides by $\cos^3\theta$, which is not zero for ${"0" + LT}\theta{LT}\frac{{\pi}}{{2}}$', 'R1').step(rf'$\tan^3\theta=\frac{{{dec(a)}}}{{{dec(b)}}}$', 'AG').note('Put the two terms on opposite sides, multiply up by both denominators, then divide by cos³θ.')
        t0 = mp.atan(mp.cbrt(F_(a/b)))
        Lm = F_(a)/mp.sin(t0) + F_(b)/mp.cos(t0)
        P = q.part(rf'<p>Find the value of $\theta$, in radians, for which $L$ is stationary, and the corresponding value of $L$.</p>', 3).ans('value', t0, sf=True, names=('θ',)).ans('value', Lm, sf=True, names=('L',), band=F_(a)/mp.sin(mp.mpf(sf3(t0))) + F_(b)/mp.cos(mp.mpf(sf3(t0))))
        P.step(rf'$\theta=\arctan\sqrt[3]{{\frac{{{dec(a)}}}{{{dec(b)}}}}}$', '(M1)').step(rf'$\theta={approx(t0)}$', 'A1').step(f'$L={approx(Lm)}$', 'A1').note('Keep the calculator in radians and use the unrounded angle to find L.', 'Grapher: enter L as a function of x and use Calculate → Minimum as a check.')
        lo, hi = t0 - mp.mpf('.2'), t0 + mp.mpf('.2')
        ds = sp.lambdify(th, d1, 'mpmath')
        P = q.part(r'<p>Justify that this value of $L$ is a minimum.</p>', 2).proof().step(rf'for example, $\frac{{\mathrm{{d}}L}}{{\mathrm{{d}}\theta}}={dots(ds(mp.mpf(mp.nstr(lo, 2))), 4)}$ at $\theta={mp.nstr(lo, 2)}$ and ${dots(ds(mp.mpf(mp.nstr(hi, 2))), 4)}$ at $\theta={mp.nstr(hi, 2)}$', 'M1', lambda: ds(lo) < 0 < ds(hi)).step('the derivative changes from negative to positive, so this is a minimum', 'R1').note('Give numbers: the sign of the derivative on each side, or the value of the second derivative.')
        P = q.part(f'<p>Explain why $' + S(sf3(Lm)) + f'$ m is approximately the length of the longest {thing} that can be carried round the corner while it is kept horizontal.</p>', 1).proof().step(f'the {thing} has to pass through every angle, so it cannot be longer than the smallest value of $L$', 'R1').note('L is the space available at each angle. The tightest angle decides.')
        M = mp.sqrt(Lm**2 + F_(h)**2)
        P = q.part(f'<p>The corridors are ${q.g("h", dec(h))}$ m high. Find the length of the longest {thing} that can be carried round the corner if it may be tilted.</p>', 2).ans('value', M, sf=True, band=mp.sqrt(mp.mpf(sf3(Lm))**2 + F_(h)**2)).step(rf'$\sqrt{{{dots(Lm)}^2+{dec(h)}^2}}$', '(M1)').step(f'$={approx(M)}\\;(\\text{{m}})$', 'A1').slip(Lm + F_(h), 'The lengths are at right angles, so use Pythagoras instead of adding.').note(f'A tilted {thing} is the hypotenuse of a triangle with the horizontal length and the height as its other sides.')
    elif route == 'gutter':
        a, b = r.int(8, 25), r.int(8, 30)
        need(a != b)
        A_, B_ = float(a), float(b)
        lt = r.int(3, 12)
        t1 = R(r.choice([8, 9, 11, 12, 13]), 10)
        s0, c0 = math.sin(1.0), math.cos(1.0)
        pic = Plane(300, 170)
        P0, P1, P2, P3 = (-A_*c0, A_*s0), (0, 0), (B_, 0), (B_ + A_*c0, A_*s0)
        pic.seg(P0, P1).seg(P1, P2).seg(P2, P3).seg(P2, (B_ + A_*.55, 0), True).seg(P0, P3, True)
        pic.mid(P0, P1, f'{a} cm', 16).mid(P2, P3, f'{a} cm', 16).text((B_/2, 0), f'{b} cm', 0, 14).angle(P2, (B_+1, 0), P3, 'θ', 20, 1.6)
        q.figure = pic.svg()
        use = r.choice(['A water channel', 'A gutter for rainwater', 'A feeding trough'])
        nm = use.split(' ', 1)[1].split(' for')[0]
        q.stem = (f'<p>{use} is made by bending a long rectangular sheet of metal. The cross-section is an isosceles trapezium that is open at the top. The base has length ${q.g("b", b)}$ cm, and each sloping side has length ${q.g("a", a)}$ cm and makes an angle $\\theta$ with the horizontal, where ${S("0")}<\\theta<\\dfrac{{\\pi}}{{{S("2")}}}$.</p>{{FIG}}'
                  f'<p>The area of the cross-section is $A$ cm².</p>')
        Ae = a*b*sp.sin(th) + a*a*sp.sin(th)*sp.cos(th)
        At = rf'{a*b}\sin\theta+{a*a}\sin\theta\cos\theta'
        P = q.part(rf'<p>Show that $A={q.g("Ae", Ae, At)}$.</p>', 3).proof()
        P.step(rf'height is ${a}\sin\theta$ and the top has length ${b}+{2*a}\cos\theta$', 'A1').step(rf'attempt to use the area of a trapezium: $\frac{{1}}{{2}}\left({b}+{b}+{2*a}\cos\theta\right)\times {a}\sin\theta$', 'M1').step(rf'$=\left({b}+{a}\cos\theta\right)\times {a}\sin\theta$', 'A1', (sp.expand((b + a*sp.cos(R(1, 3)))*a*sp.sin(R(1, 3))), Ae.subs(th, R(1, 3)))).step(f'$A={At}$', 'AG').note('Drop a vertical line from the end of the base to find the height and the extra width. Then use the trapezium formula.')
        d1 = sp.diff(Ae, th)
        dt = rf'{a*b}\cos\theta+{a*a}\cos 2\theta'
        P = q.part(r'<p>Find $\dfrac{\mathrm{d}A}{\mathrm{d}\theta}$.</p>', 3).ans('expr', a*b*sp.cos(th) + a*a*sp.cos(2*th), dt).step(rf'writes $\sin\theta\cos\theta=\frac{{1}}{{2}}\sin 2\theta$, or attempts to use the product rule', 'M1').step(rf'$\frac{{\mathrm{{d}}A}}{{\mathrm{{d}}\theta}}={dt}$', 'A1A1', (d1.subs(th, R(1, 3)), (a*b*sp.cos(th) + a*a*sp.cos(2*th)).subs(th, R(1, 3)))).step(rf'<i>Accept equivalent forms such as ${a*b}\cos\theta+{a*a}\left(\cos^2\theta-\sin^2\theta\right)$.</i>').note('Use the double angle identity first, or use the product rule on sin θ cos θ.')
        cv = (-b + mp.sqrt(b*b + 8*a*a))/(4*a)
        t0 = mp.acos(cv)
        Am = a*b*mp.sin(t0) + a*a*mp.sin(t0)*mp.cos(t0)
        P = q.part(r'<p>Find the value of $\theta$ for which $A$ is greatest, and the greatest value of $A$.</p>', 4).ans('value', t0, sf=True, names=('θ',)).ans('value', Am, sf=True, names=('A',))
        P.step(r'sets $\frac{\mathrm{d}A}{\mathrm{d}\theta}=0$, or uses the graph of $A$', 'M1').step(rf'${2*a*a}\cos^2\theta+{a*b}\cos\theta-{a*a}=0$ &nbsp; <b>or</b> &nbsp; a correct graph with its maximum indicated', '(A1)', (2*a*a*cv**2 + a*b*cv - a*a, 0)).step(rf'$\theta={approx(t0)}$', 'A1').step(f'$A={approx(Am)}\\;(\\text{{cm}}^2)$', 'A1')
        P.note('Plot A against θ in radians and read off the maximum. Write down the equation you are solving as well.', 'Grapher: enter A as a function of x on 0 to π/2, then Calculate → Maximum.')
        vol = Am*lt*100/1000
        P = q.part(f'<p>The {nm} is ${q.g("lt", lt)}$ m long and is closed at both ends. Find the greatest volume of water, in litres, that it can hold when $\\theta$ has the value found in part (c).</p>', 2).ans('value', vol, sf=True, band=mp.mpf(sf3(Am).replace(r'\,', ''))*lt/10).step(rf'${dots(Am)}\times {lt*100}\div 1000$', '(M1)').step(f'${approx(vol)}$ litres', 'A1').slip(Am*lt, 'Change the length to centimetres before you multiply.').note('Work in centimetres and divide by 1000 at the end: one litre is 1000 cm³.')
        H = a*mp.sin(F_(t1))
        ct_ = mp.cot(F_(t1))
        full = b*H + H*H*ct_
        dd = (-b + mp.sqrt(b*b + 2*full*ct_))/(2*ct_)
        need(ct_ > .05)
        Wt = rf'{b}h+\frac{{h^{S("2")}}}{{\tan{q.g("t1", dec(t1))}}}'
        P = q.part(rf'<p>In a second design, $\theta={q.g("t1", dec(t1))}$ radians. Show that, when the depth of the water is $h$ cm, the area of the cross-section of the water is $\left({q.g("b", b)}h+\dfrac{{h^{S("2")}}}{{\tan{q.g("t1", dec(t1))}}}\right)$ cm².</p>', 3).proof()
        P.step(rf'the surface of the water extends $\frac{{h}}{{\tan{dec(t1)}}}$ beyond the base on each side', 'A1').step(rf'attempt to find the area: $\frac{{1}}{{2}}\left({b}+{b}+\frac{{2h}}{{\tan{dec(t1)}}}\right)h$', 'M1A1').step(rf'$={b}h+\frac{{h^2}}{{\tan{dec(t1)}}}$', 'AG').note('Split the water into a rectangle and two equal triangles. In each triangle, tan θ is the depth divided by the extra width.')
        P = q.part(f'<p>Find the depth of the water in this second design when the {nm} contains half of its maximum volume of water.</p>', 4).ans('value', dd, sf=True)
        P.step(rf'depth when full is ${a}\sin{dec(t1)}={dots(H)}$', '(A1)').step(rf'attempt to set up an equation: ${b}h+\frac{{h^2}}{{\tan{dec(t1)}}}=\frac{{1}}{{2}}\times {dots(full)}$', 'M1A1', (b*dd + dd*dd*ct_, full/2)).step(f'$h={approx(dd)}\\;(\\text{{cm}})$', 'A1').slip(H/2, 'Half the depth is not half the area, because the top is wider than the bottom.').note('Find the full area first, halve it, then solve for h. Reject the negative solution.', 'Equations → solver, or Grapher: intersect the curve with a horizontal line.')
    else:
        p, w = r.int(2, 9)*100, r.int(10, 30)*100
        c1, c2 = r.int(9, 30)*10, r.int(4, 20)*10
        need(c2 < .88*c1 and c2 >= .25*c1)
        x0 = p*mp.mpf(c2)/mp.sqrt(c1*c1 - c2*c2)
        need(x0 < .75*w)
        what, sea = r.choice([('an electricity cable', 'an offshore wind turbine'), ('a water pipe', 'an island'), ('an internet cable', 'a lighthouse')])
        wn = what.split(' ', 1)[1]
        pic = Plane(320, 180)
        sx = 1/1000
        T_, Q0, S_ = (0, p*sx), (0, 0), (w*sx, 0)
        Pp = (float(x0)*sx*1.0, 0)
        pic.seg((-.25*w*sx, 0), (1.12*w*sx, 0)).seg(T_, Q0, True).seg(T_, Pp).seg(Pp, S_)
        pic.dot(T_).dot(S_).dot(Pp).dot(Q0).text(T_, 'T', -11, -4).text(Q0, 'Q', -6, 13).text(Pp, 'P', 0, 13).text(S_, 'S', 0, 13).text((0, p*sx/2), f'{p} m', -28, 0)
        pic.text((w*sx*.95, p*sx*.8), 'sea', 0, 0, True)
        q.figure = pic.svg()
        q.stem = (f'<p>{what[0].upper() + what[1:]} is to be laid from a station $S$ on a straight coast to {sea} at $T$. The point $Q$ on the coast is the closest point to $T$, with $QT={q.g("p", p)}$ m and $QS={q.g("w", w)}$ m.</p>'
                  f'<p>The {wn} goes along the coast from $S$ to a point $P$ between $S$ and $Q$, where $QP=x$ m, and then straight under the sea from $P$ to $T$. It costs ${q.g("c2", c2)}$ euros per metre along the coast and ${q.g("c1", c1)}$ euros per metre under the sea.</p>{{FIG}}<p>The total cost is $C$ euros.</p>')
        Ce = c1*sp.sqrt(x**2 + p**2) + c2*(w - x)
        Ct = rf'{c1}\sqrt{{x^2+{p*p}}}+{c2}\left({w}-x\right)'
        P = q.part(rf'<p>Show that $C={q.g("Ce", Ce, Ct)}$, for ${S("0")}\leq x\leq {q.g("w", w)}$.</p>', 2).proof().step(rf'$PT=\sqrt{{x^2+{p}^2}}$', 'A1', (p**2, p*p)).step(rf'$PS={w}-x$, and multiplies each length by its cost per metre', 'A1').step(f'$C={Ct}$', 'AG').note('Use Pythagoras for the part under the sea. Label both lengths on the diagram before you multiply by the costs.')
        d1 = sp.diff(Ce, x)
        dt = rf'\frac{{{c1}x}}{{\sqrt{{x^2+{p*p}}}}}-{c2}'
        P = q.part(r'<p>Find $\dfrac{\mathrm{d}C}{\mathrm{d}x}$.</p>', 3).ans('expr', d1, dt).step('attempt to use the chain rule', 'M1').step(f'${dt}$', 'A1A1', (d1.subs(x, 7), c1*7/sp.sqrt(49 + p*p) - c2)).slip(d1 + 2*c2, 'The derivative of the second term is negative, because x is subtracted.').note('Write the square root as a power ½ and use the chain rule. The 2 from x² cancels the ½.')
        Cm = c1*mp.sqrt(x0**2 + p*p) + c2*(w - x0)
        P = q.part('<p>Find the value of $x$ for which $C$ is a minimum, and the minimum cost.</p>', 4).ans('value', x0, sf=True, names=('x',)).ans('value', Cm, sf=True, names=('C',))
        P.step(r'sets $\frac{\mathrm{d}C}{\mathrm{d}x}=0$, or uses the graph of $C$', 'M1').step(rf'${c1}x={c2}\sqrt{{x^2+{p*p}}}$ &nbsp; <b>or</b> &nbsp; a graph with its minimum indicated', '(A1)', (c1*x0, c2*mp.sqrt(x0**2 + p*p))).step(f'$x={approx(x0)}$', 'A1').step(f'minimum cost is ${approx(Cm)}$ euros', 'A1')
        P.note('Graph C on the domain given and find the minimum. Quote the equation you solved to protect the method mark.', 'Grapher: Calculate → Minimum. Choose the window from the domain, since the costs are large.')
        sv = c1*mp.sqrt(F_(p)**2 + F_(w)**2)
        pc = (sv - Cm)/sv*100
        need(pc > 1)
        P = q.part(f'<p>Find the percentage saved by this route, compared with laying the {wn} under the sea in a straight line from $S$ to $T$.</p>', 3).ans('value', pc, sf3(pc) + r'\%', sf=True, band=(sv - mp.mpf(sf3(Cm).replace(r'\,', '')))/sv*100)
        P.step(rf'direct cost $={c1}\sqrt{{{w}^2+{p}^2}}={dots(sv, 8)}$', '(A1)').step(rf'attempt to find $\frac{{\text{{direct cost}}-\text{{minimum cost}}}}{{\text{{direct cost}}}}\times 100$', 'M1').step(f'${approx(pc, chr(92)+'%')}$', 'A1').slip((sv - Cm)/Cm*100, 'Divide by the cost you are comparing with, which is the direct cost.').note('“Compared with” tells you which cost goes in the denominator.')
        P = q.part(rf'<p>Let $\alpha$ be the angle $\mathrm{{Q\hat{{T}}P}}$ for the cheapest route. Show that $\sin\alpha={q.g("sa", R(c2, c1), tx(R(c2, c1)))}$.</p>', 2).proof().step(r'$\sin\alpha=\frac{QP}{PT}=\frac{x}{\sqrt{x^2+' + str(p*p) + '}}$', 'M1').step(rf'from $\frac{{\mathrm{{d}}C}}{{\mathrm{{d}}x}}=0$, this is $\frac{{{c2}}}{{{c1}}}$', 'A1', (x0/mp.sqrt(x0**2 + p*p), F_(R(c2, c1)))).step(rf'$\sin\alpha={tx(R(c2, c1))}$', 'AG').note('Write sin α with the sides of the triangle QTP. The same fraction appears in dC/dx.')
        P = q.part(f'<p>The station $S$ could be built at a different distance from $Q$. The cheapest route includes a section along the coast if and only if $QS>d$ metres. Find the value of $d$, giving a reason for your answer.</p>', 3).ans('value', x0, sf=True)
        P.step(r'the angle $\alpha$ for the cheapest route does not depend on the distance $QS$, so $P$ stays in the same position', 'R1').step('there is a section along the coast only if $S$ is further from $Q$ than $P$ is', 'R1').step(f'$d={approx(x0)}$', 'A1').note('Look back at part (e): the angle depends only on the two costs. So ask when S reaches P.')
