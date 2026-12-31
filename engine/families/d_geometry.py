import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane

x, t, p_ = sp.symbols('x t p')
R, pi = sp.Rational, sp.pi
F_ = lambda v: mp.mpf(str(v))
rad, deg = mp.radians, mp.degrees
LT, GT = '&lt;', '&gt;'
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'
hat = lambda s: rf'\mathrm{{{s[0]}\hat{{{s[1]}}}{s[2]}}}'
dg = r'^\circ'


@family('geom.solids', 'Three-dimensional geometry', {'pyramid': ['SL3.1', 'SL3.2'], 'composite': ['SL3.1', 'SL2.10'], 'coordinates': ['SL3.1', 'SL3.3']},
        (2,), 'A', {'pyramid': 3, 'composite': 2, 'coordinates': 2}, points='ABCDVMO')
def solids(q, r, route):
    if route == 'pyramid':
        a, b, h = r.int(4, 15), r.int(4, 15), r.int(5, 22)
        need(a != b)
        half = mp.sqrt(a*a + b*b)/2
        need(abs(half - mp.nint(half)) > 1e-9)
        A_, B_, C_, D_ = (0, 0), (3.2, 0), (4.6, 1.25), (1.4, 1.25)
        O_ = (2.3, .625)
        V_ = (2.3, 3.6)
        P = Plane(260, 230)
        P.seg(A_, B_).seg(B_, C_).seg(C_, D_, True).seg(D_, A_, True).seg(A_, V_).seg(B_, V_).seg(C_, V_).seg(D_, V_, True)
        for pt, s, dx, dy in ((A_, 'A', -9, 8), (B_, 'B', 7, 9), (C_, 'C', 12, 0), (D_, 'D', -9, -8), (V_, 'V', 0, -12)):
            P.text(pt, s, dx, dy)
        q.stem = (f'<p>The diagram shows a right pyramid with a rectangular base $ABCD$ and vertex $V$. $AB={q.g("a", a)}$ cm, $BC={q.g("b", b)}$ cm, '
                  f'and the vertical height of the pyramid is ${q.g("h", h)}$ cm.</p>{{FIG}}')
        q.figure = P.svg()
        e = mp.sqrt(half**2 + h*h)
        A = q.part('<p>Find the length of $[VA]$.</p>', 3).ans('value', e, sf=True)
        A.step(rf'half of the diagonal is $\frac{{1}}{{2}}\sqrt{{{a}^2+{b}^2}}={dots(half)}$', '(M1)').step(rf'$VA=\sqrt{{\left({dots(half)}\right)^2+{h}^2}}$', '(M1)').step(f'$={approx(e)}$ (cm)', 'A1')
        A.slip(mp.sqrt(4*half**2 + h*h), 'You used the whole diagonal. The foot of the height is at the middle of the base.').note('Draw the right-angled triangle made by the vertex, the centre of the base and a corner.')
        w = deg(mp.atan(h/half))
        B = q.part('<p>Find the angle between $[VA]$ and the base of the pyramid.</p>', 2).ans('value', w, sf3(w)+dg, sf=True)
        B.step(rf'$\tan\theta=\frac{{{h}}}{{{dots(half)}}}$', '(M1)').step(f'$\\theta={sf3(w)}{dg}$ &nbsp; $({dots(w)}{dg})$', 'A1').slip(90 - w, 'That is the angle with the vertical height, not with the base.').note('The angle between a line and a plane is the angle between the line and its shadow on the plane.')
        which = r.choice(['VBC', 'VAB'])
        base, perp = (b, a) if which == 'VBC' else (a, b)
        sl = mp.sqrt(h*h + mp.mpf(perp)**2/4)
        if r.random() < .5:
            ar = base*sl/2
            C = q.part(f'<p>Find the area of the triangular face ${which}$.</p>', 3).ans('value', ar, sf=True)
            C.step(rf'height of the face is $\sqrt{{{h}^2+\left(\frac{{{perp}}}{{2}}\right)^2}}={dots(sl)}$', 'M1A1').step(f'area $={approx(ar)}$ (cm$^2$)', 'A1')
            C.slip(mp.mpf(base*h)/2, 'You used the height of the pyramid. The height of a sloping face is longer.').note('Find the height of the face from the middle of its base edge up to V first.')
        else:
            f = deg(mp.atan(h/(mp.mpf(perp)/2)))
            C = q.part(f'<p>Find the angle between the face ${which}$ and the base of the pyramid.</p>', 3).ans('value', f, sf3(f)+dg, sf=True)
            C.step(f'recognises that the angle is measured at the midpoint of $[{which[1:]}]$', '(M1)').step(rf'$\tan\phi=\frac{{{h}}}{{{tx(R(perp, 2))}}}$', '(A1)').step(f'$\\phi={sf3(f)}{dg}$ &nbsp; $({dots(f)}{dg})$', 'A1')
            C.slip(deg(mp.atan(h/(mp.mpf(base)/2))), 'You used half of the wrong side of the base. Go from the centre straight to the midpoint of the edge.').note('Measure the angle between two planes along lines that are both perpendicular to the edge where they meet.')
    elif route == 'composite':
        kind = r.choice(['cone', 'cylinder'])
        rr, h = R(r.int(5, 24), 2), r.int(5, 26)
        rf_, rt = F_(float(rr)), str(float(rr)).replace('.0', '')
        need(h > rr)
        if kind == 'cone':
            q.stem = f'<p>A solid toy is made from a cone joined to a hemisphere. The cone and the hemisphere have the same radius, ${q.g("r", rt)}$ cm, and their circular faces are joined exactly. The vertical height of the cone is ${q.g("h", h)}$ cm.</p>'
            V = mp.pi*rf_**2*h/3 + 2*mp.pi*rf_**3/3
            sl = mp.sqrt(rf_**2 + h*h)
            Ar = mp.pi*rf_*sl + 2*mp.pi*rf_**2
            v1, a1 = rf'\frac{{1}}{{3}}\pi\times {rt}^2\times {h}', rf'\pi\times {rt}\times {dots(sl)}'
            bad = Ar + mp.pi*rf_**2
        else:
            q.stem = f'<p>A storage tank is made from a cylinder with a hemisphere on top. The cylinder and the hemisphere have the same radius, ${q.g("r", rt)}$ m, and the height of the cylinder is ${q.g("h", h)}$ m.</p>'
            V = mp.pi*rf_**2*h + 2*mp.pi*rf_**3/3
            Ar = 2*mp.pi*rf_*h + 3*mp.pi*rf_**2
            v1, a1 = rf'\pi\times {rt}^2\times {h}', rf'2\pi\times {rt}\times {h}+\pi\times {rt}^2'
            bad = Ar - mp.pi*rf_**2
        u = 'cm' if kind == 'cone' else 'm'
        A = q.part(f'<p>Find the volume of the {"toy" if kind == "cone" else "tank"}.</p>', 3).ans('value', V, sf=True)
        A.step(f'attempt to add the volumes of the two parts', '(M1)').step(rf'${v1}+\frac{{1}}{{2}}\times\frac{{4}}{{3}}\pi\times {rt}^3$', '(A1)').step(f'$={approx(V)}$ ({u}$^3$)', 'A1')
        A.slip(V + 2*mp.pi*rf_**3/3, 'You used a whole sphere. The question has a hemisphere, which is half of it.').note('The formulas for a cone, a cylinder and a sphere are in the formula booklet. Halve the sphere for a hemisphere.')
        B = q.part(f'<p>Find the total surface area of the {"toy" if kind == "cone" else "tank, including its base"}.</p>', 4).ans('value', Ar, sf=True)
        if kind == 'cone':
            B.step(rf'slant height is $\sqrt{{{rt}^2+{h}^2}}={dots(sl)}$', '(A1)')
        else:
            B.step('recognises that the flat face of the hemisphere is inside the tank', '(R1)')
        B.step(rf'${a1}+2\pi\times {rt}^2$', '(M1)(A1)').step(f'$={approx(Ar)}$ ({u}$^2$)', 'A1')
        B.slip(bad, 'You counted a circle that is hidden inside the join.' if kind == 'cone' else 'You left out the circular base.').note('List the surfaces you could touch from outside. Faces that are joined together do not count.')
    else:
        a = [r.int(-9, 9) for _ in range(2)] + [r.int(0, 9)]
        b = [r.int(-9, 9) for _ in range(2)] + [r.int(0, 14)]
        d = [v - u for u, v in zip(a, b)]
        need(d[2] > 1 and d[0] and d[1] and (sum(d) % 2 == 0 or True))
        L2 = sum(v*v for v in d)
        L = mp.sqrt(L2)
        flat = mp.sqrt(d[0]**2 + d[1]**2)
        need(L != mp.nint(L))
        s = r.int(3, 12)
        kind = r.choice(['sphere', 'speed'])
        A_t, B_t = [f'({q.g(n+"1", v[0])},\\,{q.g(n+"2", v[1])},\\,{q.g(n+"3", v[2])})' for n, v in (('a', a), ('b', b))]
        what = r.choice(['A drone flies in a straight line', 'A cable is stretched tightly', 'A bird flies in a straight line']) if kind == 'speed' else None
        q.stem = (f'<p>{what} from the point $A{A_t}$ to the point $B{B_t}$. All coordinates are in metres, and the $z$-axis is vertical.</p>' if kind == 'speed'
                  else f'<p>The points $A{A_t}$ and $B{B_t}$ are the ends of a diameter of a sphere. All coordinates are in centimetres, and the $z$-axis is vertical.</p>')
        if kind == 'sphere':
            m = tuple(R(u+v, 2) for u, v in zip(a, b))
            A = q.part('<p>Write down the coordinates of the centre of the sphere.</p>', 1).ans('tuple', m, rf'\left({tx(m[0])},\,{tx(m[1])},\,{tx(m[2])}\right)')
            A.step(f'${A.answers[0].tex}$', 'A1').slip(tuple(R(v-u, 2) for u, v in zip(a, b)), 'You subtracted the coordinates. A midpoint is the mean of the two points.').note('The centre is the midpoint of a diameter: average each coordinate.')
        u = 'm' if kind == 'speed' else 'cm'
        B = q.part('<p>Find the distance between $A$ and $B$.</p>', 2).ans('value', L, sf=True)
        B.step(rf'$\sqrt{{{"+".join(f"({v})^2" if v < 0 else f"{v}^2" for v in d)}}}$', '(M1)').step(f'$={approx(L)}$ ({u})', 'A1').note('Square the difference in each coordinate, add, then take the square root.')
        if kind == 'sphere':
            V = mp.pi*L**3/6
            C = q.part('<p>Find the volume of the sphere.</p>', 2).ans('value', V, sf=True, band=mp.pi*F_(sf3(L))**3/6)
            C.step(rf'$\frac{{4}}{{3}}\pi\left(\frac{{{dots(L)}}}{{2}}\right)^3$', '(M1)').step(f'$={approx(V)}$ (cm$^3$)', 'A1').slip(8*V, 'You used the diameter as the radius.').note('Halve the diameter first, and keep the unrounded length in the calculator.')
        w = deg(mp.asin(d[2]/L))
        D = q.part('<p>Find the angle, in degrees, between $(AB)$ and the horizontal.</p>', 2).ans('value', w, sf3(w)+dg, sf=True)
        D.step(rf'$\sin\theta=\frac{{{d[2]}}}{{{dots(L)}}}$', '(M1)').step(f'$\\theta={sf3(w)}{dg}$ &nbsp; $({dots(w)}{dg})$', 'A1').slip(90-w, 'That is the angle with the vertical.').note('The rise is the change in z. The line itself is the hypotenuse.')
        if kind == 'speed':
            hh = r.int(a[2]+1, b[2]-1) if b[2] - a[2] > 1 else None
            need(hh)
            k = R(hh - a[2], d[2])
            pt = tuple(u_ + k*v for u_, v in zip(a, d))
            need(max(c.q if hasattr(c, 'q') else 1 for c in map(sp.sympify, pt)) <= 12)
            C = q.part(f'<p>Find the coordinates of the point on $[AB]$ that has a $z$-coordinate of ${q.g("hh", hh)}$.</p>', 3)
            pt = tuple(map(sp.sympify, pt))
            C.ans('tuple', pt, rf'\left({tx(pt[0])},\,{tx(pt[1])},\,{pt[2]}\right)').step(f'the point is ${tx(k)}$ of the way from $A$ to $B$', '(M1)(A1)').step(f'${C.answers[0].tex}$', 'A1').note('Find what fraction of the total rise has been completed. The x and y coordinates change by the same fraction.')


@family('geom.navigation', 'Bearings, elevation and survey problems', {'bearings': ['SL3.3', 'SL3.2'], 'elevation': ['SL3.3', 'SL3.2'], 'field': ['SL3.3', 'SL3.2']}, (2,), 'A', {'bearings': 3, 'elevation': 4, 'field': 2}, points='ABCDFTN')
def navigation(q, r, route):
    b3 = lambda v: str(v).zfill(3)
    if route == 'bearings':
        b1, turn = r.int(15, 80), r.int(35, 120)
        side = 1
        b2 = b1 + turn
        d1, d2 = r.int(8, 45), r.int(8, 45)
        need(d1 != d2 and b2 < 178)
        ang = 180 - turn
        AC = mp.sqrt(d1*d1 + d2*d2 - 2*d1*d2*mp.cos(rad(ang)))
        th = deg(mp.acos((d1*d1 + AC**2 - d2*d2)/(2*d1*AC)))
        be = b1 + th
        need(abs(be - 90) > .6 and be >= 100 or be < 99)
        who, u = r.choice([('A ship sails', 'km'), ('A plane flies', 'km'), ('A yacht sails', 'km'), ('A helicopter flies', 'km')])
        pt = lambda o, l, b: (o[0] + l*math.sin(math.radians(b)), o[1] + l*math.cos(math.radians(b)))
        A0 = (0, 0)
        B0 = pt(A0, d1, b1)
        C0 = pt(B0, d2, b2)
        P = Plane(280, 240).seg(A0, B0).seg(B0, C0).seg(A0, C0, True)
        n = max(d1, d2)*.45
        P.seg(A0, (0, n), True).seg(B0, (B0[0], B0[1]+n), True).text((0, n), 'N', 0, -10).text((B0[0], B0[1]+n), 'N', 0, -10)
        P.text(A0, 'A', -10, 6).text(B0, 'B', -10, -8).text(C0, 'C', 11, 6)
        q.stem = (f'<p>{who} from $A$ to $B$, a distance of ${q.g("d1", d1)}$ {u}, on a bearing of ${q.g("b1", b1, b3(b1))}^\\circ$. '
                  f'It then changes direction and travels ${q.g("d2", d2)}$ {u} from $B$ to $C$ on a bearing of ${q.g("b2", b2, b3(b2))}^\\circ$.</p>{{FIG}}')
        q.figure = P.svg()
        A = q.part(f'<p>Show that ${hat("ABC")}={q.g("ang", ang)}^\\circ$.</p>', 2).proof()
        A.step(f'the angle at $B$ between $(BA)$ and south is ${b1}{dg}$, and between $(BC)$ and south is ${180-b2}{dg}$', 'M1A1', (b1 + 180 - b2, ang)).step(f'${hat("ABC")}={b1}{dg}+{180-b2}{dg}={ang}{dg}$', 'AG')
        A.note('Draw a north line at B. Parallel north lines give equal alternate angles.')
        B = q.part(f'<p>Find the distance from $A$ to $C$.</p>', 3).ans('value', AC, sf=True)
        B.step('attempt to use the cosine rule', '(M1)').step(rf'$AC^2={d1}^2+{d2}^2-2\times {d1}\times {d2}\cos {ang}{dg}$', '(A1)').step(f'$AC={approx(AC)}$ ({u})', 'A1')
        B.slip(mp.sqrt(d1*d1 + d2*d2 - 2*d1*d2*mp.cos(ang)), 'Your calculator was in radians.').slip(mp.sqrt(d1*d1 + d2*d2 + 2*d1*d2*mp.cos(rad(ang))), 'Check the sign in the cosine rule: it is minus 2ab cos C.')
        B.note('Two sides and the angle between them: cosine rule.', 'Settings → Angle measure → degrees.')
        C = q.part('<p>Find the bearing of $C$ from $A$.</p>', 3).ans('value', be, sf3(be)+dg, sf=True)
        C.step(rf'$\frac{{\sin\mathrm{{B\hat{{A}}C}}}}{{{d2}}}=\frac{{\sin {ang}{dg}}}{{{dots(AC)}}}$ &nbsp; <b>or</b> the cosine rule', '(M1)', (mp.sin(rad(th))/d2, mp.sin(rad(ang))/AC)).step(f'${hat("BAC")}={dots(th)}{dg}$', '(A1)').step(f'bearing is ${sf3(be)}{dg}$ &nbsp; $({dots(be)}{dg})$', 'A1')
        C.slip(th, 'You found the angle inside the triangle. Add the first bearing to it.').note('A bearing is measured clockwise from north, so add the angle in the triangle to the first bearing.')
    elif route == 'elevation':
        al, be, d = r.int(18, 55), r.int(18, 55), r.int(30, 180)
        need(abs(al - be) > 3)
        ca, cb = 1/mp.tan(rad(al)), 1/mp.tan(rad(be))
        h = d/mp.sqrt(ca*ca + cb*cb)
        what = r.choice(['tower', 'radio mast', 'lighthouse', 'flagpole', 'wind turbine'])
        q.stem = (f'<p>The point $F$ is at the foot of a vertical {what} of height $h$ metres. Point $A$ is due south of $F$ and point $B$ is due east of $F$. Points $A$, $B$ and $F$ are on horizontal ground, and $AB={q.g("d", d)}$ m.</p>'
                  f'<p>The angle of elevation of the top of the {what} is ${q.g("al", al)}^\\circ$ from $A$ and ${q.g("be", be)}^\\circ$ from $B$.</p>')
        A = q.part('<p>Write down an expression, in terms of $h$, for $AF$ and an expression for $BF$.</p>', 2).proof()
        A.step(rf'$AF=\frac{{h}}{{\tan {al}{dg}}}$', 'A1').step(rf'$BF=\frac{{h}}{{\tan {be}{dg}}}$', 'A1').note('In each vertical right-angled triangle, h is opposite the angle of elevation.')
        B = q.part('<p>Find the value of $h$.</p>', 4).ans('value', h, sf=True)
        B.step('recognises that $AFB$ is a right angle and uses Pythagoras’ theorem', 'M1').step(rf'$\frac{{h^2}}{{\tan^2 {al}{dg}}}+\frac{{h^2}}{{\tan^2 {be}{dg}}}={d}^2$', 'A1', (h*h*ca*ca + h*h*cb*cb, d*d)).step('attempt to solve for $h$', '(M1)').step(f'$h={approx(h)}$', 'A1')
        B.slip(d/(ca+cb), 'You added the distances as if A, F and B were on one line. They make a right angle at F.').slip(d/mp.sqrt(mp.tan(rad(al))**2 + mp.tan(rad(be))**2), 'You multiplied by the tangents. The distance along the ground is h divided by tan.')
        B.note('South and east are perpendicular, so the triangle on the ground is right-angled at F.')
        ab = deg(mp.atan(cb/ca))
        C = q.part('<p>Find the bearing of $B$ from $A$.</p>', 2).ans('value', ab, sf3(ab)+dg, sf=True)
        C.step(rf'$\tan\theta=\frac{{BF}}{{AF}}=\frac{{\tan {al}{dg}}}{{\tan {be}{dg}}}$', '(M1)').step(f'bearing is ${sf3(ab)}{dg}$ &nbsp; $({dots(ab)}{dg})$', 'A1').slip(90-ab, 'You found the angle at B. A bearing from A is measured from north at A.').note('North from A points towards F. The bearing is the angle at A in the ground triangle. In an answer, a leading zero is used for bearings under 100°.')
    else:
        a, b, c = [r.int(22, 95) for _ in range(3)]
        need(len({a, b, c}) == 3 and a + b > c*1.08 and a + c > b*1.08 and b + c > a*1.08)
        B_ = deg(mp.acos(mp.mpf(a*a + c*c - b*b)/(2*a*c)))
        need(abs(B_ - 90) > 3)
        ar = a*c*mp.sin(rad(B_))/2
        what, u = r.choice([('field', 'crop'), ('park', 'grass'), ('garden', 'lawn')])
        q.stem = f'<p>A triangular {what} $ABC$ has sides $AB={q.g("c", c)}$ m, $BC={q.g("a", a)}$ m and $CA={q.g("b", b)}$ m.</p>'
        A = q.part(f'<p>Find ${hat("ABC")}$.</p>', 3).ans('value', B_, sf3(B_)+dg, sf=True)
        A.step('attempt to use the cosine rule', '(M1)').step(rf'$\cos {hat("ABC")}=\frac{{{c}^2+{a}^2-{b}^2}}{{2\times {c}\times {a}}}$', '(A1)', (mp.cos(rad(B_)), mp.mpf(a*a+c*c-b*b)/(2*a*c))).step(f'${hat("ABC")}={sf3(B_)}{dg}$ &nbsp; $({dots(B_)}{dg})$', 'A1')
        A.slip(deg(mp.acos(mp.mpf(a*a + b*b - c*c)/(2*a*b))), 'That is the angle at C. The side opposite the angle you want is the one subtracted.').slip(rad(B_), 'Your answer is in radians. It is acceptable only with the unit stated; the question expects degrees here.')
        A.note('Three sides known: cosine rule rearranged for the angle. The side opposite the angle has the minus sign.', 'Settings → Angle measure → degrees.')
        B = q.part(f'<p>Find the area of the {what}.</p>', 2).ans('value', ar, sf=True, band=a*c*mp.sin(rad(F_(sf3(B_))))/2)
        B.step(rf'$\frac{{1}}{{2}}\times {c}\times {a}\times\sin {dots(B_)}{dg}$', '(M1)').step(f'$={approx(ar)}$ (m$^2$)', 'A1').slip(2*ar, 'You left out the ½.').note('Area = ½ab sin C uses two sides and the angle between them.')
        dist = 2*ar/b
        C = q.part(f'<p>A straight path is built from $B$ to the side $[CA]$. Find the shortest possible length of the path.</p>', 2).ans('value', dist, sf=True)
        need(a*a + b*b > c*c and b*b + c*c > a*a)
        C.step(rf'the shortest path is perpendicular to $[CA]$: $\frac{{1}}{{2}}\times {b}\times d={dots(ar)}$', '(M1)').step(f'$d={approx(dist)}$ (m)', 'A1').note('The shortest distance to a line is the perpendicular one. It is also a height of the triangle, so use the area.')


@family('trig.models', 'Periodic models', {'tide': ['SL3.7', 'SL2.10'], 'wheel': ['SL3.7', 'SL2.10', 'SL3.4'], 'rates': ['SL3.7', 'SL5.6', 'SL2.10']}, (2,), 'A', {'tide': 3, 'wheel': 3, 'rates': 4})
def trig_models(q, r, route):
    if route == 'tide':
        lo, hi = r.int(6, 40), r.int(60, 145)
        need((hi - lo) % 2 == 0)
        lo_, hi_ = R(lo, 10), R(hi, 10)
        t1, half = r.int(1, 5), r.choice([5, 6, 7, 6.2, 6.5])
        half = R(str(half))
        t2 = t1 + half
        a, d = (hi_-lo_)/2, (hi_+lo_)/2
        b = pi/half
        ds = lambda v: str(float(v)).replace('.0', '') if float(v) == int(v) else str(float(v))
        q.stem = (f'<p>The depth of water, $D$ metres, in a harbour $t$ hours after midnight is modelled by $D(t)=a\\cos\\left(b(t-c)\\right)+d$, where $a,\\,b,\\,c,\\,d>{S("0")}$.</p>'
                  f'<p>The greatest depth, ${q.g("hi", ds(hi_))}$ m, first occurs at $t={q.g("t1", t1)}$. The next least depth, ${q.g("lo", ds(lo_))}$ m, occurs at $t={q.g("t2", ds(t2))}$.</p>')
        A = q.part('<p>Find the value of $a$ and the value of $d$.</p>', 2)
        A.ans('tuple', (a, d), f'a={ds(a)},\\;d={ds(d)}', names=('a', 'd')).step(rf'$a=\frac{{{ds(hi_)}-{ds(lo_)}}}{{2}}={ds(a)}$', 'A1').step(rf'$d=\frac{{{ds(hi_)}+{ds(lo_)}}}{{2}}={ds(d)}$: $a={ds(a)},\;d={ds(d)}$', 'A1').slip((hi_-lo_, d), 'The amplitude is half of the distance between greatest and least.')
        A.note('Amplitude = half the difference. Mean line = average of greatest and least.')
        bv = mp.pi/F_(ds(half))
        B = q.part('<p>Find the value of $b$.</p>', 2).ans('value', bv, sf=True)
        B.step(f'period is $2\\times {ds(half)}={ds(2*half)}$', '(M1)').step(rf'$b=\frac{{2\pi}}{{{ds(2*half)}}}={approx(bv)}$', 'A1').slip(2*bv, 'From greatest to least is only half of a period.').note('b = 2π ÷ period. From a maximum to the next minimum is half a period.', 'Settings → Angle measure → radians.')
        H = R(r.int(lo + 8, hi - 8), 10)
        need(abs(H - d) > R(3, 10))
        w = 2*mp.acos(F_(str(sp.N((H-d)/a, 25))))/bv
        C = q.part(f'<p>A boat can enter the harbour only when the depth is at least ${q.g("H", ds(H))}$ m. Find the length of time, in hours, in one complete cycle during which the boat can enter.</p>', 4).ans('value', w, sf=True)
        t0 = w/2
        C.step(rf'${ds(a)}\cos\left(b(t-{t1})\right)+{ds(d)}={ds(H)}$', '(M1)').step(f'solutions either side of $t={t1}$: $t={dots(t1-t0) if t1-t0 != 0 else 0}$ and $t={dots(t1+t0)}$', 'A1', (F_(ds(a))*mp.cos(bv*t0) + F_(ds(d)), F_(ds(H)))).step('attempt to subtract the two times', '(M1)').step(f'${approx(w)}$ (hours)', 'A1')
        C.slip(2*F_(ds(half)) - w, 'That is how long the water is too shallow.').slip(w/2, 'You counted only one side of high tide.').note('Sketch one cycle with the horizontal line. The time you want is the part of the cycle above the line.', 'Grapher: draw D(t) and y = H, then Find → Intersection twice. Subtract the unrounded times.')
    elif route == 'wheel':
        dia, base, T = r.int(20, 130), r.int(1, 6), r.choice([6, 8, 9, 12, 15, 18, 20, 24, 25, 30, 36, 40])
        need(dia % 2 == 0 or True)
        rr = R(dia, 2)
        mid = rr + base
        q.stem = (f'<p>A Ferris wheel has diameter ${q.g("dia", dia)}$ m, and its lowest point is ${q.g("base", base)}$ m above the ground. It turns at a constant rate and completes one rotation every ${q.g("T", T)}$ minutes. '
                  f'A passenger gets on at the lowest point at time $t={S("0")}$.</p><p>The height, $h$ metres, of the passenger above the ground after $t$ minutes is modelled by $h(t)=p\\cos(qt)+s$, where $p,\\,q,\\,s\\in\\mathbb{{R}}$ and $q>{S("0")}$.</p>')
        A = q.part('<p>Find the value of $p$, the value of $q$ and the value of $s$.</p>', 3)
        qq = 2*pi/T
        A.ans('tuple', (-rr, qq, mid), f'p={tx(-rr)},\\;q={tx(qq)},\\;s={tx(mid)}', names=('p', 'q', 's')).step(f'$p={tx(-rr)}$', 'A1').step(rf'$q=\frac{{2\pi}}{{{T}}}$', 'A1').step(rf'$s={base}+{tx(rr)}={tx(mid)}$: $p={tx(-rr)},\;q={tx(qq)},\;s={tx(mid)}$', 'A1')
        A.slip((rr, qq, mid), 'The passenger starts at the lowest point, so p must be negative.').note('s is the height of the centre. The radius gives the size of p, and starting at the bottom makes it negative.')
        f = lambda u: float(mid) - rr*mp.cos(2*mp.pi*u/T)
        H = r.int(base + 6, base + dia - 6)
        v = F_(str(sp.N(mid - H, 25)))/F_(str(sp.N(rr, 25)))
        tt = mp.acos(v)*T/(2*mp.pi)
        B = q.part(f'<p>Find the first time at which the passenger is ${q.g("H", H)}$ m above the ground.</p>', 3).ans('value', tt, sf=True)
        B.step(rf'${tx(-rr)}\cos\left({tx(qq)}t\right)+{tx(mid)}={H}$', '(M1)').step('attempt to solve, using a graph or $\\arccos$', '(M1)').step(f'$t={approx(tt)}$ (minutes)', 'A1').slip(T - tt, 'That is the second time, on the way down.').note('Set the model equal to the height. The first solution is on the way up.', 'Radians. Grapher → Find → Intersection, and take the first one.')
        tot = T - 2*tt
        C = q.part(f'<p>Find the percentage of one rotation during which the passenger is more than ${q.g("H", H)}$ m above the ground.</p>', 2).ans('value', 100*tot/T, sf3(100*tot/T)+r'\%', sf=True)
        C.step(rf'$\frac{{{T}-2\times {dots(tt)}}}{{{T}}}\times 100$', '(M1)').step(rf'$={sf3(100*tot/T)}\%$ &nbsp; $({dots(100*tot/T)}\%)$', 'A1').slip(200*tt/T, 'That is the percentage of the time spent below this height.').note('Use the symmetry of the wheel: the time below the height is the same going up and coming down.')
    else:
        A_, C_, B_ = R(r.int(8, 40), 10), R(r.int(100, 135), 10), 365
        c = r.int(70, 95)
        ds = lambda v: str(float(v)).replace('.0', '') if float(v) == int(v) else str(float(v))
        a_, c_ = F_(ds(A_)), F_(ds(C_))
        f = lambda u: a_*mp.sin(2*mp.pi*(u-c)/365) + c_
        q.stem = (f'<p>The number of hours of daylight, $H$, in a city on day $t$ of a year is modelled by $H(t)={q.g("A", ds(A_))}\\sin\\left({q.g("w", 2*pi/365, fr(chr(92)+"mathrm{2}" if 0 else "2"+chr(92)+"pi", "365"))}(t-{q.g("c", c)})\\right)+{q.g("C", ds(C_))}$, where ${S("1")}\\leq t\\leq {S("365")}$.</p>')
        mx = c_ + a_
        A = q.part('<p>Write down the greatest number of hours of daylight, according to the model.</p>', 1).ans('value', C_ + A_, ds(C_+A_)).step(f'${ds(C_+A_)}$', 'A1').slip(C_ - A_, 'That is the least value.').note('Sine is at most 1, so the greatest value is the middle value plus the amplitude.')
        H0 = C_ + R(r.int(2, 9), 10)*A_*R(1, 1)
        H0 = R(int(round(float(H0)*10)), 10)
        need(C_ < H0 < C_ + A_*R(9, 10))
        z = mp.asin((F_(ds(H0)) - c_)/a_)*365/(2*mp.pi)
        u1, u2 = c + z, c + mp.mpf(365)/2 - z
        nd = int(mp.floor(u2) - mp.ceil(u1) + 1)
        need(min(abs(u1-mp.nint(u1)), abs(u2-mp.nint(u2))) > .05)
        B = q.part(f'<p>Find the number of days on which the model predicts more than ${q.g("H", ds(H0))}$ hours of daylight.</p>', 4).ans('value', sp.Integer(nd))
        B.step(f'attempt to solve $H(t)={ds(H0)}$', '(M1)').step(f'$t={dots(u1)}$ and $t={dots(u2)}$', 'A1A1', (f(u1), F_(ds(H0))), (f(u2), F_(ds(H0)))).step(f'days ${int(mp.ceil(u1))}$ to ${int(mp.floor(u2))}$, so ${nd}$ days', 'A1').slip(sp.Integer(nd-1), 'Count both end days: last − first + 1.')
        B.note('Find both times, decide which whole days lie between them, and count both ends.', 'Grapher: H(t) and the horizontal line, with x from 1 to 365.')
        t0 = r.int(10, 350)
        rt = mp.diff(f, t0)
        need(abs(rt) > .004)
        C = q.part(f'<p>Find the rate at which the number of hours of daylight is changing on day ${q.g("t0", t0)}$. State whether it is increasing or decreasing.</p>', 3).ans('value', rt, sf=True)
        C.step(f"attempt to find $H'({t0})$", '(M1)').step(f'${approx(rt)}$ (hours per day)', 'A1').step(f'the number of hours is {"increasing" if rt > 0 else "decreasing"}, since $H\'({t0}){GT if rt > 0 else LT}0$', 'R1')
        C.slip(rt*365/(2*mp.pi), 'You forgot the chain rule: multiply by the coefficient of t.').note('A rate of change is a derivative. A positive value means increasing. In the box, type only the number.', 'Radians. Toolbox → Calculus → diff(H(t), t, value).')


TRIP = [(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17), (7, 24, 25)]


@family('trig.values', 'Exact trigonometry', {'two_angles': ['AHL3.10', 'SL3.6', 'SL3.5'], 'symmetry': ['AHL3.11', 'SL3.6', 'AHL3.9'], 'inverse': ['AHL3.9', 'AHL3.10'], 'graph': ['SL3.7', 'SL3.8']},
        (1,), 'A', {'two_angles': 3, 'symmetry': 3, 'inverse': 4, 'graph': 2})
def trig_values(q, r, route):
    if route == 'two_angles':
        def ratio():
            if r.random() < .5:
                a, b, c = r.choice(TRIP)
                return R(a, c), R(b, c)
            c = r.int(3, 7)
            a = r.int(1, c-1)
            return R(a, c), sp.sqrt(c*c - a*a)/c
        sA, cA = ratio()
        cB, sB = ratio()
        cA = -cA
        need(sA != cB and sA != sB)
        q.stem = (f'<p>Angles $A$ and $B$ satisfy $\\sin A={q.g("sA", sA)}$, where $\\frac{{\\pi}}{{{S("2")}}}<A<\\pi$, and $\\cos B={q.g("cB", cB)}$, where ${S("0")}<B<\\frac{{\\pi}}{{{S("2")}}}$.</p>')
        A = q.part('<p>Find the value of $\\cos A$ and the value of $\\sin B$.</p>', 3).ans('tuple', (cA, sB), rf'\cos A={tx(cA)},\;\sin B={tx(sB)}', names=(r'\cos A', r'\sin B'))
        A.step(r'attempt to use $\sin^2\theta+\cos^2\theta=1$, or a right-angled triangle', '(M1)').step(rf'$\cos A={tx(cA)},\;\sin B={tx(sB)}$', 'A1A1', (sA**2 + cA**2, 1), (sB**2 + cB**2, 1)).slip((-cA, sB), 'A is in the second quadrant, where cosine is negative.')
        A.note('Find the size with Pythagoras, then choose the sign from the quadrant.')
        fn = r.choice(['sin+', 'cos+', 'sin-', 'cos-'])
        sg = 1 if fn[3] == '+' else -1
        op, no = ('+', '-') if sg > 0 else ('-', '+')
        if fn[:3] == 'sin':
            v = sA*cB + sg*cA*sB
            f1, bad = rf'\sin A\cos B{op}\cos A\sin B', sA*cB - sg*cA*sB
        else:
            v = cA*cB - sg*sA*sB
            f1, bad = rf'\cos A\cos B{no}\sin A\sin B', cA*cB + sg*sA*sB
        v, bad = sp.simplify(v), sp.simplify(bad)
        need(v != 0)
        par = lambda e: rf'\left({tx(e)}\right)' if sp.sympify(e).could_extract_minus_sign() else rf'\left({tx(e)}\right)'
        sub = {'sin': rf'{par(sA)}{par(cB)}{op}{par(cA)}{par(sB)}', 'cos': rf'{par(cA)}{par(cB)}{no}{par(sA)}{par(sB)}'}[fn[:3]]
        B = q.part(rf'<p>Hence find the exact value of $\{fn[:3]}(A{fn[3]}B)$.</p>', 3).ans('value', v)
        B.step(f'attempt to use a compound angle identity: ${f1}$', 'M1').step(f'$={sub}$', '(A1)').step(f'$={tx(v)}$', 'A1').slip(bad, 'Check the sign in the middle of the identity.')
        B.note('The identities are in the formula booklet. In the cosine formulas the sign in the middle changes.')
        w = sp.simplify(2*sA*cA)
        C = q.part(f'<p>Find the exact value of $\\sin {S("2")}A$.</p>', 2).ans('value', w).step(rf'$2\sin A\cos A=2{par(sA)}{par(cA)}$', '(M1)').step(f'$={tx(w)}$', 'A1').slip(-w, 'cos A is negative here, so sin 2A is negative too.').slip(2*sA, 'sin 2A is not 2 sin A. Use the double angle identity.')
        C.note('Double angle: sin 2A = 2 sin A cos A.')
    elif route == 'symmetry':
        base = r.choice(['sin', 'cos', 'tan'])
        quad = r.choice([1, 2] if base != 'tan' else [1, 3])
        rng = {1: rf'{S("0")}<\theta<\frac{{\pi}}{{{S("2")}}}', 2: rf'\frac{{\pi}}{{{S("2")}}}<\theta<\pi', 3: rf'\pi<\theta<\frac{{{S("3")}\pi}}{{{S("2")}}}'}[quad]
        rr = sp.sqrt(1 - p_**2)
        if base == 'sin':
            s, c = p_, rr*(1 if quad == 1 else -1)
        elif base == 'cos':
            c, s = p_, rr
        else:
            m = 1/sp.sqrt(1 + p_**2)
            c = m*(1 if quad == 1 else -1)
            s = p_*c
        q.stem = f'<p>Let $\\{base}\\theta=p$, where ${rng}$.</p>'
        T = [(r'\sin(\pi+\theta)', -s, 'sin(π + θ) = −sin θ'), (r'\cos(\pi-\theta)', -c, 'cos(π − θ) = −cos θ'), (rf'\sin\left(\frac{{\pi}}{{{S("2")}}}-\theta\right)', c, 'sin(π/2 − θ) = cos θ'),
             (rf'\cos\left(\frac{{\pi}}{{{S("2")}}}-\theta\right)', s, 'cos(π/2 − θ) = sin θ'), (r'\tan(\pi-\theta)', -s/c, 'tan(π − θ) = −tan θ'), (rf'\sin {S("2")}\theta', 2*s*c, 'sin 2θ = 2 sin θ cos θ'),
             (rf'\cos {S("2")}\theta', c*c - s*s, 'cos 2θ = cos²θ − sin²θ'), (r'\sec\theta', 1/c, 'sec θ = 1/cos θ'), (r'\operatorname{cosec}\theta', 1/s, 'cosec θ = 1/sin θ'), (r'\cot(\pi+\theta)', c/s, 'cot(π + θ) = cot θ')]
        easy = r.sample([T[0], T[1], T[2], T[3], T[4], T[9]], 2)
        hard = r.choice([T[5], T[6]])
        rec = r.choice([T[7], T[8]])
        for (tex, val, why), mk in zip([*easy, rec, hard], (2, 2, 1, 3)):
            val = sp.simplify(val)
            need(val != p_ or mk < 3)
            clean = tex.replace('⟦!¦', '').replace('⟧', '')
            if val in (p_, -p_, 1/p_) and mk == 2:
                mk = 1
            P = q.part(f'<p>Find ${tex}$ in terms of $p$.</p>', mk).ans('expr', val)
            st = why.split(' = ')[1]
            if mk == 1:
                P.step(f'${tx(val)}$', 'A1')
            elif mk == 2:
                P.step('attempt to use symmetry of the unit circle and to find the missing ratio', '(M1)').step(f'${clean}={tx(val)}$', 'A1')
            else:
                P.step('attempt to use a double angle identity', 'M1').step(rf'$\sin\theta={tx(sp.simplify(s))}$ and $\cos\theta={tx(sp.simplify(c))}$', 'A1', (sp.simplify(s**2 + c**2), 1)).step(f'${clean}={tx(val)}$', 'A1')
            P.slip(-val, 'The size is right but the sign is not. Check the quadrant.').note(f'Use {why}. Then find any missing ratio with Pythagoras and take its sign from the quadrant of θ.')
        need(4 <= q.marks <= 9)
    elif route == 'inverse':
        a, b = r.int(2, 6), r.int(2, 9)
        m, n = R(1, a), R(1, b) if r.random() < .6 else R(r.int(2, 5), r.int(3, 9))
        T = sp.simplify((m + n)/(1 - m*n))
        target = {sp.Integer(1): pi/4, sp.sqrt(3): pi/3}
        big = r.random() < .5
        m = R(r.int(1, 7), r.int(2, 9)) if not big else R(r.int(2, 9), r.int(1, 4))
        n = (1 - m)/(1 + m) if not big else (m + 1)/(m - 1) if m != 1 else 0
        need(m != n and 0 < n < 9 and m > 0 and max(m.q, n.q, m.p, n.p) <= 15 and m != 1)
        T, ang = (sp.Integer(1), pi/4) if not big else (sp.Integer(-1), 3*pi/4)
        need((m + n)/(1 - m*n) == T)
        A = q.part(rf'<p>Show that $\tan\left(\arctan {par_(q.g("m", m), m)}+\arctan {par_(q.g("n", n), n)}\right)={q.g("T", T)}$.</p>', 2).proof()
        A.step(rf'attempt to use $\tan(A+B)=\frac{{\tan A+\tan B}}{{1-\tan A\tan B}}$', 'M1').step(rf'$\frac{{{tx(m)}+{tx(n)}}}{{1-\left({tx(m)}\right)\left({tx(n)}\right)}}=\frac{{{tx(m+n)}}}{{{tx(1-m*n)}}}$', 'A1', ((m+n)/(1-m*n), T)).step(f'$={T}$', 'AG').note('Let A and B be the two angles, so their tangents are the numbers inside. Then use the compound angle formula.')
        B = q.part(rf'<p>Hence find the exact value of $\arctan {par_(q.g("m", m), m)}+\arctan {par_(q.g("n", n), n)}$.</p>', 2).ans('value', ang)
        B.step(r'both angles are between $0$ and $\frac{\pi}{2}$, so their sum is between $0$ and $\pi$', 'R1').step(f'${tx(ang)}$', 'A1')
        if big:
            B.slip(-pi/4, 'Both angles are positive, so their sum cannot be negative. Add π.')
        B.note('The tangent alone does not fix the angle. Say which interval the sum lies in, then choose.')
        k = r.int(2, 6)
        D = (k+1)**2 + 4*k
        s = (-(k+1) + sp.sqrt(D))/(2*k)
        C = q.part(rf'<p>Solve the equation $\arctan x+\arctan\left({q.g("k", k)}x\right)=\frac{{\pi}}{{{S("4")}}}$.</p>', 4).ans('value', s, 'x=' + tx(s))
        C.step(rf'$\frac{{x+{k}x}}{{1-{k}x^2}}=1$', 'M1').step(f'${k}x^2+{k+1}x-1=0$', 'A1').step(rf'$x=\frac{{-{k+1}\pm\sqrt{{{D}}}}}{{{2*k}}}$', 'A1').step(f'$x={tx(s)}$, rejecting the negative solution, since the sum must be positive', 'A1')
        C.slip((-(k+1) - sp.sqrt(D))/(2*k), 'This value is negative, which makes both angles negative. Their sum could not be π/4.').note('Take the tangent of both sides. That can create an extra solution, so check each one in the original equation.')
    else:
        a, d = r.nz(-5, 5), r.nz(-4, 6)
        b = r.choice([R(1, 2), 1, 2, 3, 4])
        fnm = r.choice(['sin', 'cos'])
        a = abs(a)
        need(a > 1)
        per = 2*pi/b
        f = a*sp.Function(fnm)(b*x) + d
        g = a*(sp.sin if fnm == 'sin' else sp.cos)(b*x) + d
        fl = sp.lambdify(x, g)
        W = float(per)
        ax = Axes(-.06*W, 1.12*W, min(0, d-a) - .18*(a+abs(d)), max(0, d+a) + .22*(a+abs(d)), w=350, h=230)
        ax.plot(fl, 0, W)
        xm = (per/4, 3*per/4) if fnm == 'sin' else (per/2, per)
        ax.xtick(W, tx(per).replace(r'\pi', 'π').replace(r'\frac{', '').replace('}{', '/').replace('}', '').replace(' ', ''))
        x_hi, x_lo = (per/4, 3*per/4) if fnm == 'sin' else (sp.Integer(0), per/2)
        ax.dot(float(x_hi), d+a, f'({_plain(x_hi)}, {d+a})', dx=8, dy=-6).dot(float(x_lo), d-a, f'({_plain(x_lo)}, {d-a})', dx=8, dy=15)
        q.stem = (f'<p>The graph of $f(x)=a\\{fnm}(bx)+d$ is shown for one complete period, where $a,\\,b>{S("0")}$. The graph has a maximum point at $\\left({q.g("xh", x_hi)},\\,{q.g("yh", d+a)}\\right)$ and a minimum point at $\\left({q.g("xl", x_lo)},\\,{q.g("yl", d-a)}\\right)$.</p>{{FIG}}')
        q.figure = ax.svg()
        q.fn = fnm
        A = q.part('<p>Find the value of $a$, the value of $b$ and the value of $d$.</p>', 4)
        at = f'a={a},\\;b={tx(sp.sympify(b))},\\;d={d}'
        A.ans('tuple', (sp.Integer(a), sp.sympify(b), sp.Integer(d)), at, names=('a', 'b', 'd')).step(rf'$a=\frac{{{d+a}-{f"({d-a})" if d-a < 0 else d-a}}}{{2}}={a}$', 'A1').step(rf'$d=\frac{{{d+a}{signed(d-a) if d-a else "+0"}}}{{2}}={d}$', 'A1').step(f'period is $2\\left({tx(x_lo)}-{tx(x_hi)}\\right)={tx(per)}$', '(M1)').step(f'$b=\\frac{{2\\pi}}{{{tx(per)}}}={tx(sp.sympify(b))}$: ${at}$', 'A1')
        A.note('Half the height difference gives a, the middle gives d, and b = 2π ÷ period. From a maximum to a minimum is half a period.')
        half = r.choice([R(1, 2), -R(1, 2)])
        val = d + a*half
        ang = {('sin', R(1, 2)): (pi/6, 5*pi/6), ('sin', -R(1, 2)): (7*pi/6, 11*pi/6), ('cos', R(1, 2)): (pi/3, 5*pi/3), ('cos', -R(1, 2)): (2*pi/3, 4*pi/3)}[(fnm, half)]
        sol = [v/b for v in ang]
        st = ',\\;'.join('x=' + tx(v) for v in sol)
        B = q.part(f'<p>Solve the equation $f(x)={q.g("y0", val)}$ for ${S("0")}\\leq x\\leq {q.g("per", per)}$.</p>', 4).ans('set', sol, st)
        bx = 'x' if b == 1 else tx(b*x)
        B.step(rf'$\{fnm}\left({bx}\right)={tx(half)}$', 'M1').step(rf'${bx}={tx(ang[0])}$ or ${bx}={tx(ang[1])}$', 'A1').step(f'${st}$', 'A1A1', (g.subs(x, sol[0]), val), (g.subs(x, sol[1]), val)).slip([sol[0]], 'There is a second solution in the interval. Look at the graph.').note('Isolate the sine or cosine first. Find both angles in one full turn, then divide by b.')


def par_(printed, v):
    return printed if sp.sympify(v).q == 1 else rf'\left({printed}\right)'


def _plain(v):
    v = sp.sympify(v)
    if v == 0:
        return '0'
    c = v/sp.pi
    return ('' if c.p == 1 else str(c.p)) + 'π' + ('' if c.q == 1 else f'/{c.q}')


@family('vec.basics', 'Vectors and geometry', {'parallelogram': ['AHL3.12', 'AHL3.13', 'AHL3.16'], 'ratio': ['AHL3.12'], 'parameter': ['AHL3.13', 'AHL3.12']}, (1,), 'A', {'parallelogram': 3, 'ratio': 4, 'parameter': 3}, points='ABCDOMNPX')
def vec_basics(q, r, route):
    pt = lambda v: '(' + r',\,'.join(tx(sp.sympify(c)) for c in v) + ')'
    dot = lambda u, v: sum(a*b for a, b in zip(u, v))
    if route == 'parallelogram':
        A_, B_, C_ = [[r.int(-4, 6) for _ in 'xyz'] for _ in 'abc']
        u, v = [a-b for a, b in zip(A_, B_)], [c-b for c, b in zip(C_, B_)]
        cr = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]
        need(sum(c == 0 for c in cr) <= 1 and dot(u, v) != 0)
        ar = sp.sqrt(dot(cr, cr))
        rest = ar.as_coeff_Mul()[1]
        need((rest**2) <= 60 and max(map(abs, cr)) <= 30 and dot(u, u) < 60 and dot(v, v) < 60)
        D_ = [a+c-b for a, b, c in zip(A_, B_, C_)]
        q.stem = '<p>$ABCD$ is a parallelogram, where ' + ', '.join(f'${n}\\left({q.g(n.lower()+"1", w[0])},\\,{q.g(n.lower()+"2", w[1])},\\,{q.g(n.lower()+"3", w[2])}\\right)$' for n, w in (('A', A_), ('B', B_))) + f' and $C\\left({q.g("c1", C_[0])},\\,{q.g("c2", C_[1])},\\,{q.g("c3", C_[2])}\\right)$.</p>'
        P = q.part('<p>Find the coordinates of $D$.</p>', 2).ans('tuple', tuple(map(sp.Integer, D_)), pt(D_))
        P.step(r'recognises that $\overrightarrow{AD}=\overrightarrow{BC}$', '(M1)').step(f'${pt(D_)}$', 'A1').slip(tuple(sp.Integer(a+b-c) for a, b, c in zip(A_, B_, C_)), 'The vertices are named in order round the shape, so D is opposite B.').note('Go round in order: AD must equal BC. A quick sketch prevents choosing the wrong fourth point.')
        cs = dot(u, v)/sp.sqrt(dot(u, u)*dot(v, v))
        Q = q.part(f'<p>Find the exact value of $\\cos{hat("ABC")}$.</p>', 3).ans('value', sp.simplify(cs))
        Q.step(rf'$\overrightarrow{{BA}}={tx(tuple(u))}$ and $\overrightarrow{{BC}}={tx(tuple(v))}$', 'A1').step(rf'attempt to use the scalar product: $\overrightarrow{{BA}}\cdot\overrightarrow{{BC}}={dot(u, v)}$', 'M1', (dot(u, v), dot(u, v))).step(rf'$\frac{{{dot(u, v)}}}{{\sqrt{{{dot(u, u)}}}\sqrt{{{dot(v, v)}}}}}={tx(sp.simplify(cs))}$', 'A1').slip(-sp.simplify(cs), 'Both vectors must start at B. You reversed one of them.')
        Q.note('The angle at B is between BA and BC, two vectors that both start at B.')
        W = q.part('<p>Find the exact area of $ABCD$.</p>', 3).ans('value', ar)
        W.step(rf'attempt to find $\overrightarrow{{BA}}\times\overrightarrow{{BC}}$', 'M1').step(f'${tx(tuple(cr))}$', 'A1').step(rf'area $=\sqrt{{{dot(cr, cr)}}}={tx(ar)}$' if tx(ar) != rf'\sqrt{{{dot(cr, cr)}}}' else f'area $={tx(ar)}$', 'A1').slip(ar/2, 'That is the area of triangle ABC. The parallelogram is twice as large.').note('The size of the vector product is the area of the parallelogram. No ½ is needed.')
    elif route == 'ratio':
        a, b = sp.symbols('a b')
        va, vb = r'\boldsymbol{a}', r'\boldsymbol{b}'
        m, (m1, n) = r.int(1, 4), r.choice([(1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (3, 1), (2, 3), (3, 2), (4, 1)])
        P_ = R(1, m+1)*a if r.random() < .5 else R(m, m+1)*a
        pr = (1, m) if P_ == R(1, m+1)*a else (m, 1)
        lam = R(m1, n+m1)
        M_ = sp.expand(a + lam*(b-a))
        s_, t_ = sp.symbols('s t')
        sol = sp.solve([sp.expand(s_*M_ - b - t_*(P_-b)).coeff(a), sp.expand(s_*M_ - b - t_*(P_-b)).coeff(b)], [s_, t_])
        s0 = sol[s_]
        need(pr != (1, 1) or n != m1)
        need(s0.q <= 15)
        vt = lambda e: lin([(sp.expand(e).coeff(a), va), (sp.expand(e).coeff(b), vb)])
        q.stem = (f'<p>In triangle $OAB$, $\\overrightarrow{{OA}}={va}$ and $\\overrightarrow{{OB}}={vb}$. The point $P$ lies on $[OA]$ such that $OP:PA={q.g("p1", pr[0])}:{q.g("p2", pr[1])}$, and the point $M$ lies on $[AB]$ such that $AM:MB={q.g("m1", m1)}:{q.g("m2", n)}$.</p>')
        A0, B0 = (0, 0), None
        O2, A2, B2 = (0, 0), (4.4, .3), (1.5, 3.3)
        mix = lambda e: (float(e.coeff(a))*A2[0] + float(e.coeff(b))*B2[0], float(e.coeff(a))*A2[1] + float(e.coeff(b))*B2[1])
        F = Plane(290, 220).seg(O2, A2).seg(A2, B2).seg(B2, O2).seg(O2, mix(M_)).seg(B2, mix(sp.expand(P_)))
        F.text(O2, 'O', -10, 6).text(A2, 'A', 11, 5).text(B2, 'B', 0, -12).text(mix(M_), 'M', 12, -6).text(mix(sp.expand(P_)), 'P', 0, 13).text(mix(sp.expand(s0*M_)), 'X', 13, 2)
        q.figure = F.svg()
        q.stem += '{FIG}'
        e1, e2 = M_, sp.expand(P_ - b)
        A = q.part(f'<p>Find $\\overrightarrow{{OM}}$ in terms of ${va}$ and ${vb}$.</p>', 2).ans('expr', e1, vt(e1)).step(rf'$\overrightarrow{{OA}}+{tx(lam)}\overrightarrow{{AB}}$', '(M1)').step(f'$={vt(e1)}$', 'A1').slip(sp.expand(b + lam*(a-b)), 'You measured from B. The ratio AM : MB starts at A.').note('Travel along known vectors: O to A, then part of A to B. AB = b − a.')
        B = q.part(f'<p>Find $\\overrightarrow{{BP}}$ in terms of ${va}$ and ${vb}$.</p>', 1).ans('expr', e2, vt(e2)).step(f'${vt(e2)}$', 'A1').slip(-e2, 'That is PB. The direction matters.').note('BP = OP − OB.')
        C = q.part('<p>The line segments $[OM]$ and $[BP]$ intersect at $X$. Given that $\\overrightarrow{OX}=k\\overrightarrow{OM}$, find the value of $k$.</p>', 5).ans('value', s0, f'k={tx(s0)}')
        C.step(rf'$\overrightarrow{{OX}}=k\left({vt(e1)}\right)$', 'A1').step(rf'$\overrightarrow{{OX}}={vb}+\mu\left({vt(e2)}\right)$', 'M1').step('attempt to compare the coefficients of the two vectors', 'M1')
        C.step(rf'${tx(e1.coeff(a))}k={tx(e2.coeff(a))}\mu$ and ${tx(e1.coeff(b))}k=1-\mu$', 'A1', (e1.coeff(a)*s0, e2.coeff(a)*sol[t_]), (e1.coeff(b)*s0, 1 - sol[t_])).step(f'$k={tx(s0)}$', 'A1')
        C.note('Write OX in two ways, once along each line. Since a and b are not parallel, their coefficients must match.')
    else:
        u = [r.int(-5, 6) for _ in range(3)]
        v = [r.int(-5, 6) for _ in range(3)]
        i = r.int(0, 2)
        need(v[i] != 0 and u[i] != 0 and all(u) and all(v))
        rest = sum(u[j]*v[j] for j in range(3) if j != i)
        k0 = R(-rest, v[i])
        need(k0.q <= 3 and k0 != 0 and abs(k0) < 15)
        ent = [r'k' if j == i else q.g(f'u{j}', u[j]) for j in range(3)]
        q.stem = rf'<p>Consider the vectors $\boldsymbol{{a}}=\begin{{pmatrix}}{ent[0]}\\{ent[1]}\\{ent[2]}\end{{pmatrix}}$ and $\boldsymbol{{b}}={q.g("v", tuple(map(sp.Integer, v)))}$, where $k\in\mathbb{{R}}$.</p>'
        A = q.part(r'<p>Find the value of $k$ for which $\boldsymbol{a}$ and $\boldsymbol{b}$ are perpendicular.</p>', 2).ans('value', k0, f'k={tx(k0)}')
        A.step(rf'${lin([(v[i], "k"), (rest, "")])}=0$', 'M1').step(f'$k={tx(k0)}$', 'A1').slip(-k0, 'Check the sign when you rearrange.').note('Perpendicular vectors have a scalar product of zero.')
        N2 = sum(u[j]**2 for j in range(3) if j != i)
        w = r.int(1, 9)
        L2 = N2 + w*w
        lt = tx(sp.sqrt(L2))
        ptex = rf'\sqrt{{{q.g("L2", L2)}}}'
        B = q.part(rf'<p>Find the possible values of $k$ for which $|\boldsymbol{{a}}|={ptex}$.</p>', 3).ans('set', [sp.Integer(-w), sp.Integer(w)], f'k={-w},\\;k={w}').step(f'$k^2+{N2}={L2}$', 'M1A1').step(f'$k={-w},\\;k={w}$', 'A1').slip([sp.Integer(w)], 'k² = c has two solutions.').note('Square both sides: the sum of the squares of the components equals the square of the length.')
        n2 = dot(v, v)
        c = sp.sqrt(n2)
        need(not c.is_integer or c > 1)
        un = tuple(sp.radsimp(sp.Integer(e)/c) for e in v)
        m = r.int(2, 9)
        neg = r.random() < .5
        sc = m*(-1 if neg else 1)
        ans = tuple(sp.radsimp(sc*sp.Integer(e)/c) for e in v)
        C = q.part(rf'<p>Find the vector of magnitude ${q.g("m", m)}$ that has {"the opposite direction to" if neg else "the same direction as"} $\boldsymbol{{b}}$.</p>', 3)
        tt = rf'{fr(m, tx(c))}'
        C.ans('tuple', ans, tx(ans)).step(rf'$|\boldsymbol{{b}}|=\sqrt{{{n2}}}$' + (f'$={tx(c)}$' if c.is_integer else ''), 'A1', (c**2, n2)).step(f'multiplies $\\boldsymbol{{b}}$ by ${"-" if neg else ""}{tt}$', '(M1)').step(f'${tx(ans)}$', 'A1').slip(tuple(sc*sp.Integer(e) for e in v), 'Divide by the length of b first, so that you start from a unit vector.')
        C.note('Divide by the length to get a unit vector, then multiply by the magnitude you want. Opposite direction means a negative multiple.')
