import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root, thousands
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .d_geometry import hat
from .e_statistics import R, LT, GT, F_, dec, back, fr

x, t, n, th = sp.symbols('x t n theta')
rad, deg = mp.radians, mp.degrees
dg = r'^\circ'
T3 = lambda v: thousands(str(v))
b3 = lambda v: str(v).zfill(3)


def money(v, unit=False):
    s = f'{float(mp.nint(mp.mpf(v)*100)/100):.2f}'
    a, b = s.split('.')
    s = thousands(a) + '.' + b
    return f'{s}\\;\\;({dots(v, 9)})' if unit else s


cents = lambda v: mp.nint(mp.mpf(v)*100)/100


@family('geom.circle_study', 'Circles, sectors and arcs',
        {'two_circles': ['SL3.4', 'SL3.2', 'SL2.10'], 'cone': ['SL3.4', 'SL3.1', 'SL5.8', 'SL2.10'], 'belt': ['SL3.4', 'SL3.2', 'SL3.3', 'SL2.10']},
        (2,), 'B', {'two_circles': 3, 'cone': 4, 'belt': 4}, points='ABPQ')
def circle_study(q, r, route):
    if route == 'two_circles':
        a, b, d = r.int(6, 20), r.int(5, 18), r.int(8, 30)
        need(b < a < d and d < a + b - 1 and d*d + b*b > a*a*1.15)
        al, be = mp.acos(mp.mpf(a*a+d*d-b*b)/(2*a*d)), mp.acos(mp.mpf(b*b+d*d-a*a)/(2*b*d))
        need(al > .35 and be > .35)
        what, does, one = r.choice([('Two garden sprinklers are', 'waters the ground inside a circle', 'sprinkler'), ('Two loudspeakers are', 'can be heard inside a circle', 'loudspeaker'), ('Two street lamps are', 'lights the ground inside a circle', 'lamp')])
        pic = Plane(330, 220)
        A, B = (0, 0), (d, 0)
        X, Y = a*math.cos(al), a*math.sin(al)
        pic.circle(A, a).circle(B, b).seg(A, B).seg(A, (X, Y)).seg(B, (X, Y)).seg((X, Y), (X, -Y), True)
        pic.region(A, a, -float(al), float(al)).region(B, b, math.pi-float(be), math.pi+float(be))
        pic.text(A, 'A', -9, 2).text(B, 'B', 10, 2).text((X, Y), 'P', 2, -13).text((X, -Y), 'Q', 2, 13).dot(A).dot(B)
        q.figure = pic.svg()
        q.stem = (f'<p>{what} at the points $A$ and $B$ on horizontal ground, where $AB={q.g("d", d)}$ m. The {one} at $A$ {does} with centre $A$ and radius ${q.g("a", a)}$ m. The {one} at $B$ {does} with centre $B$ and radius ${q.g("b", b)}$ m.</p>'
                  f'<p>The two circles meet at the points $P$ and $Q$, as shown in the diagram. The region that is inside both circles is shaded.</p>{{FIG}}')
        P = q.part(f'<p>Find ${hat("PAB")}$, in radians.</p>', 3).ans('value', al, sf=True)
        P.step('attempt to use the cosine rule', 'M1').step(rf'$\cos {hat("PAB")}=\frac{{{a}^2+{d}^2-{b}^2}}{{2\times {a}\times {d}}}$', '(A1)', (R(a*a+d*d-b*b, 2*a*d), mp.cos(al))).step(f'${hat("PAB")}={approx(al)}$', 'A1').slip(deg(al), 'Your calculator is in degrees. The question asks for radians.')
        P.note('You know all three sides of triangle PAB, so use the cosine rule for an angle. Check the angle unit first.', 'Settings → Angle measure → Radians.')
        P = q.part(f'<p>Find ${hat("PBA")}$, in radians.</p>', 2).ans('value', be, sf=True, band=mp.asin(a*mp.sin(back(al))/b))
        P.step('attempt to use the cosine rule or the sine rule', 'M1').step(f'${hat("PBA")}={approx(be)}$', 'A1').note('The cosine rule is safer than the sine rule here, because it cannot give the wrong one of two angles.')
        pq = 2*a*mp.sin(al)
        P = q.part('<p>Find the length of $[PQ]$.</p>', 2).ans('value', pq, sf=True, band=2*a*mp.sin(back(al))).step(rf'$2\times {a}\sin\left({dots(al)}\right)$', '(M1)').step(f'$={approx(pq)}$ (m)', 'A1').slip(pq/2, 'That is only half of the chord.').note('The line of centres cuts the common chord in half at a right angle.')
        s1, s2 = a*a*(al - mp.sin(2*al)/2), b*b*(be - mp.sin(2*be)/2)
        ar = s1 + s2
        P = q.part('<p>Find the area of the shaded region.</p>', 5).ans('value', ar, sf=True, band=a*a*(back(al) - mp.sin(2*back(al))/2) + b*b*(back(be) - mp.sin(2*back(be))/2))
        P.step(r'attempt to use the area of a segment, $\frac{1}{2}r^2\left(\theta-\sin\theta\right)$', 'M1').step(rf'angles at the centres: ${dots(2*al)}$ and ${dots(2*be)}$', '(A1)').step(rf'segment of the circle with centre $A$: ${dots(s1)}$', 'A1').step(rf'segment of the circle with centre $B$: ${dots(s2)}$', 'A1').step(f'area $={approx(ar)}\\;(\\text{{m}}^2)$', 'A1')
        P.slip(a*a*al + b*b*be, 'You added the two sectors. Subtract the triangles so that you count only the segments.').note('The shaded region is two segments, one from each circle. Each segment is a sector minus a triangle, and the angle at the centre is double the angle you found.')
        pe = 2*a*al + 2*b*be
        P = q.part('<p>Find the perimeter of the shaded region.</p>', 2).ans('value', pe, sf=True, band=2*a*back(al) + 2*b*back(be)).step(rf'${a}\times {dots(2*al)}+{b}\times {dots(2*be)}$', 'M1', (a*2*al + b*2*be, pe)).step(f'$={approx(pe)}$ (m)', 'A1').note('Both edges of the region are arcs. Use arc length = rθ with the full angle at each centre.')
        pc = 100*(1 - ar/(mp.pi*b*b))
        P = q.part(f'<p>Find the percentage of the area of the circle with centre $B$ that is not shaded.</p>', 2).ans('value', pc, sf3(pc) + r'\%', sf=True, band=100*(1 - back(ar)/(mp.pi*b*b)))
        P.step(rf'$\frac{{\pi\times {b}^2-{dots(ar)}}}{{\pi\times {b}^2}}\times 100$', 'M1', ((mp.pi*b*b-ar)/(mp.pi*b*b)*100, pc)).step(f'$={approx(pc)}$, so ${sf3(pc)}\\%$', 'A1').slip(100-pc, 'That is the percentage that is shaded.').note('Divide by the area of the smaller circle, because the question asks about that circle.')
    elif route == 'cone':
        L = r.int(8, 40)
        q.stem = (f'<p>A sector with angle $\\theta$ radians is cut from a circular piece of paper of radius ${q.g("L", L)}$ cm, where ${S("0")}<\\theta<{S("2")}\\pi$. The two straight edges of this sector are joined, without overlapping, to make the curved surface of a cone with base radius $r$ cm.</p>{{FIG}}')
        pic = Plane(240, 190)
        a0, a1 = math.radians(-35), math.radians(215)
        pic.arc((0, 0), 1, a0, a1).seg((0, 0), (math.cos(a0), math.sin(a0))).seg((0, 0), (math.cos(a1), math.sin(a1))).arc((0, 0), .17, a0, a1, 1).text((0, .3), 'θ', 0, 0, True)
        pic.mid((0, 0), (math.cos(a0), math.sin(a0)), f'{L} cm', 14)
        q.figure = pic.svg()
        rr = L*th/(2*sp.pi)
        P = q.part(rf'<p>Show that $r={q.g("r", rr, fr(cf_(R(L, 2)) + chr(92) + "theta", chr(92) + "pi") if L % 2 == 0 else fr(f"{L}" + chr(92) + "theta", "2" + chr(92) + "pi"))}$.</p>', 2).proof()
        P.step('the arc of the sector becomes the circumference of the base', 'M1').step(rf'${L}\theta=2\pi r$', 'A1').step(rf'$r={fr(cf_(R(L, 2)) + chr(92) + "theta", chr(92) + "pi") if L % 2 == 0 else fr(f"{L}" + chr(92) + "theta", "2" + chr(92) + "pi")}$', 'AG').note('Ask what each part of the sector becomes on the cone. The arc is the edge of the base and the radius is the slant height.')
        k = R(L**3, 24)
        V = k*th**2*sp.sqrt(4*sp.pi**2 - th**2)/sp.pi**2
        kt = rf'\frac{{{cf_(k.p)}\theta^2}}{{{cf_(k.q)}\pi^2}}\sqrt{{4\pi^2-\theta^2}}'
        P = q.part(rf'<p>Show that the volume, $V$ cm$^{S("3")}$, of the cone is given by $V={q.g("V", V, kt)}$.</p>', 4).proof()
        P.step(rf'attempt to use Pythagoras’ theorem: $h^2={L}^2-r^2$', 'M1').step(rf'$h=\frac{{{L}}}{{2\pi}}\sqrt{{4\pi^2-\theta^2}}$', 'A1', (sp.simplify((L/(2*sp.pi))**2*(4*sp.pi**2-th**2) - (L**2 - rr**2)), 0)).step(rf'$V=\frac{{1}}{{3}}\pi\left(\frac{{{L}\theta}}{{2\pi}}\right)^2\times\frac{{{L}}}{{2\pi}}\sqrt{{4\pi^2-\theta^2}}$', 'M1A1', (sp.pi/3*rr**2*L/(2*sp.pi)*sp.sqrt(4*sp.pi**2-th**2), V)).step(rf'$V={kt}$', 'AG')
        P.note('The slant height is the radius of the paper. Find the vertical height with Pythagoras, then use the volume formula for a cone.')
        vf = lambda s: F_(k)*s*s*mp.sqrt(4*mp.pi**2 - s*s)/mp.pi**2
        tm = 2*mp.pi*mp.sqrt(mp.mpf(2)/3)
        vm = vf(tm)
        P = q.part(r'<p>Find the value of $\theta$ for which $V$ is a maximum, and the maximum volume.</p>', 4).ans('value', tm, rf'\theta={sf3(tm)}', sf=True, names=('θ',)).ans('value', vm, sf=True, names=('maximum volume',))
        P.step(r'attempt to find the maximum point of the graph of $V$, or to solve $\frac{\mathrm{d}V}{\mathrm{d}\theta}=0$', '(M1)').step(rf'$\theta={approx(tm)}$', 'A2').step(rf'maximum volume $={approx(vm)}\;(\text{{cm}}^3)$', 'A1').note('This is a calculator paper, so graph V and read off the maximum. Give both coordinates.', 'Grapher → Calculate → Maximum, with the window from 0 to 2π.')
        sl = deg(mp.acos(mp.sqrt(mp.mpf(2)/3)))
        P = q.part(r'<p>For the cone of maximum volume, find the angle between the sloping side and the base, in degrees.</p>', 3).ans('value', sl, sf3(sl) + dg, sf=True, band=deg(mp.acos(back(tm)/(2*mp.pi))))
        P.step(rf'$r={dots(L*tm/(2*mp.pi))}$', '(A1)', (L*tm/(2*mp.pi), L*mp.sqrt(mp.mpf(2)/3))).step(rf'attempt to use trigonometry with the slant height: $\cos\alpha=\frac{{{dots(L*tm/(2*mp.pi))}}}{{{L}}}$', 'M1').step(rf'angle $={approx(sl, dg)}$', 'A1').slip(90-sl, 'That is the angle with the vertical axis of the cone.').note('Draw the vertical cross-section: a right-angled triangle with the radius, the height and the slant height.')
        v0 = int(round(float(vm)*r.uniform(.45, .9), -1 if vm < 1000 else -2))
        t1, t2 = root(lambda s: vf(s)-v0, mp.mpf('.01'), tm), root(lambda s: vf(s)-v0, tm, 2*mp.pi - mp.mpf('.0001'))
        need(.3*vm < v0 < .96*vm)
        P = q.part(rf'<p>Find the values of $\theta$ for which the volume of the cone is ${q.g("v0", v0, T3(v0))}$ cm$^{S("3")}$.</p>', 3).ans('set', [t1, t2], rf'\theta={sf3(t1)},\;\theta={sf3(t2)}', sf=True)
        P.step(rf'attempt to solve $V={T3(v0)}$', 'M1').step(rf'$\theta={sf3(t1)},\;\theta={sf3(t2)}$ &nbsp; $({dots(t1)},\;{dots(t2)})$', 'A1A1', (vf(t1), v0), (vf(t2), v0)).note('A horizontal line below the maximum meets the graph twice. Look on both sides of the maximum.', 'Grapher: draw the horizontal line and use Intersection.')
        H = L/mp.sqrt(3)
        fq = r.choice([(R(1, 2), 'half'), (R(1, 4), 'one quarter'), (R(3, 4), 'three quarters'), (R(1, 3), 'one third')])
        dp = H*mp.cbrt(F_(fq[0]))
        P = q.part(f'<p>The cone of maximum volume is held with its vertex at the bottom and its axis vertical. Water is poured in until it occupies {fq[1]} of the volume of the cone. Find the depth of the water.</p>', 3).ans('value', dp, sf=True)
        P.step(rf'height of the cone $={dots(H)}$', '(A1)', (H**2 + L*L*mp.mpf(2)/3, L*L)).step(rf'uses similar cones: $\left(\frac{{d}}{{{dots(H)}}}\right)^3={tx(fq[0])}$', 'M1', ((dp/H)**3, fq[0])).step(f'depth $={approx(dp)}$ (cm)', 'A1').slip(H*F_(fq[0]), 'Volume is not proportional to depth. For similar solids, use the cube of the ratio.').note('The water forms a smaller cone similar to the whole one. The ratio of volumes is the cube of the ratio of lengths.')
    else:
        a, b = r.int(10, 32), r.int(5, 20)
        d = r.int(30, 95)
        need(b + 3 <= a and d > a + b + 6)
        l = mp.sqrt(d*d - (a-b)**2)
        tA = mp.acos(mp.mpf(a-b)/d)
        pic = Plane(330, 200)
        A, B = (0, 0), (d, 0)
        f_ = float(tA)
        pA, pB = (a*math.cos(f_), a*math.sin(f_)), (d + b*math.cos(f_), b*math.sin(f_))
        mir = lambda v: (v[0], -v[1])
        pic.circle(A, a).circle(B, b).seg(pA, pB).seg(mir(pA), mir(pB)).seg(A, B, True).seg(A, pA, True).seg(B, pB, True)
        pic.text(A, 'A', -9, 2).text(B, 'B', 9, 3).text(pA, 'P', 3, -12).text(pB, 'Q', 5, -11).dot(A).dot(B)
        q.figure = pic.svg()
        q.stem = (f'<p>A belt passes tightly around two wheels, as shown in the diagram. The larger wheel has centre $A$ and radius ${q.g("a", a)}$ cm. The smaller wheel has centre $B$ and radius ${q.g("b", b)}$ cm. The distance $AB$ is ${q.g("d", d)}$ cm.</p>'
                  f'<p>The upper straight section of the belt touches the larger wheel at $P$ and the smaller wheel at $Q$.</p>{{FIG}}')
        P = q.part('<p>Find the length of $[PQ]$.</p>', 3).ans('value', l, sf=True).step('recognises that $[AP]$ and $[BQ]$ are both perpendicular to $[PQ]$, and draws a line through $B$ parallel to $[PQ]$', '(M1)').step(rf'$\sqrt{{{d}^2-\left({a}-{b}\right)^2}}$', 'A1').step(f'$={approx(l)}$ (cm)', 'A1').slip(mp.sqrt(d*d - (a+b)**2), 'Subtract the radii. Adding them is for a belt that crosses between the wheels.').note('A tangent is perpendicular to the radius. This makes a right-angled triangle whose shorter side is the difference of the radii.')
        P = q.part(f'<p>Find ${hat("PAB")}$, in radians.</p>', 2).ans('value', tA, sf=True, band=mp.atan(back(l)/(a-b))).step(rf'$\cos {hat("PAB")}=\frac{{{a}-{b}}}{{{d}}}$', 'M1').step(f'${hat("PAB")}={approx(tA)}$', 'A1').slip(deg(tA), 'The question asks for radians.').note('Use the same right-angled triangle as in part (a).')
        aA, aB = a*(2*mp.pi - 2*tA), b*2*tA
        tot = 2*l + aA + aB
        P = q.part('<p>Find the total length of the belt.</p>', 5).ans('value', tot, sf=True, band=2*back(l) + a*(2*mp.pi-2*back(tA)) + 2*b*back(tA))
        P.step(rf'the belt touches the larger wheel along an arc with angle $2\pi-2\times {dots(tA)}$', 'M1').step(rf'length of this arc: ${dots(aA)}$', 'A1').step(rf'the angle for the smaller wheel is $2\times {dots(tA)}$, because $(AP)$ and $(BQ)$ are parallel', 'M1').step(rf'length of this arc: ${dots(aB)}$', 'A1').step(f'total length $={approx(tot)}$ (cm)', 'A1')
        P.slip(2*l + mp.pi*(a+b), 'The belt does not cover exactly half of each wheel. It covers more of the larger one.').note('The belt has four pieces: two equal straight sections and one arc on each wheel. Find the angle for each arc first.')
        ar = (a+b)*l + a*a*(mp.pi-tA) + b*b*tA
        P = q.part('<p>Find the area of the region enclosed by the belt.</p>', 4).ans('value', ar, sf=True, band=(a+b)*back(l) + a*a*(mp.pi-back(tA)) + b*b*back(tA))
        P.step(rf'attempt to add two trapezia and two sectors', 'M1').step(rf'trapezia: $2\times\frac{{1}}{{2}}\left({a}+{b}\right)\times {dots(l)}={dots((a+b)*l)}$', 'A1').step(rf'sectors: ${dots(a*a*(mp.pi-tA))}$ and ${dots(b*b*tA)}$', 'A1').step(f'area $={approx(ar)}\\;(\\text{{cm}}^2)$', 'A1').note('Join A to P and B to Q. The shape splits into two equal trapezia and two sectors.')
        rv = r.int(4, 24)*10
        o = mp.mpf(rv)*a/b
        P = q.part(f'<p>The larger wheel turns at ${q.g("rv", rv)}$ revolutions per minute and the belt does not slip. Find the number of revolutions per minute of the smaller wheel.</p>', 2).ans('value', o, sf=True) if o != mp.nint(o) else q.part(f'<p>The larger wheel turns at ${q.g("rv", rv)}$ revolutions per minute and the belt does not slip. Find the number of revolutions per minute of the smaller wheel.</p>', 2).ans('value', sp.Integer(int(mp.nint(o))))
        P.step(rf'equates the distances moved by the belt: $2\pi\times {a}\times {rv}=2\pi\times {b}\times N$', 'M1', (a*rv, b*o)).step(f'$N={approx(o) if o != mp.nint(o) else int(mp.nint(o))}$', 'A1').slip(mp.mpf(rv)*b/a, 'The smaller wheel must turn faster, not more slowly.').note('Every point of the belt moves at the same speed, so the smaller wheel turns more often.')
        Lf = lambda s: 2*mp.sqrt(s*s-(a-b)**2) + 2*a*(mp.pi-mp.acos((a-b)/s)) + 2*b*mp.acos((a-b)/s)
        N2 = int(mp.nint(tot)) + r.int(6, 30)
        d2 = root(lambda s: Lf(s)-N2, mp.mpf(d), mp.mpf(d+30))
        P = q.part(f'<p>The belt is replaced by one of length ${q.g("N2", N2)}$ cm, and the wheel with centre $B$ is moved so that the new belt is tight. Find the new distance between the centres of the wheels.</p>', 3).ans('value', d2, sf=True)
        P.step(rf'attempt to write the length of the belt in terms of the distance $x$ between the centres', 'M1').step(rf'$2\sqrt{{x^2-{(a-b)**2}}}+{2*a}\left(\pi-\arccos\frac{{{a-b}}}{{x}}\right)+{2*b}\arccos\frac{{{a-b}}}{{x}}={N2}$', 'A1').step(f'$x={approx(d2)}$ (cm)', 'A1').note('Repeat your method from part (c) with the letter x for the distance, then solve the equation graphically.', 'Grapher: plot the length against x and find where it equals the new length.')


cf_ = lambda c: '' if c == 1 else tx(c)


@family('geom.survey_study', 'Surveying and navigation',
        {'ship': ['SL3.3', 'SL3.2', 'SL2.10'], 'plot': ['SL3.2', 'AHL3.11', 'SL3.3'], 'tower': ['SL3.3', 'SL3.2', 'SL2.10']},
        (2,), 'B', {'ship': 3, 'plot': 4, 'tower': 5}, points='ABCDPQTV')
def survey_study(q, r, route):
    if route == 'ship':
        b1, turn = r.int(15, 75), r.int(96, 140)
        b2 = b1 + turn
        d1, d2 = r.int(12, 48), r.int(14, 60)
        need(b2 < 178 and d1 != d2)
        an = 180 - turn
        AC = mp.sqrt(d1*d1 + d2*d2 - 2*d1*d2*mp.cos(rad(an)))
        A1 = mp.acos((d1*d1 + AC**2 - d2*d2)/(2*d1*AC))
        C1 = mp.pi - A1 - rad(an)
        need(C1 < 1.35 and A1 > .3 and C1 > .3)
        bc = b1 + deg(A1)
        need(abs(bc - 90) > 1)
        pt = lambda o, l, b: (o[0] + l*math.sin(math.radians(b)), o[1] + l*math.cos(math.radians(b)))
        A0 = (0, 0)
        B0 = pt(A0, d1, b1)
        C0 = pt(B0, d2, b2)
        g = max(d1, d2)*.42
        pic = Plane(300, 230).seg(A0, B0).seg(B0, C0).seg(A0, C0, True).seg(A0, (0, g), True).seg(B0, (B0[0], B0[1]+g), True)
        pic.text((0, g), 'N', 0, -10).text((B0[0], B0[1]+g), 'N', 0, -10).text(A0, 'A', -10, 6).text(B0, 'B', -10, -8).text(C0, 'C', 11, 6)
        q.figure = pic.svg()
        who = r.choice(['cargo ship', 'ferry', 'research ship', 'cruise ship'])
        q.stem = (f'<p>A {who} sails from a harbour $A$ to a point $B$, a distance of ${q.g("d1", d1)}$ km, on a bearing of ${q.g("b1", b1, b3(b1))}{dg}$. It then changes course and sails ${q.g("d2", d2)}$ km from $B$ to a port $C$ on a bearing of ${q.g("b2", b2, b3(b2))}{dg}$.</p>{{FIG}}')
        P = q.part(f'<p>Show that ${hat("ABC")}={q.g("an", an)}{dg}$.</p>', 2).proof().step(rf'the bearing of $A$ from $B$ is ${180+b1}{dg}$', 'M1').step(rf'${180+b1}{dg}-{b2}{dg}$', 'A1', (180+b1-b2, an)).step(f'${hat("ABC")}={an}{dg}$', 'AG').note('Draw a north line at B. The bearing back to A differs from the bearing from A by 180°.')
        P = q.part('<p>Find the distance $AC$.</p>', 3).ans('value', AC, sf=True).step('attempt to use the cosine rule', 'M1').step(rf'$AC^2={d1}^2+{d2}^2-2\times {d1}\times {d2}\cos {an}{dg}$', 'A1').step(f'$AC={approx(AC)}$ (km)', 'A1').note('Two sides and the angle between them: use the cosine rule.', 'Set the angle unit to degrees.')
        P = q.part('<p>Find the bearing of $C$ from $A$.</p>', 4).ans('value', bc, ('0' if bc < 100 else '') + sf3(bc) + dg, sf=True)
        P.step(f'attempt to use the sine rule or the cosine rule to find ${hat("BAC")}$', 'M1').step(f'${hat("BAC")}={dots(deg(A1))}{dg}$', 'A1').step(f'adds the bearing of $B$: ${b1}+{dots(deg(A1))}$', 'M1', (b1+deg(A1), bc)).step(f'bearing ${("0" if bc < 100 else "") + sf3(bc)}{dg}$ &nbsp; $({dots(bc)}{dg})$', 'A1').slip(deg(A1), 'That is the angle inside the triangle. Measure the bearing from north.')
        P.note('A bearing is measured clockwise from north. Add the angle in the triangle to the bearing of B.')
        sh = d1*mp.sin(rad(an))
        P = q.part(f'<p>Find the shortest distance between the {who} and $A$ as the {who} sails from $B$ to $C$.</p>', 2).ans('value', sh, sf=True).step(rf'recognises the perpendicular distance: ${d1}\sin {an}{dg}$', 'M1').step(f'$={approx(sh)}$ (km)', 'A1').note('The shortest distance to a line is along the perpendicular. It makes a right-angled triangle with hypotenuse AB.')
        v = r.int(14, 36)
        lim = min(float(d1), float(AC))
        r0, r1 = math.ceil(float(sh)*1.06), math.floor(lim*.97)
        need(r0 <= r1)
        rg = r.int(r0, r1)
        half = mp.sqrt(rg*rg - sh*sh)
        tm = 2*half/v
        P = q.part(f'<p>The {who} sails from $B$ to $C$ at a constant speed of ${q.g("v", v)}$ km h$^{{-{S("1")}}}$. The harbour radio at $A$ has a range of ${q.g("rg", rg)}$ km. Find the length of time, in hours, for which the {who} is within range of the radio during this part of the journey.</p>', 4).ans('value', tm, sf=True, band=2*mp.sqrt(rg*rg-back(sh)**2)/v)
        P.step(rf'attempt to find half of the chord: $\sqrt{{{rg}^2-{dots(sh)}^2}}$', 'M1').step(f'$={dots(half)}$', 'A1', (half**2 + sh**2, rg**2)).step(rf'$\frac{{2\times {dots(half)}}}{{{v}}}$', 'M1').step(f'$={approx(tm)}$ (hours)', 'A1').slip(tm/2, 'The ship is in range on both sides of the nearest point, so double the distance.')
        P.note('Being within range means being inside a circle with centre A. The ship crosses this circle along a chord.')
        sp2 = AC*v/d2
        P = q.part(f'<p>At the moment when the {who} leaves $B$, a patrol boat leaves $A$ and travels in a straight line to $C$ at a constant speed. Both arrive at $C$ at the same time. Find the speed of the patrol boat.</p>', 2).ans('value', sp2, sf=True, band=back(AC)*v/d2).step(rf'the time taken is $\frac{{{d2}}}{{{v}}}$ hours', '(M1)').step(rf'speed $={approx(sp2)}\;(\text{{km h}}^{{-1}})$', 'A1').note('Find the time for the journey from B to C first. The other boat takes the same time.')
    elif route == 'plot':
        a, b, c = r.int(30, 90), r.int(30, 90), r.int(30, 95)
        A_, D_ = r.int(48, 105), r.int(28, 62)
        BD = mp.sqrt(a*a + b*b - 2*a*b*mp.cos(rad(A_)))
        sC = BD*mp.sin(rad(D_))/c
        need(a != b and sC < .96 and c < .95*BD)
        C1 = deg(mp.asin(sC))
        C2 = 180 - C1
        need(C1 > 35 and C2 + D_ < 168)
        ob = r.choice([True, False])
        C = C2 if ob else C1
        B2 = 180 - D_ - C
        CD = c*mp.sin(rad(B2))/mp.sin(rad(D_))
        ADB = deg(mp.acos((b*b + BD**2 - a*a)/(2*b*BD)))
        ABD = 180 - A_ - ADB
        need(CD > 12 and ADB > 20 and ABD > 20 and ADB + D_ < 172 and ABD + B2 < 172)
        Dp = (0, 0)
        Bp = (float(BD), 0)
        Ap = (b*math.cos(math.radians(ADB)), b*math.sin(math.radians(ADB)))
        Cp = (float(CD)*math.cos(math.radians(D_)), -float(CD)*math.sin(math.radians(D_)))
        pic = Plane(300, 240).seg(Dp, Ap).seg(Ap, Bp).seg(Bp, Cp).seg(Cp, Dp).seg(Dp, Bp, True).text(Ap, 'A', 0, -12).text(Bp, 'B', 11, 0).text(Cp, 'C', 0, 13).text(Dp, 'D', -11, 0)
        pic.mid(Ap, Bp, f'{a} m').mid(Dp, Ap, f'{b} m').mid(Bp, Cp, f'{c} m').angle(Ap, Dp, Bp, f'{A_}°', 16, 1.9).angle(Dp, Cp, Bp, f'{D_}°', 24, 1.65)
        q.figure = pic.svg()
        q.stem = (f'<p>A farmer owns a plot of land in the shape of a quadrilateral $ABCD$, where $AB={q.g("a", a)}$ m, $AD={q.g("b", b)}$ m, $BC={q.g("c", c)}$ m, ${hat("BAD")}={q.g("A", A_)}{dg}$ and ${hat("BDC")}={q.g("D", D_)}{dg}$. A straight path joins $B$ and $D$.</p>{{FIG}}')
        P = q.part('<p>Find the length of the path $[BD]$.</p>', 3).ans('value', BD, sf=True).step('attempt to use the cosine rule', 'M1').step(rf'$BD^2={a}^2+{b}^2-2\times {a}\times {b}\cos {A_}{dg}$', 'A1').step(f'$BD={approx(BD)}$ (m)', 'A1').note('Two sides and the angle between them: use the cosine rule.', 'Set the angle unit to degrees.')
        P = q.part(f'<p>Find ${hat("ADB")}$.</p>', 3).ans('value', ADB, sf3(ADB) + dg, sf=True, band=deg(mp.acos((b*b + back(BD)**2 - a*a)/(2*b*back(BD)))))
        P.step('attempt to use the sine rule or the cosine rule in triangle $ABD$', 'M1').step(rf'$\cos {hat("ADB")}=\frac{{{b}^2+{dots(BD)}^2-{a}^2}}{{2\times {b}\times {dots(BD)}}}$ &nbsp; <b>or</b> &nbsp; $\sin {hat("ADB")}=\frac{{{a}\sin {A_}{dg}}}{{{dots(BD)}}}$', 'A1').step(f'${hat("ADB")}={approx(ADB, dg)}$', 'A1').note('With the sine rule, check that the angle is not obtuse. The cosine rule settles this for you.')
        P = q.part(f'<p>Find the two possible values of ${hat("BCD")}$.</p>', 4).ans('set', [C1, C2], rf'{sf3(C1)}{dg},\;{sf3(C2)}{dg}', sf=True)
        P.step('attempt to use the sine rule in triangle $BCD$', 'M1').step(rf'$\sin {hat("BCD")}=\frac{{{dots(BD)}\sin {D_}{dg}}}{{{c}}}={dots(sC)}$', 'A1', (BD*mp.sin(rad(D_))/c, sC)).step(rf'${sf3(C1)}{dg},\;{sf3(C2)}{dg}$ &nbsp; $({dots(C1)}{dg},\;{dots(C2)}{dg})$', 'A1A1').note('The sine is the same for an angle and for 180° minus the angle. Both fit here because BC is shorter than BD.')
        ar = a*b*mp.sin(rad(A_))/2 + c*BD*mp.sin(rad(B2))/2
        P = q.part(f'<p>It is now given that ${hat("BCD")}$ is {"obtuse" if ob else "acute"}.</p><p>Find the area of the plot of land.</p>', 5).ans('value', ar, sf=True)
        P.step(rf'${hat("CBD")}=180{dg}-{D_}{dg}-{dots(C)}{dg}={dots(B2)}{dg}$', 'A1').step('attempt to use the formula for the area of a triangle', 'M1').step(rf'area of triangle $ABD=\frac{{1}}{{2}}\times {a}\times {b}\sin {A_}{dg}={dots(a*b*mp.sin(rad(A_))/2)}$', 'A1').step(rf'area of triangle $BCD=\frac{{1}}{{2}}\times {c}\times {dots(BD)}\sin {dots(B2)}{dg}={dots(c*BD*mp.sin(rad(B2))/2)}$', 'A1').step(f'total area $={approx(ar)}\\;(\\text{{m}}^2)$', 'A1')
        P.note('Split the plot along the path. For the second triangle you first need the angle between the two sides that you know.')
        cost = r.choice([12, 14, 15, 18, 22, 25, 28])
        per = a + b + c + CD
        P = q.part(f'<p>The farmer builds a fence along the four sides of the plot. The fence costs ${q.g("cost", cost)}$ euros per metre. Find the total cost of the fence.</p>', 3).ans('value', per*cost, sf=True)
        P.step(rf'$CD=\frac{{{c}\sin {dots(B2)}{dg}}}{{\sin {D_}{dg}}}={dots(CD)}$', 'M1A1', (c*mp.sin(rad(B2))/mp.sin(rad(D_)), CD)).step(rf'${cost}\left({a}+{b}+{c}+{dots(CD)}\right)={approx(per*cost)}$ (euros)', 'A1').note('One side is still missing. Find it with the sine rule, then add the four sides. The path is not part of the fence.')
    else:
        h = r.int(24, 90)
        al, be = r.int(18, 48), r.int(14, 44)
        b = r.int(48, 120)
        gm = 180 - b
        ca, cb = 1/mp.tan(rad(al)), 1/mp.tan(rad(be))
        kk = mp.sqrt(ca**2 + cb**2 - 2*ca*cb*mp.cos(rad(gm)))
        d = int(mp.nint(h*kk))
        need(al != be)
        H = d/kk
        PT, QT = H*ca, H*cb
        P1 = deg(mp.acos((PT**2 + d*d - QT**2)/(2*PT*d)))
        Q1 = 180 - gm - P1
        need(P1 < 84 and Q1 < 84 and P1 > 15 and Q1 > 15)
        what = r.choice(['tower', 'lighthouse', 'chimney'])
        pic = Plane(300, 220)
        Tg, Pg = (0, 0), (0, -float(PT))
        Qg = (float(QT)*math.sin(math.radians(b)), float(QT)*math.cos(math.radians(b)))
        pic.seg(Tg, Pg).seg(Tg, Qg).seg(Pg, Qg).seg(Tg, (0, float(PT)*.5), True).text((0, float(PT)*.5), 'N', 0, -10).text(Tg, 'T', -10, 0).text(Pg, 'P', -8, 10).text(Qg, 'Q', 11, 3).mid(Pg, Qg, f'{d} m')
        q.figure = pic.svg()
        q.stem = (f'<p>A vertical {what} $[TV]$ has its base $T$ on horizontal ground and its top at $V$. The point $P$ is due south of $T$. The point $Q$ is on a bearing of ${q.g("b", b, b3(b))}{dg}$ from $T$. The distance $PQ$ is ${q.g("d", d)}$ m. The diagram shows the points on the ground, seen from above.</p>{{FIG}}'
                  f'<p>The angle of elevation of $V$ from $P$ is ${q.g("al", al)}{dg}$, and the angle of elevation of $V$ from $Q$ is ${q.g("be", be)}{dg}$. Let $TV=h$ metres.</p>')
        P = q.part(rf'<p>Show that $PT=\dfrac{{h}}{{\tan {q.g("al", al)}{dg}}}$, and write down a similar expression for $QT$.</p>', 2).proof().step(rf'in triangle $PTV$, $\tan {al}{dg}=\frac{{h}}{{PT}}$, so $PT=\frac{{h}}{{\tan {al}{dg}}}$', 'A1').step(rf'$QT=\frac{{h}}{{\tan {be}{dg}}}$', 'A1').note(f'The {what} is vertical, so it makes a right angle with every line on the ground through T.')
        P = q.part(f'<p>Find the height of the {what}.</p>', 5).ans('value', H, f'h={sf3(H)}', sf=True)
        P.step(rf'${hat("PTQ")}=180{dg}-{b}{dg}={gm}{dg}$', 'A1').step('attempt to use the cosine rule in triangle $PTQ$', 'M1').step(rf'${d}^2=\left(\frac{{h}}{{\tan {al}{dg}}}\right)^2+\left(\frac{{h}}{{\tan {be}{dg}}}\right)^2-2\times\frac{{h}}{{\tan {al}{dg}}}\times\frac{{h}}{{\tan {be}{dg}}}\times\cos {gm}{dg}$', 'A1').step(rf'${d*d if d*d < 10000 else T3(d*d)}={dots(kk**2)}\,h^2$', '(A1)', (kk**2*H**2, d*d)).step(f'$h={approx(H)}$ (m)', 'A1')
        P.note('Write both distances on the ground in terms of h, then use the cosine rule in the horizontal triangle. Only h² remains.', 'Set degrees. Store the number in front of h² and do not round it.')
        P = q.part(f'<p>Find ${hat("TPQ")}$.</p>', 3).ans('value', P1, sf3(P1) + dg, sf=True)
        P.step(rf'$QT={dots(QT)}$ &nbsp; <b>or</b> &nbsp; $PT={dots(PT)}$', '(A1)', (QT*mp.tan(rad(be)), H), (PT*mp.tan(rad(al)), H)).step(rf'attempt to use the sine rule: $\frac{{\sin {hat("TPQ")}}}{{{dots(QT)}}}=\frac{{\sin {gm}{dg}}}{{{d}}}$', 'M1', (mp.sin(rad(P1))/QT, mp.sin(rad(gm))/d)).step(f'${hat("TPQ")}={approx(P1, dg)}$', 'A1').note('Work in the horizontal triangle, where you now know every side. Use unrounded lengths.')
        bq = 180 + P1
        P = q.part('<p>Find the bearing of $P$ from $Q$.</p>', 2).ans('value', bq, sf3(bq) + dg, sf=True, band=180+back(P1)).step(rf'the bearing of $Q$ from $P$ is ${dots(P1)}{dg}$, because $T$ is due north of $P$', '(M1)').step(f'$180{dg}+{dots(P1)}{dg}={approx(bq, dg)}$', 'A1').slip(P1, 'That is the bearing of Q from P. The question asks for the opposite direction.').note('“From Q” means that you stand at Q. The opposite direction differs by 180°.')
        nr = PT*mp.sin(rad(P1))
        gr = deg(mp.atan(H/nr))
        P = q.part(f'<p>A person walks in a straight line from $P$ to $Q$. Find the greatest angle of elevation of $V$ during the walk.</p>', 4).ans('value', gr, sf3(gr) + dg, sf=True)
        P.step('recognises that the angle is greatest at the point nearest to $T$', 'R1').step(rf'shortest distance $={dots(PT)}\times\sin {dots(P1)}{dg}={dots(nr)}$', 'M1', (PT*mp.sin(rad(P1)), nr)).step(rf'$\tan\alpha=\frac{{{dots(H)}}}{{{dots(nr)}}}$', '(A1)').step(f'greatest angle $={approx(gr, dg)}$', 'A1').note('The height does not change, so the angle is greatest where the distance on the ground is least. That is the foot of the perpendicular from T.')
        ep = r.int(2, 6)
        fl = PT*mp.tan(rad(al+ep)) - H
        P = q.part(f'<p>A vertical mast is then fixed to the top of the {what}. From $P$, the angle of elevation of the top of the mast is ${q.g("e2", al+ep)}{dg}$. Find the length of the mast.</p>', 2).ans('value', fl, sf=True).step(rf'${dots(PT)}\tan {al+ep}{dg}-{dots(H)}$', 'M1', (PT*mp.tan(rad(al+ep)) - H, fl)).step(f'$={approx(fl)}$ (m)', 'A1').note('Find the height of the top of the mast from the same distance PT, then subtract the first height.')


@family('trig.periodic_study', 'Periodic models in depth',
        {'wheel': ['SL3.7', 'SL2.10', 'AHL5.14', 'AHL3.11'], 'seasons': ['SL3.7', 'SL2.10', 'SL5.11', 'SL5.8'], 'trend': ['SL3.7', 'SL5.8', 'SL2.10', 'SL5.11']},
        (2,), 'B', {'wheel': 3, 'seasons': 3, 'trend': 4}, points='')
def periodic_study(q, r, route):
    two = lambda s: rf'\frac{{2\pi}}{{{s}}}'
    if route == 'wheel':
        D, lo, T = r.int(20, 130), r.int(1, 6), r.int(6, 32)
        w = 2*mp.pi/T
        A = mp.mpf(D)/2
        k = lo + A
        f = lambda s: k - A*mp.cos(w*s)
        names = r.choice([('Ana', 'Ben'), ('Mia', 'Leo'), ('Zoe', 'Tom')])
        q.stem = (f'<p>A big wheel has a diameter of ${q.g("D", D)}$ metres and turns at a constant speed. It makes one complete revolution every ${q.g("T", T)}$ minutes. The lowest point of the wheel is ${q.g("lo", lo)}$ metres above the ground.</p>'
                  f'<p>{names[0]} gets into a seat at the lowest point at time $t={S("0")}$. After $t$ minutes, the height of the seat above the ground, $h$ metres, is modelled by $h(t)=a\\cos(bt)+k$, where $a,\\,b,\\,k\\in\\mathbb{{R}}$ and $b>{S("0")}$.</p>')
        P = q.part('<p>Find the value of $a$, the value of $b$ and the value of $k$.</p>', 4)
        half = lambda v: tx(R(v, 2)) if v % 2 == 0 else str(v/2)
        P.ans('value', -R(D, 2), f'a=-{half(D)}', names=('a',)).ans('value', w, f'b={sf3(w)}', sf=True, names=('b',)).ans('value', R(2*lo+D, 2), f'k={half(2*lo+D)}', names=('k',))
        P.step(rf'attempt to use the diameter: amplitude ${half(D)}$', 'M1').step(f'$a=-{half(D)}$, since the seat starts at its lowest point', 'A1').step(rf'$b={approx(w)}$, from ${two(T)}$', 'A1').step(f'$k={half(2*lo+D)}$', 'A1')
        P.note('The amplitude is half the distance from lowest to highest. The motion starts at the bottom, so the cosine is upside down.')
        t1 = r.int(1, T-1)
        need(abs(t1 - T/2) > .3)
        need(abs(mp.sin(w*t1)) > .15)
        P = q.part(f'<p>Find the height of the seat above the ground when $t={q.g("t1", t1)}$.</p>', 2).ans('value', f(t1), sf=True, band=k - A*mp.cos(back(w)*t1)).step(rf'attempt to substitute $t={t1}$', '(M1)').step(f'$h({t1})={approx(f(t1))}$ (m)', 'A1').note('Use the exact value of b, and check that your calculator is in radians.')
        v = A*w*mp.sin(w*t1)
        P = q.part(f'<p>Find the rate at which the height of the seat is changing when $t={q.g("t1", t1)}$, and state whether the seat is rising or falling.</p>', 3).ans('value', v, sf=True)
        P.step(r"recognises that $h'(t)$ is needed", '(M1)').step(f"$h'({t1})={approx(v)}$ (metres per minute)", 'A1').step(f'the seat is {"rising" if v > 0 else "falling"}, because the rate is {"positive" if v > 0 else "negative"}', 'A1').note('A rate of change is a derivative. Its sign tells you the direction.', 'Calculation → Toolbox → derivative at a point, in radians.')
        c = int(round(lo + D*r.uniform(.55, .9)))
        t2 = mp.acos((k-c)/A)/w
        dur = T - 2*t2
        need(c > float(k)*1.03 and 1 - (c-lo)/D > .05)
        P = q.part(f'<p>Find the length of time, during one revolution, for which the seat is more than ${q.g("c", c)}$ metres above the ground.</p>', 3).ans('value', dur, sf=True)
        P.step(f'attempt to solve $h(t)={c}$', 'M1').step(f'$t={dots(t2)}$ and $t={dots(T-t2)}$', 'A1', (f(t2), c), (f(T-t2), c)).step(f'$={approx(dur)}$ (minutes)'.replace('$=', 'length of time $=', 1), 'A1').slip(t2, 'That is the first time the seat reaches this height.').note('Find both times in one revolution and subtract. The graph is symmetrical about the highest point.', 'Grapher: intersect the curve with a horizontal line.')
        s = r.int(1, max(1, T//3))
        need(s < T/2)
        tt = mp.mpf(T+s)/2
        tv = R(T+s, 2)
        P = q.part(f'<p>{names[1]} gets into a different seat at the lowest point, ${q.g("s", s)}$ minute{"s" if s > 1 else ""} after {names[0]}. Find the first value of $t$, for $t>{q.g("s2", s)}$, at which both seats are at the same height.</p>', 3).ans('value', tv, f't={dec(tv)}', sf=True)
        P.step(rf'$h(t)=h(t-{s})$', 'M1', (f(tt), f(tt-s))).step('attempt to use the symmetry of the wheel, or a graph', '(M1)').step(f'$t={dec(tv)}$ (minutes)', 'A1').note('The two seats are level when one is going down and the other is going up, the same distance from the top. The highest point is halfway between them.', 'Grapher: plot h(t) and h(t − delay) together and find the intersection.')
        gd = D*mp.sin(mp.pi*s/T)
        P = q.part('<p>Find the greatest difference between the heights of the two seats while both of them are moving on the wheel.</p>', 3).ans('value', gd, sf=True).step(rf'attempt to find the maximum value of $|h(t)-h(t-{s})|$', 'M1').step('a graph of the difference, with its maximum point', '(A1)').step(f'greatest difference $={approx(gd)}$ (m)', 'A1').note('Graph the difference of the two functions and read off its largest value.', 'Grapher → Calculate → Maximum.')
    elif route == 'seasons':
        kind = r.choice(['light', 'temp'])
        if kind == 'light':
            hi = R(r.int(140, 185), 10)
            lo = 24 - hi
            s0 = r.int(77, 84)
            head = f'<p>The number of hours of daylight, $H$, in a town is modelled by $H(t)=a\\sin\\left(\\dfrac{{⟦!¦2⟧\\pi}}{{⟦!¦365⟧}}(t-{q.g("s0", s0)})\\right)+b$, where $t$ is the number of days after the start of the year and ${S("0")}\\leq t\\leq {S("365")}$.</p><p>The greatest number of hours of daylight is ${q.g("hi", hi, dec(hi))}$ and the smallest is ${q.g("lo", lo, dec(lo))}$.</p>'
            what, u, rate = 'the number of hours of daylight', 'hours', 'hours per day'
        else:
            hi = R(r.int(190, 310), 10)
            lo = R(r.int(-60, 110), 10)
            need(hi - lo > 12 and lo != 0)
            s0 = r.int(98, 120)
            head = f'<p>The mean daily temperature, $H$ °C, in a city is modelled by $H(t)=a\\sin\\left(\\dfrac{{⟦!¦2⟧\\pi}}{{⟦!¦365⟧}}(t-{q.g("s0", s0)})\\right)+b$, where $t$ is the number of days after the start of the year and ${S("0")}\\leq t\\leq {S("365")}$.</p><p>The greatest mean daily temperature is ${q.g("hi", hi, dec(hi))}$ °C and the smallest is ${q.g("lo", lo, dec(lo))}$ °C.</p>'
            what, u, rate = 'the mean daily temperature', '°C', '°C per day'
        a, b = (hi-lo)/2, (hi+lo)/2
        need(b > 0)
        w = 2*mp.pi/365
        fa, fb = F_(a), F_(b)
        f = lambda s: fa*mp.sin(w*(s-s0)) + fb
        q.stem = head
        P = q.part('<p>Find the value of $a$ and the value of $b$, where $a>⟦!¦0⟧$.</p>', 3).ans('value', a, f'a={dec(a)}', names=('a',)).ans('value', b, f'b={dec(b)}', names=('b',))
        P.step('attempt to use half the difference, or half the sum, of the greatest and smallest values', 'M1').step(f'$a={dec(a)}$', 'A1', (2*a, hi-lo)).step(f'$b={dec(b)}$', 'A1', (2*b, hi+lo)).note('The amplitude is half the difference between the greatest and smallest values. The middle line is their average.')
        top = s0 + R(365, 4)
        P = q.part(f'<p>Find the value of $t$ for which {what} is greatest.</p>', 2).ans('value', F_(top), f't={sf3(F_(top))}', sf=True).step(rf'$\frac{{2\pi}}{{365}}\left(t-{s0}\right)=\frac{{\pi}}{{2}}$', '(M1)', (2*(top-s0)/365, R(1, 2))).step(f'$t={approx(F_(top))}$', 'A1').note('A sine is greatest when its angle is π/2.')
        t1 = r.int(5, 360)
        P = q.part(f'<p>Find {what} when $t={q.g("t1", t1)}$.</p>', 2).ans('value', f(t1), sf=True).step(rf'attempt to substitute $t={t1}$', '(M1)').step(f'$H={approx(f(t1))}$ ({u})', 'A1').note('Keep the calculator in radians, because the angle contains π.')
        need(abs(f(t1)) > .5)
        c = R(round(float(b + a*R(r.int(25, 80), 100))*2), 2)
        cc = F_(c)
        ph = mp.asin((cc-fb)/fa)/w
        u1, u2 = s0 + ph, s0 + mp.mpf(365)/2 - ph
        need(ph > 5 and u2 - u1 > 25 and f(0) < cc)
        P = q.part(f'<p>Find the length of time, in days, for which {what} is greater than ${q.g("c", c, dec(c))}$' + (' °C' if kind == 'temp' else '') + '.</p>', 4).ans('value', u2-u1, sf=True)
        P.step(f'attempt to solve $H(t)={dec(c)}$', 'M1').step(f'$t={dots(u1)}$ and $t={dots(u2)}$', 'A1A1', (f(u1), cc), (f(u2), cc)).step(f'length of time $={approx(u2-u1)}$ (days)', 'A1').note('Draw the horizontal line on the graph. The answer is the distance between the two crossings.', 'Grapher → Calculate → Intersection, twice.')
        P = q.part(f'<p>Find the greatest rate of increase of {what}, and the value of $t$ at which it occurs.</p>', 3).ans('value', fa*w, sf=True, names=('rate',)).ans('value', sp.Integer(s0), f't={s0}', names=('t',))
        P.step(r"attempt to find the maximum value of $H'(t)$", 'M1').step(f'greatest rate $={approx(fa*w)}$ ({rate})', 'A1').step(f'$t={s0}$', 'A1').note('A sine curve is steepest where it crosses its middle line on the way up.', "Grapher: plot the derivative and find its maximum.")
        t2 = t1
        e1, e2 = r.choice([(0, 90), (90, 180), (180, 270), (60, 150), (150, 240), (30, 120)])
        I = mp.quad(f, [e1, e2])
        mn = I/(e2-e1)
        need(abs(mn) > .5)
        P = q.part(rf'<p>The mean value of $H$ from $t={q.g("e1", e1)}$ to $t={q.g("e2", e2)}$ is given by $\dfrac{{{S("1")}}}{{{q.g("e3", e2-e1)}}}\displaystyle\int_{{{q.g("e1", e1)}}}^{{{q.g("e2", e2)}}}H(t)\,\mathrm{{d}}t$. Find this mean value.</p>', 2).ans('value', mn, sf=True).step(rf'$\frac{{1}}{{{e2-e1}}}\times {dots(I)}$', '(M1)').step(f'$={approx(mn)}$ ({u})', 'A1').note('Evaluate the integral on the calculator, then divide by the length of the interval.', 'Calculation → Toolbox → integral.')
    else:
        what, unit, verb = r.choice([('The rate at which people visit a new museum', 'hundred people per month', 'visitors'), ('The rate at which a new shop sells bicycles', 'bicycles per month', 'bicycles sold'), ('The rate at which a website gains members', 'hundred members per month', 'new members')])
        m, b, c = R(r.int(4, 30), 10), r.int(18, 60), r.int(6, 24)
        F = m*t + b + c*sp.sin(sp.pi*t/6)
        ff = sp.lambdify(t, F, 'mpmath')
        fm = F_(m)
        cs = -6*fm/(mp.pi*c)
        need(cs > -.85 and b > c)
        t1 = mp.acos(cs)*6/mp.pi
        t2 = 12 - t1
        rt = f'{dec(m) if m != 1 else ""}t+{b}+{c}\\sin\\left(\\frac{{\\pi t}}{{6}}\\right)'
        hun = 'hundred' in unit
        q.stem = f'<p>{what}, $R$ {unit}, is modelled by $R(t)={q.g("F", F, rt)}$, where $t$ is the time in months after the opening and ${S("0")}\\leq t\\leq {S("36")}$.</p>'.replace('after the opening', 'after it started' if 'website' in what else 'after the opening')
        t0 = r.int(1, 11, avoid=(6,))
        P = q.part(f'<p>Find the value of $R$ when $t={q.g("t0", t0)}$.</p>', 2).ans('value', ff(mp.mpf(t0)), sf=True).step(f'attempt to substitute $t={t0}$', '(M1)').step(f'$R={approx(ff(mp.mpf(t0)))}$', 'A1').note('Check that the calculator is in radians.')
        d1 = sp.diff(F, t)
        dt = rf'{dec(m)}+{fr(cf_(R(c, 6).p) + chr(92) + "pi", R(c, 6).q) if R(c, 6).q > 1 else cf_(R(c, 6)) + chr(92) + "pi"}\cos\left(\frac{{\pi t}}{{6}}\right)'
        P = q.part("<p>Find $R'(t)$.</p>", 2).ans('expr', d1, dt).step(r"attempt to use the chain rule", 'M1').step(f"$R'(t)={dt}$", 'A1', (sp.diff(F, t), d1)).note('Differentiate term by term. The chain rule brings out the factor π/6.')
        P = q.part(f'<p>Find the greatest value of $R$ for ${S("0")}\\leq t\\leq {S("6")}$, and the value of $t$ at which it occurs.</p>', 3).ans('value', ff(t1), sf=True, names=('greatest value of R',)).ans('value', t1, f't={sf3(t1)}', sf=True, names=('t',))
        P.step("attempt to solve $R'(t)=0$, or to use the graph", '(M1)').step(f'$t={approx(t1)}$', 'A1', (fm + mp.pi*c/6*mp.cos(mp.pi*t1/6), 0)).step(f'greatest value $={approx(ff(t1))}$', 'A1').note('Read both coordinates of the maximum point.', 'Grapher → Calculate → Maximum.')
        dd = f'{sf3(t1)}{LT}t{LT}{sf3(t2)}'
        P = q.part(f'<p>Find the interval of values of $t$, for ${S("0")}\\leq t\\leq {S("12")}$, on which $R$ is decreasing.</p>', 3).ans('interval', (t1, t2), dd, sf=True).step("recognises that $R'(t)<0$ is needed".replace('<', LT), '(M1)').step(f'${dd}$ &nbsp; $({dots(t1)},\\;{dots(t2)})$', 'A1A1', (fm + mp.pi*c/6*mp.cos(mp.pi*t2/6), 0)).note('The function decreases between the maximum point and the next minimum point.')
        T0 = r.choice([12, 18, 24, 30])
        tot = mp.quad(ff, mp.linspace(0, T0, 6))
        P = q.part(f'<p>Find the total number of {verb} in the first ${q.g("T0", T0)}$ months.</p>', 3 if hun else 2).ans('value', tot*(100 if hun else 1), sf=True)
        P.step(rf'$\int_0^{{{T0}}}R(t)\,\mathrm{{d}}t$', 'M1').step(f'$={approx(tot)}$', 'A1')
        if hun:
            P.step(f'total ${sf3(tot*100)}$ &nbsp; (the rate is in hundreds)', 'A1')
            P.slip(tot, 'The model is in hundreds, so multiply by 100.')
        P.note('A total is the integral of a rate. Look back at the units of the model.', 'Calculation → Toolbox → integral.')
        K = int(float(ff(mp.mpf(r.int(15, 32)))) + r.int(-4, 4))
        G = [mp.mpf(i)*36/720 for i in range(721)]
        ups = [root(lambda s: ff(s)-K, G[i], G[i+1]) for i in range(720) if (ff(G[i])-K)*(ff(G[i+1])-K) < 0]
        need(ups and ups[0] > 6.2 and len(ups) in (1, 3, 5) and all(v - u > .3 for u, v in zip(ups, ups[1:])))
        need(max(ff(s) for s in G if s <= ups[0]-.05) < K - .02)
        P = q.part(f'<p>Find the first value of $t$ at which $R={q.g("K", K)}$, and the smallest value of $T$ such that $R>{q.g("K", K)}$ for all $T<t\\leq {S("36")}$.</p>' if len(ups) > 1 else f'<p>Find the smallest value of $T$ such that $R>{q.g("K", K)}$ for all $T<t\\leq {S("36")}$.</p>', 3)
        if len(ups) > 1:
            P.ans('value', ups[0], f't={sf3(ups[0])}', sf=True, names=('t',)).ans('value', ups[-1], f'T={sf3(ups[-1])}', sf=True, names=('T',))
            P.step(f'attempt to solve $R(t)={K}$', 'M1').step(f'first time: $t={approx(ups[0])}$', 'A1', (ff(ups[0]), K)).step(f'last intersection: $T={approx(ups[-1])}$', 'A1', (ff(ups[-1]), K))
        else:
            P.ans('value', ups[0], f'T={sf3(ups[0])}', sf=True).step(f'attempt to solve $R(t)={K}$', 'M1').step('a graph that shows only one intersection', 'A1').step(f'$T={approx(ups[0])}$', 'A1', (ff(ups[0]), K))
        P.note('The graph goes up and down around a rising line, so it can cross a horizontal line more than once. Look at the whole domain.', 'Grapher: draw the horizontal line and step through every intersection.')


@family('alg.finance_study', 'Loans, savings and running costs',
        {'loan': ['SL1.4', 'SL1.3', 'SL2.10'], 'savings': ['SL1.4', 'SL1.2', 'SL1.3', 'SL2.10'], 'machine': ['SL1.4', 'SL1.3', 'SL1.5', 'SL2.10']},
        (2,), 'B', {'loan': 4, 'savings': 4, 'machine': 4}, points='')
def finance_study(q, r, route):
    if route == 'loan':
        rt, K = r.choice([('2.4', 500), ('3', 400), ('4.8', 250), ('6', 200), ('7.5', 160), ('9.6', 125)])
        g = 1 + R(1, K)
        gt = dec(g)
        G = F_(g)
        L = r.int(10, 60)*500
        N = r.int(4, 10)
        who, thing = r.choice([('Elena', 'a car'), ('Marco', 'a boat'), ('Sofia', 'a new kitchen'), ('Dario', 'a motorhome')])
        q.stem = (f'<p>{who} borrows ${q.g("L", L, T3(L))}$ euros to buy {thing}. Interest is charged at a nominal annual rate of ${q.g("rt", rt)}\\%$, compounded monthly. At the end of each month, after the interest has been added, {who} pays back $P$ euros.</p>')
        P = q.part(f'<p>Show that the amount owed immediately after the second payment is ${q.g("L", L, T3(L))}\\times {q.g("g", g, gt)}^{S("2")}-{q.g("g", g, gt)}P-P$ euros.</p>', 2).proof()
        P.step(rf'the monthly multiplier is $1+\frac{{{rt}}}{{1200}}={gt}$, so after one payment the amount is ${T3(L)}\times {gt}-P$', 'A1', (1+R(rt)/1200, g)).step(rf'$\left({T3(L)}\times {gt}-P\right)\times {gt}-P$', 'M1').step(rf'$={T3(L)}\times {gt}^2-{gt}P-P$', 'AG').note('Each month, first multiply for the interest, then subtract the payment. Do this twice without simplifying too early.')
        P = q.part(f'<p>Show that the amount owed immediately after the $n$th payment is ${q.g("L", L, T3(L))}\\times {q.g("g", g, gt)}^n-{q.g("K", K)}P\\left({q.g("g", g, gt)}^n-{S("1")}\\right)$ euros.</p>', 3).proof()
        P.step(rf'${T3(L)}\times {gt}^n-P\left(1+{gt}+{gt}^2+\ldots+{gt}^{{n-1}}\right)$', 'M1').step(rf'uses the sum of a geometric series: $\frac{{{gt}^n-1}}{{{gt}-1}}$', 'M1').step(rf'$\frac{{1}}{{{gt}-1}}={K}$', 'A1', (1/(g-1), K)).step(rf'${T3(L)}\times {gt}^n-{K}P\left({gt}^n-1\right)$', 'AG').note('Write the pattern from part (a) for n payments. The payments form a geometric series with n terms.')
        m = 12*N
        pay = L*G**m/(K*(G**m-1))
        P = q.part(f'<p>The loan is paid back completely after ${q.g("N", N)}$ years. Find the value of $P$, correct to two decimal places.</p>', 3).ans('value', cents(pay), f'P={money(pay)}', sf=True)
        P.step(f'uses $n={m}$ and sets the amount owed equal to $0$', 'M1').step(rf'${T3(L)}\times {gt}^{{{m}}}={K}P\left({gt}^{{{m}}}-1\right)$', 'A1', (L*G**m, K*pay*(G**m-1))).step(f'$P={money(pay, True)}$', 'A1').slip(mp.mpf(L)/m, 'That ignores the interest.').note('Paid back means that the amount owed is zero. Count the payments in months, not years.', f'Finance → Compound interest: N = {m}, rI = {rt}, PV = {L}, FV = 0, P/Y = C/Y = 12, solve for PMT.')
        P = q.part(f'<p>Using your value of $P$, find the total amount of interest that {who} pays.</p>', 2).ans('value', m*cents(pay) - L, money(m*cents(pay) - L), sf=True, band=m*pay - L).step(rf'${m}\times {money(pay)}-{T3(L)}$', 'M1', (m*cents(pay) - L, m*cents(pay) - L)).step(f'$={money(m*cents(pay) - L)}$ (euros)', 'A1').note('Interest is everything paid back minus the amount borrowed.')
        M = r.int(1, N-2)
        ow = L*G**(12*M) - K*cents(pay)*(G**(12*M)-1)
        P = q.part(f'<p>Find the amount that {who} still owes after ${q.g("M", M)}$ year{"s" if M > 1 else ""}.</p>', 2).ans('value', ow, money(ow), sf=True, band=L*G**(12*M) - K*pay*(G**(12*M)-1)).step(rf'${T3(L)}\times {gt}^{{{12*M}}}-{K}\times {money(pay)}\left({gt}^{{{12*M}}}-1\right)$', '(M1)').step(f'$={money(ow, True)}$ (euros)', 'A1').note('Put the number of months into the result of part (b), with your value of P.')
        P2 = int(mp.ceil(cents(pay)*mp.mpf(r.int(115, 160))/100/10)*10)
        nn = mp.log(K*P2/(K*P2-ow))/mp.log(G)
        c = int(mp.ceil(nn))
        need(.06 < nn - mp.floor(nn) < .94 and c < 12*(N-M))
        P = q.part(f'<p>After this, {who} pays ${q.g("P2", P2, T3(P2))}$ euros at the end of each month instead of $P$ euros. The last payment may be smaller. Find the number of further payments needed to pay back the loan.</p>', 4).ans('value', sp.Integer(c), str(c))
        P.step(rf'${dots(ow, 9)}\times {gt}^n-{K}\times {T3(P2)}\left({gt}^n-1\right)=0$', 'M1A1', (ow*G**nn, K*P2*(G**nn-1))).step(f'$n={dots(nn)}$', 'A1').step(f'${c}$ payments', 'A1').slip(sp.Integer(c-1), 'Round up: the loan is not finished after the smaller number of payments.').note('Use the formula again with the amount still owed as the new loan. Round up, because a smaller last payment is still a payment.', 'Finance → solve for N.')
    elif route == 'savings':
        i, K = r.choice([('2', 51), ('2.5', 41), ('4', 26), ('5', 21)])
        g = 1 + R(i)/100
        gt = dec(g)
        G = F_(g)
        D = r.int(8, 40)*50
        X = r.int(4, 30)*50
        c = r.int(2, 14)*10
        A = lambda s: D*K*(G**s - 1)
        Bf = lambda s: mp.mpf(s)*(2*X + (s-1)*c)/2
        k = next((s for s in range(1, 60) if Bf(s) > A(s)), 0)
        need(X < D*.85 and 5 <= k <= 35 and all(Bf(s) > A(s) for s in range(k, k+8)))
        need(abs(Bf(k)/A(k)-1) > .0015 and abs(Bf(k-1)/A(k-1)-1) > .0015)
        n1 = r.int(6, 20)
        need(n1 != k)
        w1, w2 = r.choice([('Iris', 'Hugo'), ('Clara', 'Nico'), ('Laura', 'Omar')])
        q.stem = (f'<p>{w1} and {w2} each start to save money.</p><p>At the start of each year, {w1} pays ${q.g("D", D, T3(D))}$ euros into an account that earns interest at a rate of ${q.g("i", i)}\\%$ per year, compounded annually.</p>'
                  f'<p>{w2} keeps the money in a box and earns no interest. {w2} puts in ${q.g("X", X, T3(X))}$ euros at the start of the first year, and each year puts in ${q.g("c", c)}$ euros more than in the year before.</p>')
        P = q.part(f'<p>Show that, at the end of $n$ years, {w1} has ${q.g("Kd", D*K, T3(D*K))}\\left({q.g("g", g, gt)}^n-{S("1")}\\right)$ euros.</p>', 4).proof()
        P.step(rf'the first payment grows to ${T3(D)}\times {gt}^n$ and the last one to ${T3(D)}\times {gt}$', 'M1').step(rf'the total is ${T3(D)}\left({gt}+{gt}^2+\ldots+{gt}^n\right)$', 'A1').step(rf'uses the sum of a geometric series: $\frac{{{T3(D)}\times {gt}\left({gt}^n-1\right)}}{{{gt}-1}}$', 'M1').step(rf'$\frac{{{T3(D)}\times {gt}}}{{{gt}-1}}={T3(D*K)}$', 'A1', (D*g/(g-1), D*K)).step(rf'${T3(D*K)}\left({gt}^n-1\right)$', 'AG')
        P.note('Write what each payment is worth at the end of year n. The first term of the series is the last payment with one year of interest.')
        P = q.part(f'<p>Find the amount that {w1} has at the end of ${q.g("n1", n1)}$ years.</p>', 1).ans('value', A(n1), money(A(n1)), sf=True).step(f'$={money(A(n1), True)}$ (euros)'.replace('$=', 'amount $=', 1), 'A1').note('Substitute into the result of part (a).')
        n_ = sp.Symbol('n')
        B = n_*(2*X + (n_-1)*c)/2
        need((2*X - c) % 2 == 0)
        Bt = rf'{cf_(R(c, 2))}n^2{signed(R(2*X-c, 2)) if abs(R(2*X-c, 2)) != 1 else "+"}n'
        need(2*X - c != 0)
        P = q.part(f'<p>Find an expression for the total amount that {w2} has at the end of $n$ years. Give your answer in the form $pn^{S("2")}+qn$, where $p,\\,q\\in\\mathbb{{Z}}$.</p>', 3).ans('expr', sp.expand(B), Bt)
        P.step('recognises the sum of an arithmetic sequence', 'M1').step(rf'$\frac{{n}}{{2}}\left(2\times {T3(X)}+{c}\left(n-1\right)\right)$', 'A1', (sp.expand(n_*(2*X+c*(n_-1))/2), sp.expand(B))).step(f'${Bt}$', 'A1').note('Equal increases make an arithmetic sequence. The total is its sum, not its nth term.')
        P = q.part(f'<p>Find the least number of complete years after which {w2} has more money than {w1}.</p>', 3).ans('value', sp.Integer(k), f'n={k}')
        P.step(rf'${Bt}{GT}{T3(D*K)}\left({gt}^n-1\right)$', 'M1').step(f'after ${k-1}$ years the amounts are ${money(Bf(k-1))}$ and ${money(A(k-1))}$; after ${k}$ years they are ${money(Bf(k))}$ and ${money(A(k))}$', 'A1').step(f'$n={k}$', 'A1').note('Compare the two amounts in a table of values and find the first year in which the order changes.', 'Sequences or Grapher → Table. Check the row before your answer as well.')
        goal = int(mp.ceil(A(n1)*mp.mpf(r.int(108, 135))/100/100)*100)
        W = lambda s: D*(1+s)*((1+s)**n1-1)/s
        ir = root(lambda s: W(s)-goal, F_(R(i))/100, mp.mpf('.6'))
        P = q.part(f'<p>Find the annual interest rate that {w1} would need in order to have ${q.g("goal", goal, T3(goal))}$ euros at the end of ${q.g("n1", n1)}$ years.</p>', 3).ans('value', 100*ir, sf3(100*ir) + r'\%', sf=True)
        P.step(rf'attempt to form an equation with multiplier $x$: $\frac{{{T3(D)}x\left(x^{{{n1}}}-1\right)}}{{x-1}}={T3(goal)}$', 'M1').step(f'$x={dots(1+ir)}$', 'A1', (W(ir), goal)).step(f'rate ${sf3(100*ir)}\\%$ &nbsp; $({dots(100*ir)}\\%)$', 'A1').note('Go back to the geometric series with an unknown multiplier. Solve graphically, then turn the multiplier into a percentage.', 'Finance → solve for the rate, with payments at the beginning of each period.')
        inf = r.choice(['1.5', '1.8', '2.1', '2.4', '3.2', '3.5'])
        rv = A(n1)/(1+F_(R(inf))/100)**n1
        P = q.part(f'<p>During these ${q.g("n1", n1)}$ years, prices increase by ${q.g("inf", inf)}\\%$ per year. Find the real value, in terms of prices at the start of the first year, of the amount that {w1} has at the end of ${q.g("n1", n1)}$ years in part (b).</p>', 2).ans('value', rv, money(rv), sf=True)
        P.step(rf'$\frac{{{money(A(n1))}}}{{{dec(1+R(inf)/100)}^{{{n1}}}}}$', 'M1', abs(cents(A(n1))/(1+F_(R(inf))/100)**n1 - rv) < .01).step(f'$={money(rv, True)}$ (euros)', 'A1').note('Divide by the growth of prices over the same number of years. This gives what the money could have bought at the start.')
    else:
        V0 = r.int(16, 90)*1000
        d = r.int(14, 28)
        m0 = r.int(6, 24)*100
        gp = r.int(18, 38)
        need(.02 < m0/V0 < .09)
        dv, gm = 1 - R(d, 100), 1 + R(gp, 100)
        dF, gF = F_(dv), F_(gm)
        V = lambda s: V0*dF**s
        M = lambda s: m0*(gF**s-1)/(gF-1)
        C = lambda s: V0 - V(s) + M(s)
        avg = lambda s: C(s)/s
        kbest = min(range(1, 40), key=avg)
        need(3 <= kbest <= 14 and min(avg(kbest-1), avg(kbest+1))/avg(kbest) > 1.0008)
        thing, who = r.choice([('a delivery van', 'A bakery'), ('a tractor', 'A farm'), ('a printing machine', 'A small company'), ('a minibus', 'A hotel')])
        th_ = thing.split(' ', 1)[1]
        q.stem = (f'<p>{who} buys {thing} for ${q.g("V0", V0, T3(V0))}$ euros. The value of the {th_} decreases by ${q.g("d", d)}\\%$ each year.</p>'
                  f'<p>Maintenance costs ${q.g("m0", m0, T3(m0))}$ euros in the first year. Each year, the cost of maintenance is ${q.g("gp", gp)}\\%$ more than in the year before.</p>')
        n1 = r.int(3, 9)
        P = q.part(f'<p>Find the value of the {th_} after ${q.g("n1", n1)}$ years.</p>', 2).ans('value', V(n1), money(V(n1)), sf=True).step(rf'${T3(V0)}\times {dec(dv)}^{{{n1}}}$', '(M1)').step(f'$={money(V(n1), True)}$ (euros)', 'A1').slip(V0*(1-F_(d)*n1/100), 'The decrease is a percentage of the current value, so it is not the same amount each year.').note('Multiply by the same factor each year: 1 minus the percentage as a decimal.')
        fc = R(r.int(12, 40), 100)
        lim = int(V0*fc)
        nl = mp.log(mp.mpf(lim)/V0)/mp.log(dF)
        kl = int(mp.ceil(nl))
        need(.05 < nl - mp.floor(nl) < .95 and kl != n1)
        P = q.part(f'<p>Find the least number of complete years after which the value of the {th_} is less than ${q.g("lim", lim, T3(lim))}$ euros.</p>', 3).ans('value', sp.Integer(kl), f'n={kl}').step(rf'${T3(V0)}\times {dec(dv)}^n{LT}{T3(lim)}$', 'M1').step(f'$n{GT}{dots(nl)}$', 'A1', (V0*dF**nl, lim)).step(f'$n={kl}$', 'A1').note('Solve the equation, then round up to a complete number of years.', 'Grapher or Equations → solver.')
        co = R(m0)/(gm-1)
        n2 = r.int(4, 12)
        The = 'The ' + who.split(' ', 1)[1]
        P = q.part(f'<p>Find the total cost of maintenance for the first ${q.g("n2", n2)}$ years.</p>', 3).ans('value', M(n2), money(M(n2)), sf=True).step('recognises a geometric series', '(M1)').step(rf'$\frac{{{T3(m0)}\left({dec(gm)}^{{{n2}}}-1\right)}}{{{dec(gm)}-1}}$', 'A1', (m0*(gF**n2-1)/(gF-1), M(n2))).step(f'$={money(M(n2), True)}$ (euros)', 'A1').slip(m0*gF**(n2-1), 'That is the cost in the last year only.').note('Each cost is a fixed multiple of the one before, so the total is the sum of a geometric series.')
        P = q.part(f'<p>{The} sells the {th_} for its value after ${q.g("n2", n2)}$ years. The total cost of owning it is the price paid, minus the money received from the sale, plus the total cost of maintenance.</p><p>Find the total cost of owning the {th_} for ${q.g("n2", n2)}$ years, and hence the mean cost per year.</p>', 3)
        P.ans('value', C(n2), money(C(n2)), sf=True, names=('total cost',)).ans('value', avg(n2), money(avg(n2)), sf=True, names=('mean cost per year',))
        P.step(rf'${T3(V0)}-{money(V(n2))}+{money(M(n2))}$', 'M1').step(f'total cost $={money(C(n2), True)}$ (euros)', 'A1').step(f'mean cost per year $={money(avg(n2), True)}$ (euros)', 'A1').note('Follow the definition in the question. The value at the time of the sale comes from the same model as in part (a).')
        P = q.part(f'<p>Suppose instead that {The.lower()} sells the {th_} for its value after $n$ complete years, and that the total cost is calculated in the same way.</p><p>Find the value of $n$ for which the mean cost per year is least, and find this least mean cost.</p>', 4).ans('value', sp.Integer(kbest), f'n={kbest}', names=('n',)).ans('value', avg(kbest), money(avg(kbest)), sf=True, names=('least mean cost',))
        P.step(r'attempt to write the mean cost per year as a function of $n$, or to make a table of values', 'M1').step(f'values near the minimum: ${money(avg(kbest-1))}$ for $n={kbest-1}$ and ${money(avg(kbest+1))}$ for $n={kbest+1}$', 'A1').step(f'$n={kbest}$', 'A1').step(f'least mean cost $={money(avg(kbest), True)}$ (euros)', 'A1')
        P.note('Enter the whole expression as a function of n and look at the table. Check the values on both sides of the smallest one.', 'Grapher → Table with step 1.')
        P = q.part(f'<p>Explain why the mean cost per year increases when the {th_} is kept for a long time.</p>', 1).proof().step(f'the value of the {th_} falls by less each year, but the cost of maintenance grows exponentially and becomes larger than the mean', 'R1').note('Think about which part of the cost becomes small and which part keeps growing.')
