import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_statistics import back, F_, inv, bpmf, btail
from .e_geometry import co
from .i_calculator import dstr
from .j_calculator import L1, br, fr, LT, GT, Phi
from .k_exact import R, pi, x, y, n, k, t, cf

Pr = r'\mathrm{P}'
h_ = sp.Symbol('h')
ap = lambda v: approx(v)
d_ = lambda v: dots(v)


@family('calc.implicit_study', 'Implicit curves and related rates in depth', {'closed_curve': ['AHL5.14', 'SL5.4', 'AHL2.15'], 'cone_tank': ['AHL5.14', 'SL3.1', 'SL5.1'], 'camera': ['AHL5.14', 'AHL5.15', 'SL5.7', 'SL3.2']}, (2,), 'B', {'closed_curve': 4, 'cone_tank': 3, 'camera': 4}, points='PQO')
def implicit_study(q, r, route):
    if route == 'closed_curve':
        b, c, K = r.choice([-3, -2, -1, 1, 2, 3]), r.int(1, 5), r.int(6, 60)
        need(4*c > b*b and (b, c) != (2, 1))
        C = lin([(1, 'x^2'), (b, 'xy'), (c, 'y^2')])
        q.stem = T('<p>A curve has equation $§=§$.</p>', q.g('C', x**2+b*x*y+c*y**2, C), q.g('K', K))
        num, den = lin([(2, 'x'), (b, 'y')]), lin([(b, 'x'), (2*c, 'y')])
        q.part(r'<p>Show that $\dfrac{\mathrm{d}y}{\mathrm{d}x}=§$.</p>'.replace('§', q.g('d', -(2*x+b*y)/(b*x+2*c*y), rf'-\frac{{{num}}}{{{den}}}')), 4).proof().step('attempt to use implicit differentiation', 'M1').step(rf'$2x{signed(b) if abs(b) > 1 else "+" if b > 0 else "-"}\left(y+x\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}\right)+{2*c}y\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=0$', 'A1A1').step(rf'$\left({den}\right)\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=-\left({num}\right)$', 'M1').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}x}}=-\frac{{{num}}}{{{den}}}$', 'AG').note('Use the product rule on the term with xy. Then collect the terms with dy/dx.')
        yy = mp.sqrt(mp.mpf(4*K)/(4*c-b*b))
        xx = -mp.mpf(b)*yy/2
        P = q.part('<p>Find the coordinates of the two points on the curve where the tangent is parallel to the $x$-axis.</p>', 4).ans('tuple', (xx, yy), rf'({sf3(xx)},\,{sf3(yy)})', sf=True, names=('x (upper point)', 'y (upper point)')).ans('tuple', (-xx, -yy), rf'({sf3(-xx)},\,{sf3(-yy)})', sf=True, names=('x (lower point)', 'y (lower point)'))
        P.step(f'${num}=0$', 'M1').step(rf'attempt to substitute $x={tx(-R(b, 2)) if abs(R(b, 2)) != 1 else "-" if b > 0 else ""}y$ into the equation of the curve', 'M1').step(rf'$({sf3(xx)},\,{sf3(yy)})$', 'A1').step(rf'$({sf3(-xx)},\,{sf3(-yy)})$', 'A1').note('The numerator of the derivative is zero there. The points must also lie on the curve.', 'Equations → solve for y after the substitution.')
        p = r.nz(-6, 6)
        disc = b*b*p*p-4*c*(p*p-K)
        need(disc > 0)
        yq = (-b*p+mp.sqrt(disc))/(2*c)
        need(p*p < K and yq > .2)
        P = q.part(T('<p>The point $P$ lies on the curve and has coordinates $(§,\\,w)$, where $w>0$. Find the value of $w$.</p>', q.g('p', p)), 2).ans('value', yq, f'w={sf3(yq)}', sf=True).step(f'${lin([(c, "w^2"), (b*p, "w"), (p*p-K, "")])}=0$', '(M1)', (c*yq**2+b*p*yq+p*p-K, 0)).step(f'$w={ap(yq)}$', 'A1').note('Put the value of x into the equation of the curve and keep the positive solution.', 'Equations → polynomial of degree 2.')
        gr = -(2*p+b*yq)/(b*p+2*c*yq)
        gb = -(2*p+b*back(yq))/(b*p+2*c*back(yq))
        need(.05 < abs(gr) < 20)
        P = q.part('<p>Find the gradient of the normal to the curve at $P$.</p>', 3).ans('value', -1/gr, sf=True, band=-1/gb).step('attempt to substitute the coordinates of $P$ into the derivative', 'M1').step(rf'gradient of the tangent: ${d_(gr)}$', '(A1)').step(f'${ap(-1/gr)}$', 'A1').slip(gr, 'This is the gradient of the tangent, not of the normal.').note('Find the gradient of the tangent first. The two gradients have product −1.')
        v = r.choice(['0.2', '0.3', '0.4', '0.5', '0.6', '0.8', '1.5', '2'])
        P = q.part(T(r'<p>A point $Q$ moves along the curve. When $Q$ is at $P$, its $x$-coordinate is increasing at a rate of $§$ units per second. Find the rate at which the distance $OQ$ is changing at this moment, where $O$ is the origin.</p>', q.g('v', v)), 5)
        v = mp.mpf(v)
        D = mp.hypot(p, yq)
        rt = (p*v+yq*gr*v)/D
        need(abs(rt) > .02)
        P.ans('value', rt, sf=True, band=(p*v+back(yq)*gb*v)/mp.hypot(p, back(yq))).step(r'$\frac{\mathrm{d}y}{\mathrm{d}t}=\frac{\mathrm{d}y}{\mathrm{d}x}\times\frac{\mathrm{d}x}{\mathrm{d}t}$', 'M1').step(rf'$\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}t}}={d_(gr*v)}$', 'A1').step(r'$D^2=x^2+y^2$, so $D\frac{\mathrm{d}D}{\mathrm{d}t}=x\frac{\mathrm{d}x}{\mathrm{d}t}+y\frac{\mathrm{d}y}{\mathrm{d}t}$', 'M1').step(f'$D={d_(D)}$', '(A1)').step(rf'$\frac{{\mathrm{{d}}D}}{{\mathrm{{d}}t}}={ap(rt)}$ units per second', 'A1').note('First find how fast y changes. Then differentiate the square of the distance with respect to time.')
    elif route == 'cone_tank':
        Ra, H, a = r.int(3, 20)*10, r.int(6, 30)*10, r.int(4, 60)*100
        need(Ra < H < 4*Ra and Ra % H)
        q.stem = T('<p>A water tank has the shape of a cone with its vertex at the bottom. The radius of the top is $§$ cm and the height is $§$ cm. The tank is empty at first. Water flows into it at a constant rate of $§$ cm<sup>3</sup> per second. After $t$ seconds the depth of the water is $h$ cm and its volume is $V$ cm<sup>3</sup>.</p>', q.g('R', Ra), q.g('H', H), q.g('a', a))
        q.figure = Plane(230, 190).seg((-3, 5), (3, 5)).seg((-3, 5), (0, 0)).seg((3, 5), (0, 0)).seg((-1.8, 3), (1.8, 3)).seg((0, 0), (0, 3), dash=True).text((0.05, 1.7), 'h', 9, 0, it=True).seg((0, 5), (3, 5)).text((1.5, 5), str(Ra), 0, -9).svg()
        q.stem += '{FIG}'
        ra = R(Ra, H)
        f = ra**2/3
        q.part(r'<p>Show that $V=§$.</p>'.replace('§', q.g('V', pi*f*h_**3, rf'\frac{{{f.p if f.p > 1 else ""}\pi h^3}}{{{f.q}}}')), 3).proof().step(rf'attempt to use similar triangles: $\frac{{r}}{{h}}=\frac{{{Ra}}}{{{H}}}$', 'M1').step(rf'$r={tx(ra)}h$', 'A1', (ra, R(Ra, H))).step(rf'$V=\frac{{1}}{{3}}\pi\left({tx(ra)}h\right)^2h$', 'M1', (f, ra**2/3)).step(rf'$V=\frac{{{f.p if f.p > 1 else ""}\pi h^3}}{{{f.q}}}$', 'AG').note('The water also has the shape of a cone. Use similar triangles to write its radius in terms of its depth.')
        h0 = r.int(2, H//10-1)*10
        ff = F_(f)
        rt = a/(3*mp.pi*ff*h0**2)
        P = q.part(T('<p>Find the rate at which the depth is increasing when $h=§$.</p>', q.g('h0', h0)), 4).ans('value', rt, sf=True).step(rf'$\frac{{\mathrm{{d}}V}}{{\mathrm{{d}}h}}={"" if 3*f == 1 else tx(3*f)}\pi h^2$', 'A1').step(r'$\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}h}\times\frac{\mathrm{d}h}{\mathrm{d}t}$', 'M1').step(rf'${a}={d_(3*mp.pi*ff*h0**2)}\times\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', 'A1').step(rf'${ap(rt)}$ cm per second', 'A1').note('Differentiate V with respect to h, then use the chain rule.')
        T0 = mp.pi*ff*h0**3/a
        P = q.part(T('<p>Find the time that the water takes to reach a depth of $§$ cm.</p>', q.g('h0', h0)), 2).ans('value', T0, sf=True).step(rf'volume ${d_(mp.pi*ff*h0**3)}$, divided by ${a}$', '(M1)').step(f'${ap(T0)}$ seconds', 'A1').note('The flow is constant, so divide the volume by the rate.')
        sl = mp.sqrt(F_(ra)**2+1)
        ds = 2*mp.pi*F_(ra)*sl*h0*rt
        P = q.part(T('<p>The water touches an area of $A$ cm<sup>2</sup> of the curved surface of the tank. Find the rate at which $A$ is increasing when $h=§$.</p>', q.g('h0', h0)), 4).ans('value', ds, sf=True, band=2*mp.pi*F_(ra)*sl*h0*back(rt)).step(r'$A=\pi rl$, with $l=\sqrt{r^2+h^2}$', '(M1)').step(f'$A={d_(mp.pi*F_(ra)*sl)}\\,h^2$', 'A1').step(rf'$\frac{{\mathrm{{d}}A}}{{\mathrm{{d}}t}}={d_(2*mp.pi*F_(ra)*sl)}\,h\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', 'M1').step(rf'${ap(ds)}$ cm<sup>2</sup> per second', 'A1').note('Write the curved surface area of the water cone in terms of h only, and then differentiate with respect to time.')
        cc = r.int(20, 90)*5
        hs = (mp.mpf(a)/cc)**2
        need(h0 < hs < .97*H)
        P = q.part(T(r'<p>When the depth is $§$ cm, a tap at the bottom is opened. Water now flows out at $§\sqrt{h}$ cm<sup>3</sup> per second, and it still flows in at the same rate as before. Find the depth that the water approaches after a long time.</p>', q.g('h0', h0), q.g('cc', cc)), 3).ans('value', hs, sf=True).step(r'recognises that the depth stops changing when the two rates are equal', 'R1').step(rf'${cc}\sqrt{{h}}={a}$', 'M1', (cc*mp.sqrt(hs), a)).step(f'$h={ap(hs)}$', 'A1').note('In the long run the water flows out as fast as it flows in.')
    else:
        d, a = r.int(5, 40)*10, r.choice(['1.5', '2', '2.5', '3', '3.5', '4', '4.5', '5', '6'])
        A = mp.mpf(a)
        ob = r.choice(['drone', 'balloon', 'rocket', 'model aircraft'])
        t1 = r.int(4, 14)
        q.stem = T(r'<p>A § rises vertically from a point $O$ on horizontal ground. After $t$ seconds its height is $§t^2$ metres. A camera on the ground, $§$ metres from $O$, follows it. The angle of elevation of the camera is $\theta$ radians.</p>', ob, q.g('a', a), q.g('d', d))
        q.figure = Plane(240, 170).seg((0, 0), (5, 0)).seg((5, 0), (5, 3.4)).seg((0, 0), (5, 3.4)).dot((5, 3.4)).dot((5, 0)).text((5, 0), 'O', 9, 8).text((2.5, 0), str(d), 0, 14).text((.95, .28), 'θ', 0, 0, it=True).svg()
        q.stem += '{FIG}'
        th = lambda s: mp.atan(A*s*s/d)
        w = lambda s: 2*A*d*s/(d*d+A*A*s**4)
        a2, ad = R(a)**2, 2*R(a)*d
        q.part(r'<p>Show that $\dfrac{\mathrm{d}\theta}{\mathrm{d}t}=§$.</p>'.replace('§', q.g('w', ad*t/(d*d+a2*t**4), rf'\frac{{{dstr(ad)}t}}{{{d*d}+{dstr(a2)}t^4}}')), 4).proof().step(rf'$\theta=\arctan\left(\frac{{{a}t^2}}{{{d}}}\right)$', 'M1').step(rf'$\frac{{\mathrm{{d}}\theta}}{{\mathrm{{d}}t}}=\frac{{1}}{{1+\left(\frac{{{a}t^2}}{{{d}}}\right)^2}}\times\frac{{{dstr(2*R(a))}t}}{{{d}}}$', 'A1A1').step(rf'attempt to multiply the numerator and the denominator by ${d}^2$', 'M1').step(rf'$\frac{{\mathrm{{d}}\theta}}{{\mathrm{{d}}t}}=\frac{{{dstr(ad)}t}}{{{d*d}+{dstr(a2)}t^4}}$', 'AG').note('Write the angle with arctan and use the chain rule.')
        P = q.part(T('<p>Find the rate of change of the angle when $t=§$.</p>', q.g('t1', t1)), 2).ans('value', w(t1), sf=True).step(f'attempt to substitute $t={t1}$', '(M1)').step(f'${ap(w(t1))}$ radians per second', 'A1').note('Put the time into the result of part (a).')
        tm = mp.root(mp.mpf(d*d)/(3*A*A), 4)
        need(1 < tm and abs(tm-t1) > .3)
        P = q.part('<p>Find the time at which the angle is increasing most quickly, and the value of $\\theta$ at this time.</p>', 4).ans('value', tm, f't={sf3(tm)}', sf=True, names=('time',)).ans('value', th(tm), rf'\theta={sf3(th(tm))}', sf=True, names=('angle',), band=th(back(tm))).step(r'attempt to find the maximum of $\frac{\mathrm{d}\theta}{\mathrm{d}t}$', 'M1').step(f'$t={ap(tm)}$', 'A1').step(rf'attempt to substitute this value: $\arctan\left(\frac{{{a}t^2}}{{{d}}}\right)$', 'M1').step(rf'$\theta={ap(th(tm))}$', 'A1').note('Draw the graph of the rate, not of the angle, and find its maximum.', 'Functions → graph → Calculate → Maximum.')
        dist = mp.sqrt(d*d+A*A*mp.mpf(t1)**4)
        hd = 2*A*A*mp.mpf(t1)**3/dist
        P = q.part(T(f'<p>Find the rate at which the distance between the camera and the {ob} is increasing when $t=§$.</p>', q.g('t1', t1)), 3).ans('value', hd, sf=True).step(rf'$D=\sqrt{{{d*d}+{dstr(a2)}t^4}}$', 'A1').step(rf"attempt to find $D'({t1})$", 'M1').step(f'${ap(hd)}$ metres per second', 'A1').note('Use Pythagoras for the distance. Then find the derivative at the given time.', 'Calculation → diff(D, t, value).')
        al = r.choice(['0.8', '0.9', '1.1', '1.2', '1.3', '1.4'])
        ta = mp.sqrt(d*mp.tan(mp.mpf(al))/A)
        P = q.part(T(r'<p>The camera can turn only until $\theta=§$. Find how long it can follow the '+ob+', starting from $t=0$.</p>', q.g('al', al)), 2).ans('value', ta, sf=True).step(rf'$\frac{{{a}t^2}}{{{d}}}=\tan {al}$', '(M1)', (A*ta**2/d, mp.tan(mp.mpf(al)))).step(f'$t={ap(ta)}$', 'A1').note('Use the tangent of the largest angle to find the height, and then the time.', 'Set the angle unit to radians.')


@family('stat.mixed_study', 'Combined probability models in depth', {'quality': ['SL4.12', 'SL4.9', 'SL4.8', 'SL4.6'], 'two_machines': ['SL4.9', 'AHL4.13', 'SL4.8', 'SL4.6'], 'screening': ['AHL4.13', 'SL4.6', 'SL4.8']}, (2,), 'B', {'quality': 4, 'two_machines': 4, 'screening': 4}, points='')
def mixed_study(q, r, route):
    if route == 'quality':
        obj, one, unit, lo, hi, sc = r.choice([('The masses, $X$ grams, of the loaves made by a bakery', 'loaf', 'g', 760, 840, 10), ('The lengths, $X$ mm, of the screws made in a factory', 'screw', 'mm', 47, 53, 1), ('The volumes, $X$ ml, of the bottles filled by a machine', 'bottle', 'ml', 490, 515, 2), ('The diameters, $X$ mm, of the apples from an orchard', 'apple', 'mm', 65, 85, 2)])
        a, b = lo+sc*r.int(0, 2), hi-sc*r.int(0, 2)
        p1, p2 = r.choice(['3', '4', '5', '6', '7', '8', '9', '10', '12']), r.choice(['3', '4', '5', '6', '7', '8', '9', '10', '12'])
        need(p1 != p2)
        many = {'loaf': 'loaves'}.get(one, one+'s')
        z1, z2 = inv(F_(R(p1))/100), inv(1-F_(R(p2))/100)
        sd = (b-a)/(z2-z1)
        mu = a-z1*sd
        q.stem = T('<p>§ are normally distributed with mean $\\mu$ and standard deviation $\\sigma$. It is known that $§\\%$ of the values are less than $§$ and $§\\%$ of the values are greater than $§$.</p>', obj, q.g('p1', p1), q.g('a', a), q.g('p2', p2), q.g('b', b))
        P = q.part(r'<p>Find the value of $\mu$ and the value of $\sigma$.</p>', 5).ans('value', mu, rf'\mu={sf3(mu)}', sf=True, names=('mean',)).ans('value', sd, rf'\sigma={sf3(sd)}', sf=True, names=('standard deviation',))
        P.step(rf'$z_1={d_(z1)}$ and $z_2={d_(z2)}$', '(A1)').step(rf'$\frac{{{a}-\mu}}{{\sigma}}={d_(z1)}$ and $\frac{{{b}-\mu}}{{\sigma}}={d_(z2)}$', 'M1A1', ((a-mu)/sd, z1), ((b-mu)/sd, z2)).step(rf'$\mu={ap(mu)}$', 'A1').step(rf'$\sigma={ap(sd)}$', 'A1').note('Turn each percentage into a standardised value. Then solve two linear equations.', 'Distributions → Normal with mean 0 and standard deviation 1. Then Equations → system.')
        need(abs(mu-(a+b)/2) > .05)
        m = 1-(F_(R(p1))+F_(R(p2)))/100
        N = r.choice([8, 10, 12, 15, 20])
        kk = r.int(int(N*m)-1, N-1)
        tl = btail(N, m, kk)
        need(.1 < tl < .97)
        P = q.part(T(f'<p>{"An" if one[0] in "aeiou" else "A"} {one} is accepted if $§\\leq X\\leq§$. A sample of $§$ {many} is chosen at random. Find the probability that at least $§$ of them are accepted.</p>', q.g('a', a), q.g('b', b), q.g('N', N), q.g('kk', kk)), 4).ans('value', tl, sf=True).step(f'probability of being accepted: ${dstr((R(100)-R(p1)-R(p2))/100)}$', 'A1').step(f'recognises a binomial distribution with $n={N}$', '(M1)').step(rf'${Pr}(Y\geq{kk})$', '(M1)').step(f'${ap(tl)}$', 'A1').note('The two given percentages tell you how many are rejected. Then use the binomial distribution.', 'Distributions → Binomial → right tail.')
        al = m**N
        P = q.part(T('<p>Given that at least $§$ of the $§$ are accepted, find the probability that all of them are accepted.</p>', q.g('kk', kk), q.g('N', N)), 3).ans('value', al/tl, sf=True, band=back(al)/back(tl)).step(rf'$\frac{{{Pr}(Y={N})}}{{{Pr}(Y\geq{kk})}}$', 'M1').step(rf'$\frac{{{d_(al)}}}{{{d_(tl)}}}$', 'A1', (al/tl, al/tl)).step(f'${ap(al/tl)}$', 'A1').note('If all are accepted, then the condition is also true, so the numerator is just this probability.')
        g = r.choice(['0.9', '0.95', '0.99', '0.98', '0.8'])
        ns = mp.log(1-mp.mpf(g))/mp.log(m)
        M = int(mp.ceil(ns))
        need(.02 < ns-mp.floor(ns) < .98)
        P = q.part(T(f'<p>Find the least number of {many} that must be checked so that the probability of finding at least one {one} that is not accepted is greater than $§$.</p>', q.g('g', g)), 3).ans('value', sp.Integer(M)).step(f'$1-{dstr((R(100)-R(p1)-R(p2))/100)}^n>{g}$', 'M1').step(f'$n>{d_(ns)}$', '(A1)', (m**ns, 1-mp.mpf(g))).step(f'$n={M}$', 'A1').note('Use the complement: none of them is rejected. Round up.', 'You can also use a table of values.')
    elif route == 'two_machines':
        ob, unit = r.choice([('bags of flour', 'g'), ('packets of tea', 'g'), ('jars of honey', 'g'), ('boxes of cereal', 'g')])
        sh = r.choice([30, 35, 40, 45, 55, 60, 65, 70])
        m1 = r.int(10, 60)*10+r.int(1, 6)
        m2, s1, s2 = m1+r.int(3, 9), r.int(3, 7), r.int(3, 7)
        c = m1-r.int(1, 5)
        a_, b_ = mp.mpf(sh)/100, 1-mp.mpf(sh)/100
        p1, p2 = Phi(mp.mpf(c-m1)/s1), Phi(mp.mpf(c-m2)/s2)
        tot = a_*p1+b_*p2
        need(.04 < tot < .4 and s1 != s2 and p2 > .004)
        q.stem = T(f'<p>Two machines, A and B, fill {ob}. Machine A fills $§\\%$ of them and machine B fills the rest. The masses from machine A are normally distributed with mean $§$ {unit} and standard deviation $§$ {unit}. The masses from machine B are normally distributed with mean $§$ {unit} and standard deviation $§$ {unit}. An item is <b>light</b> if its mass is less than $§$ {unit}.</p>', q.g('sh', sh), q.g('m1', m1), q.g('s1', s1), q.g('m2', m2), q.g('s2', s2), q.g('c', c))
        P = q.part('<p>Find the probability that an item chosen at random is light.</p>', 4).ans('value', tot, sf=True).step(f'${d_(p1)}$ for machine A', 'A1').step(f'${d_(p2)}$ for machine B', 'A1').step(rf'${dstr(R(sh, 100))}\times{d_(p1)}+{dstr(R(100-sh, 100))}\times{d_(p2)}$', 'M1', (tot, tot)).step(f'${ap(tot)}$', 'A1').note('Find the probability for each machine. Then combine them with the shares of the two machines.', 'Distributions → Normal → left tail.')
        P = q.part('<p>Given that an item is light, find the probability that it was filled by machine B.</p>', 2).ans('value', b_*p2/tot, sf=True, band=b_*back(p2)/back(tot)).step(rf'$\frac{{{dstr(R(100-sh, 100))}\times{d_(p2)}}}{{{d_(tot)}}}$', 'M1', (b_*p2/tot, b_*p2/tot)).step(f'${ap(b_*p2/tot)}$', 'A1').note('Divide the part from machine B by the total probability from part (a).')
        N = r.int(10, 40)
        kk = r.int(1, 5)
        tl = 1-btail(N, tot, kk+1)
        need(.08 < tl < .95)
        P = q.part(T('<p>A shop buys $§$ of these items. Find the probability that at most $§$ of them are light.</p>', q.g('N', N), q.g('kk', kk)), 3).ans('value', tl, sf=True, band=1-btail(N, back(tot), kk+1)).step(f'recognises a binomial distribution with $n={N}$ and $p={d_(tot)}$', '(M1)').step(rf'${Pr}(Y\leq{kk})$', '(M1)').step(f'${ap(tl)}$', 'A1').note('Each item is light or not light, with the probability from part (a).', 'Distributions → Binomial → left tail.')
        w = r.choice([1, 2, 3, 4])
        P = q.part(T(f'<p>The mean of machine A is now increased to $m$ {unit}, and its standard deviation does not change. Machine B stays the same. Find the value of $m$ for which $§\\%$ of all items are light.</p>', q.g('w', w)), 5)
        need(mp.mpf(w)/100 > b_*p2*1.1 and mp.mpf(w)/100 < tot*.8)
        pn = (mp.mpf(w)/100-b_*p2)/a_
        zz = inv(pn)
        mm = c-zz*s1
        P.ans('value', mm, f'm={sf3(mm)}', sf=True).step(rf'${dstr(R(sh, 100))}p+{dstr(R(100-sh, 100))}\times{d_(p2)}={dstr(R(w, 100))}$', 'M1', (a_*pn+b_*p2, mp.mpf(w)/100)).step(f'$p={d_(pn)}$', 'A1').step(f'$z={d_(zz)}$', '(A1)').step(rf'$\frac{{{c}-m}}{{{s1}}}={d_(zz)}$', 'M1', ((c-mm)/s1, zz)).step(f'$m={ap(mm)}$', 'A1').note('Find the probability that machine A must have. Then work backwards from this probability to the mean.')
    else:
        ill, grp = r.choice([('a virus', 'people'), ('a parasite', 'sheep'), ('a plant disease', 'trees'), ('an infection', 'cows')])
        one = {'people': 'person', 'sheep': 'sheep', 'trees': 'tree', 'cows': 'cow'}[grp]
        p, s, f = r.choice(['2', '3', '4', '5', '6', '8']), r.choice(['90', '92', '94', '95', '96', '97', '98']), r.choice(['3', '4', '5', '6', '7', '8', '10'])
        pp, ss, ff = [mp.mpf(v)/100 for v in (p, s, f)]
        tot = pp*ss+(1-pp)*ff
        q.stem = T(f'<p>In a large population, $§\\%$ of the {grp} have {ill}. A test is positive for $§\\%$ of the {grp} that have {ill}. It is also positive for $§\\%$ of the {grp} that do not have {ill}.</p>', q.g('p', p), q.g('s', s), q.g('f', f))
        dc = lambda v: dstr(R(v)/100)
        P = q.part(f'<p>Find the probability that the test is positive for a {one} chosen at random.</p>', 2).ans('value', tot, sf=True).step(rf'${dc(p)}\times{dc(s)}+{dc(100-R(p))}\times{dc(f)}$', 'M1', (tot, tot)).step(f'${ap(tot)}$', 'A1').note('Draw a tree diagram and add the two branches that end in a positive test.')
        po = pp*ss/tot
        P = q.part(f'<p>The test is positive for a {one}. Find the probability that this {one} has {ill}.</p>', 2).ans('value', po, sf=True, band=pp*ss/back(tot)).step(rf'$\frac{{{dc(p)}\times{dc(s)}}}{{{d_(tot)}}}$', 'M1', (po, po)).step(f'${ap(po)}$', 'A1').note('Use Bayes’ theorem: divide the correct positive tests by all positive tests.')
        p2 = pp*ss**2/(pp*ss**2+(1-pp)*ff**2)
        P = q.part(f'<p>This {one} is tested again, and the second test is also positive. Assume that the results of the two tests are independent, both for {grp} that have {ill} and for {grp} that do not. Find the probability that this {one} has {ill}.</p>', 3).ans('value', p2, sf=True).step(rf'$\frac{{{dc(p)}\times{dc(s)}^2}}{{{dc(p)}\times{dc(s)}^2+{dc(100-R(p))}\times{dc(f)}^2}}$', 'M1A1', (p2, p2)).step(f'${ap(p2)}$', 'A1').note('Both tests must be positive, so each probability of a positive test is squared.')
        N = r.choice([20, 25, 30, 40, 50])
        kk = r.int(2, 6)
        tl = btail(N, tot, kk)
        need(.06 < tl < .95)
        P = q.part(T(f'<p>A random sample of $§$ {grp} is tested once. Find the probability that the test is positive for at least $§$ of them.</p>', q.g('N', N), q.g('kk', kk)), 3).ans('value', tl, sf=True, band=btail(N, back(tot), kk)).step(f'recognises a binomial distribution with $n={N}$ and $p={d_(tot)}$', '(M1)').step(rf'${Pr}(Y\geq{kk})$', '(M1)').step(f'${ap(tl)}$', 'A1').note('Use the probability from part (a) for each one.', 'Distributions → Binomial → right tail.')
        g = r.choice(['0.5', '0.6', '0.7', '0.75', '0.8', '0.9'])
        G = mp.mpf(g)
        u = G*ff/(ss*(1-G)+G*ff)
        need(u > pp*1.1)
        P = q.part(T(f'<p>In another population, a proportion $u$ of the {grp} have {ill}. When the test is positive for a {one} from this population, the probability that this {one} has {ill} is $§$. Find the value of $u$.</p>', q.g('g', g)), 4).ans('value', u, f'u={sf3(u)}', sf=True).step(rf'$\frac{{{dc(s)}u}}{{{dc(s)}u+{dc(f)}\left(1-u\right)}}={g}$', 'M1A1', (ss*u/(ss*u+ff*(1-u)), G)).step('attempt to solve the equation', '(M1)').step(f'$u={ap(u)}$', 'A1').note('Write the answer to part (b) again with u in place of the first percentage, and solve.', 'Equations → solver.')


@family('calc.volume_study', 'Volumes and filling in depth', {'bowl': ['AHL5.17', 'AHL5.14', 'SL2.2', 'SL5.11'], 'between_curves': ['AHL5.17', 'SL5.11', 'SL2.10', 'SL5.6'], 'sphere': ['AHL5.17', 'AHL5.14', 'SL3.1', 'SL2.10']}, (2,), 'B', {'bowl': 4, 'between_curves': 4, 'sphere': 5}, points='')
def volume_study(q, r, route):
    if route == 'bowl':
        c, w = r.int(3, 9), r.int(8, 20)
        H = mp.exp(mp.mpf(w)/c)-1
        need(4 < H < 25)
        ft = rf'\mathrm{{e}}^{{\frac{{x}}{{{c}}}}}-1'
        q.stem = T(r'<p>The curve $y=§$, for $0\leq x\leq§$, is rotated through $2\pi$ about the $y$-axis to form the inside of a bowl. All lengths are in centimetres.</p>', q.g('f', sp.exp(x/c)-1, ft), q.g('w', w))
        Hf = float(H)
        q.figure = Axes(-w*1.1, w*1.1, -Hf*.08, Hf*1.12, 260, 170).plot(lambda s: math.exp(abs(s)/c)-1, -w, w).svg()
        q.stem += '{FIG}'
        q.part(T(r'<p>Show that the volume of water in the bowl when the depth is $h$ cm is given by $V=§\pi\displaystyle\int_0^h\left(\ln(y+1)\right)^2\,\mathrm{d}y$.</p>', q.g('c2', c*c)), 3).proof().step(r'$V=\pi\int_0^h x^2\,\mathrm{d}y$', 'M1').step(rf'$\frac{{x}}{{{c}}}=\ln\left(y+1\right)$', 'M1').step(rf'$x^2={c*c}\left(\ln\left(y+1\right)\right)^2$', 'A1').step(rf'$V={c*c}\pi\int_0^h\left(\ln\left(y+1\right)\right)^2\,\mathrm{{d}}y$', 'AG').note('For a rotation about the y-axis, write x² in terms of y.')
        G = lambda s: (s+1)*mp.log(s+1)**2-2*(s+1)*mp.log(s+1)+2*s
        V = lambda s: c*c*mp.pi*G(s)
        P = q.part('<p>Find the volume of water in the bowl when it is full.</p>', 3).ans('value', V(H), sf=True, band=V(back(H))).step(rf'depth when full: ${d_(H)}$', 'A1').step('attempt to use this value as the upper limit', '(M1)').step(f'${ap(V(H))}$ cm<sup>3</sup>', 'A1').note('First find the height of the bowl. This is the value of y at the end of the curve.', 'Calculation → int(function, variable, 0, height).')
        hh = root(lambda s: V(s)-V(H)/2, H*.2, H)
        P = q.part('<p>Find the depth of the water when the bowl is half full.</p>', 3).ans('value', hh, sf=True).step(rf'${c*c}\pi\int_0^h\left(\ln\left(y+1\right)\right)^2\,\mathrm{{d}}y={d_(V(H)/2)}$', 'M1').step('attempt to solve the equation with technology', '(M1)').step(f'$h={ap(hh)}$', 'A1').slip(H/2, 'The bowl is wider at the top, so half of the volume is not at half of the depth.').note('Put the integral equal to half of the volume and solve for the upper limit.', 'Graph the integral as a function of h and find the intersection.')
        a = r.int(2, 30)*10
        h0 = r.int(2, int(H)-1)
        rt = a/(mp.pi*c*c*mp.log(h0+1)**2)
        P = q.part(T('<p>Water is poured into the empty bowl at $§$ cm<sup>3</sup> per second. Find the rate at which the depth is increasing when the depth is $§$ cm.</p>', q.g('a', a), q.g('h0', h0)), 4).ans('value', rt, sf=True).step(rf'$\frac{{\mathrm{{d}}V}}{{\mathrm{{d}}h}}={c*c}\pi\left(\ln\left(h+1\right)\right)^2$', 'M1A1').step(rf'${a}={c*c}\pi\left(\ln {h0+1}\right)^2\times\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', 'M1', (c*c*mp.pi*mp.log(h0+1)**2*rt, a)).step(f'${ap(rt)}$ cm per second', 'A1').note('The derivative of the integral with respect to its upper limit is the function inside it. Then use the chain rule.')
        P = q.part('<p>Find the time that it takes to fill the bowl.</p>', 2).ans('value', V(H)/a, sf=True, band=back(V(H))/a).step(rf'$\frac{{{d_(V(H))}}}{{{a}}}$', '(M1)', (V(H)/a, V(H)/a)).step(f'${ap(V(H)/a)}$ seconds', 'A1').note('Divide the volume by the rate.')
    elif route == 'between_curves':
        a, b, m = r.int(2, 6), r.int(2, 6), r.choice(['0.4', '0.5', '0.6', '0.8', '1.2', '1.5'])
        M = mp.mpf(m)
        X = b*mp.log(a/M)
        need(X > 2 and a/M > 2)
        f = lambda s: a*s*mp.exp(-s/b)
        g = lambda s: M*s
        ft = rf'{a}x\mathrm{{e}}^{{-\frac{{x}}{{{b}}}}}'
        q.stem = T(r'<p>Let $f(x)=§$ and $g(x)=§$, for $x\geq0$. The graphs of $f$ and $g$ enclose the region $R$.</p>', q.g('f', a*x*sp.exp(-x/b), ft), q.g('g', R(m)*x, f'{m}x'))
        P = q.part('<p>Find the coordinates of the maximum point of the graph of $f$.</p>', 2).ans('tuple', (sp.Integer(b), a*b/mp.e), rf'({b},\,{sf3(a*b/mp.e)})', sf=True).step('attempt to find the maximum point', '(M1)').step(rf'$({b},\,{sf3(a*b/mp.e)})$', 'A1').note('Find the maximum on the graph, or put the derivative equal to zero.', 'Functions → graph → Calculate → Maximum.')
        P = q.part('<p>Find the $x$-coordinate of the point, other than the origin, where the two graphs meet.</p>', 2).ans('value', X, f'x={sf3(X)}', sf=True).step(rf'${ft}={m}x$', '(M1)').step(f'$x={ap(X)}$', 'A1').note('Find the intersection of the two graphs.', 'Functions → graph → Calculate → Intersection.')
        B = back(X)
        q_ = lambda F, u: mp.quad(F, [0, u/2, u])
        ar = lambda u: q_(lambda s: f(s)-g(s), u)
        P = q.part('<p>Find the area of $R$.</p>', 3).ans('value', ar(X), sf=True, band=ar(B)).step(rf'$\int_0^{{{d_(X)}}}\left({ft}-{m}x\right)\,\mathrm{{d}}x$', 'M1A1').step(f'${ap(ar(X))}$', 'A1').note('Integrate the upper function minus the lower function between the two intersections.', 'Calculation → int(function, x, lower, upper).')
        vo = lambda u: mp.pi*q_(lambda s: f(s)**2-g(s)**2, u)
        P = q.part(r'<p>Find the volume of the solid formed when $R$ is rotated through $⟦!¦2⟧\pi$ about the $x$-axis.</p>', 3).ans('value', vo(X), sf=True, band=vo(B)).step(rf'$\pi\int_0^{{{d_(X)}}}\left(\left({ft}\right)^2-\left({m}x\right)^2\right)\,\mathrm{{d}}x$', 'M1A1').step(f'${ap(vo(X))}$', 'A1').slip(mp.pi*q_(lambda s: (f(s)-g(s))**2, X), 'Square each function first, and then subtract.').note('Square each function separately. The solid has a hole in the middle.')
        gap = lambda s: a*(1-s/b)*mp.exp(-s/b)-M
        xm = root(gap, mp.mpf(0), X)
        need(0 < xm < X)
        L = f(xm)-g(xm)
        P = q.part('<p>A vertical line segment joins a point on the graph of $f$ to a point on the graph of $g$ inside the region $R$. Find the greatest possible length of this segment.</p>', 3).ans('value', L, sf=True).step(rf'attempt to find the maximum of $f(x)-g(x)$', 'M1').step(f'the maximum is at $x={d_(xm)}$', '(A1)').step(f'${ap(L)}$', 'A1').note('Graph the difference of the two functions and find its maximum.', 'Functions → graph → Calculate → Maximum.')
        gr = lambda s: a*(1-s/b)*mp.exp(-s/b)
        an = lambda s: mp.degrees(abs(mp.atan(gr(s))-mp.atan(M)))
        need(5 < an(X) < 90)
        P = q.part(T('<p>Find the acute angle, in degrees, between the two graphs at the point in part (b).</p>'), 3).ans('value', an(X), sf=True, band=an(B)).step(f'gradient of $f$ at this point: ${d_(gr(X))}$', 'A1').step('attempt to find the angle that each tangent makes with the $x$-axis', 'M1').step(f'${ap(an(X))}$ degrees', 'A1').note('Find the angle of each line with the arctan of its gradient, and take the difference.', 'Set the angle unit to degrees.')
    else:
        Rr = r.int(5, 20)
        q.stem = T(r'<p>The circle $x^2+(y-§)^2=§$ is rotated about the $y$-axis to form a sphere. The sphere is a hollow tank, and it contains water to a depth of $h$ metres, where $0\leq h\leq§$.</p>', q.g('R', Rr), q.g('R2', Rr*Rr), q.g('D', 2*Rr))
        q.part(r'<p>Show that the volume of the water is $V=§$.</p>'.replace('§', q.g('V', pi*(Rr*h_**2-h_**3/3), rf'\pi\left({Rr}h^2-\frac{{h^3}}{{3}}\right)')), 4).proof().step(rf'$x^2={2*Rr}y-y^2$', 'M1A1').step(rf'$V=\pi\int_0^h\left({2*Rr}y-y^2\right)\,\mathrm{{d}}y$', 'M1').step(rf'$V=\pi\left[{Rr}y^2-\frac{{y^3}}{{3}}\right]_0^h$', 'A1').step(rf'$V=\pi\left({Rr}h^2-\frac{{h^3}}{{3}}\right)$', 'AG').note('Write x² in terms of y from the equation of the circle, and integrate from the bottom to the depth h.')
        pc = r.choice([10, 15, 20, 25, 30, 40, 60, 70, 75, 80, 90])
        full = mp.mpf(4)/3*mp.pi*Rr**3
        V = lambda s: mp.pi*(Rr*s*s-s**3/3)
        hh = root(lambda s: V(s)-full*pc/100, mp.mpf(0), mp.mpf(2*Rr))
        need(0 < hh < 2*Rr)
        P = q.part(T('<p>Find the depth of the water when $§\\%$ of the volume of the tank is filled.</p>', q.g('pc', pc)), 4).ans('value', hh, sf=True).step(rf'volume of the tank: ${d_(full)}$', 'A1').step(rf'$\pi\left({Rr}h^2-\frac{{h^3}}{{3}}\right)={d_(full*pc/100)}$', 'M1', (V(hh), full*pc/100)).step('attempt to solve the cubic equation', '(M1)').step(f'$h={ap(hh)}$', 'A1').note('Only one solution of the cubic equation lies between 0 and the diameter.', 'Equations → polynomial of degree 3.')
        a, h0 = r.int(2, 20), r.int(1, 2*Rr-1)
        need(h0 != Rr)
        ar = h0*(2*Rr-h0)
        rt = a/(mp.pi*ar)
        P = q.part(T('<p>Water flows in at $§$ m<sup>3</sup> per minute. Find the rate at which the depth is increasing when $h=§$.</p>', q.g('a', a), q.g('h0', h0)), 4).ans('value', rt, sf=True).step(rf'$\frac{{\mathrm{{d}}V}}{{\mathrm{{d}}h}}=\pi\left({2*Rr}h-h^2\right)$', 'A1').step('attempt to use the chain rule', 'M1').step(rf'${a}={ar}\pi\times\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', 'A1', (ar*mp.pi*rt, a)).step(f'${ap(rt)}$ metres per minute', 'A1').note('Differentiate the volume with respect to the depth, and use the chain rule with time.')
        hx = r.choice([20, 25, 30, 40, 50, 60])
        ho = mp.sqrt(Rr**2-(mp.mpf(Rr)**3*(1-mp.mpf(hx)/100))**(mp.mpf(2)/3))
        q.part(T(r'<p>Another solid is made from a solid sphere of radius $§$ metres. A cylindrical hole of radius $a$ metres is drilled through its centre. Show that the volume that remains is $\dfrac{4\pi}{3}\left(§-a^2\right)^{\frac{3}{2}}$.</p>', q.g('R', Rr), q.g('R2', Rr*Rr)), 4).proof().step(rf'the hole meets the sphere at heights $\pm\sqrt{{{Rr*Rr}-a^2}}$ from the centre', 'A1').step(rf'$2\pi\int_0^{{\sqrt{{{Rr*Rr}-a^2}}}}\left(\left({Rr*Rr}-y^2\right)-a^2\right)\,\mathrm{{d}}y$', 'M1').step(rf'$2\pi\left[\left({Rr*Rr}-a^2\right)y-\frac{{y^3}}{{3}}\right]_0^{{\sqrt{{{Rr*Rr}-a^2}}}}$', 'A1').step(rf'$2\pi\left(1-\frac{{1}}{{3}}\right)\left({Rr*Rr}-a^2\right)^{{\frac{{3}}{{2}}}}$', 'A1').step(AG_, 'AG').note('Each horizontal slice is a ring. Subtract the area of the hole from the area of the disc.')
        P = q.part(T('<p>Find the value of $a$ for which the hole removes $§\\%$ of the volume of the sphere.</p>', q.g('hx', hx)), 3).ans('value', ho, f'a={sf3(ho)}', sf=True).step(rf'$\left({Rr*Rr}-a^2\right)^{{\frac{{3}}{{2}}}}={dstr(1-R(hx, 100))}\times{Rr}^3$', 'M1', ((Rr*Rr-ho**2)**mp.mpf(1.5), (1-mp.mpf(hx)/100)*Rr**3)).step(rf'$a^2={d_(ho**2)}$', '(A1)').step(f'$a={ap(ho)}$', 'A1').note('The remaining volume is the rest of the percentage. The common factors cancel.')


AG_ = 'given result'


@family('alg.counting_study', 'Counting and probability in depth', {'team': ['AHL1.10', 'SL4.6', 'SL4.8'], 'codes': ['AHL1.10', 'SL4.6', 'SL4.8', 'SL1.7'], 'paths': ['AHL1.10', 'SL1.9', 'SL4.8', 'SL4.6']}, (2,), 'B', {'team': 4, 'codes': 4, 'paths': 5}, points='ABO')
def counting_study(q, r, route):
    C = math.comb
    if route == 'team':
        g1, g2, o1, o2 = r.choice([('teachers', 'students', 'teacher', 'student'), ('doctors', 'nurses', 'doctor', 'nurse'), ('singers', 'dancers', 'singer', 'dancer'), ('coaches', 'players', 'coach', 'player')])
        a, b, m = r.int(4, 8), r.int(6, 12), r.int(4, 6)
        q.stem = T(f'<p>A group consists of $§$ {g1} and $§$ {g2}. A team of $§$ people is chosen from the group.</p>', q.g('a', a), q.g('b', b), q.g('m', m))
        tot = C(a+b, m)
        P = q.part('<p>Find the number of different teams that can be chosen.</p>', 1).ans('value', sp.Integer(tot)).step(f'${tot}$', 'A1').note('The order of the people does not matter, so use combinations.', 'Calculation → Toolbox → Probability → binomial(n, k).')
        no, on = C(b, m), a*C(b, m-1)
        v = tot-no-on
        P = q.part(T(f'<p>Find the number of teams that include at least two {g1}.</p>'), 3).ans('value', sp.Integer(v)).step(f'no {g1}: ${no}$, exactly one {o1}: ${a}\\times{C(b, m-1)}={on}$', 'A1', (on, a*C(b, m-1))).step('attempt to subtract from the total', 'M1').step(f'${tot}-{no}-{on}={v}$', 'A1').note('It is quicker to subtract the teams with none and with exactly one.')
        w = tot-C(a+b-2, m-2)
        P = q.part(f'<p>One of the {g1} and one of the {g2} refuse to be in the same team. Find the number of teams that can be chosen now.</p>', 3).ans('value', sp.Integer(w)).step(f'teams with both of them: ${C(a+b-2, m-2)}$', 'M1A1').step(f'${tot}-{C(a+b-2, m-2)}={w}$', 'A1').note('Count the teams that contain both people, and subtract them from the total.')
        i = r.int(2, m-2)
        arr = math.factorial(i)*math.factorial(m-i+1)
        need(i >= 2)
        j = m-i
        P = q.part(T(f'<p>A team with exactly $§$ {g1} and $§$ {g2} stands in a line for a photograph. Find the number of ways in which they can stand if all of the {g1} are next to each other.</p>', q.g('i', i), q.g('j', j)), 3).ans('value', sp.Integer(arr)).step(f'treats the {g1} as one object', 'M1').step(rf'${j+1}!\times{i}!$', 'A1', (sp.factorial(j+1)*sp.factorial(i), arr)).step(f'${arr}$', 'A1').note('Put the people who stay together into one block. Then count the orders inside the block.')
        pr = R(v, tot)
        N = r.int(5, 12)
        kk = r.int(max(1, int(N*float(pr))-1), N-1)
        tl = btail(N, F_(pr), kk)
        need(.05 < tl < .97)
        P = q.part(T(f'<p>Every week a new team of $§$ is chosen at random from the whole group, with no restrictions. Find the probability that in at least $§$ of the next $§$ weeks the team includes at least two {g1}.</p>', q.g('m', m), q.g('kk', kk), q.g('N', N)), 4).ans('value', tl, sf=True, band=btail(N, back(F_(pr)), kk)).step(rf'$p=\frac{{{v}}}{{{tot}}}={d_(F_(pr))}$', 'M1', (pr, R(v, tot))).step(f'recognises a binomial distribution with $n={N}$', 'M1').step(rf'${Pr}(Y\geq{kk})$', '(A1)').step(f'${ap(tl)}$', 'A1').note('Use the answers to parts (a) and (b) to find the probability for one week. The weeks are independent.', 'Distributions → Binomial → right tail.')
    elif route == 'codes':
        m = r.int(6, 9)
        L = r.int(3, min(5, m-1))
        q.stem = T('<p>A code consists of $§$ different digits. Each digit is chosen from $1$ to $§$, and the order of the digits matters.</p>', q.g('L', L), q.g('m', m))
        P_ = math.perm
        tot = P_(m, L)
        P = q.part('<p>Find the number of different codes.</p>', 2).ans('value', sp.Integer(tot)).step(rf'${m}\times'+(rf'\ldots\times' if L > 3 else rf'{m-1}\times')+f'{m-L+1}$', '(M1)').step(f'${tot}$', 'A1').note('There is one choice fewer for each new digit.', 'Calculation → Toolbox → Probability → permute(n, k).')
        ev = (m//2)*P_(m-1, L-1)
        P = q.part('<p>Find the number of codes that form an even number.</p>', 2).ans('value', sp.Integer(ev)).step(rf'${m//2}$ choices for the last digit', '(M1)').step(rf'${m//2}\times{P_(m-1, L-1)}={ev}$', 'A1', (m//2*P_(m-1, L-1), ev)).note('Start with the last digit, because it has the restriction.')
        inc = C(m, L)
        P = q.part('<p>Find the number of codes in which every digit is greater than the digit before it.</p>', 2).ans('value', sp.Integer(inc)).step('recognises that every choice of digits can be put in increasing order in only one way', 'R1').step(f'${inc}$', 'A1').note('Choose the digits only. Their order is then fixed.')
        two = tot-2*P_(m-1, L)+P_(m-2, L) if m-2 >= L else tot-2*P_(m-1, L)
        d1, d2 = sorted(r.sample(range(1, m+1), 2))
        P = q.part(T('<p>Find the number of codes that contain both the digit $§$ and the digit $§$.</p>', q.g('d1', d1), q.g('d2', d2)), 3).ans('value', sp.Integer(two)).step(rf'$2$ digits placed in $L$ positions: ${L}\times{L-1}$ ways'.replace('$L$', f'${L}$'), 'M1').step(rf'${L}\times{L-1}\times{P_(m-2, L-2)}$', 'A1', (L*(L-1)*P_(m-2, L-2), two)).step(f'${two}$', 'A1').note('Place the two digits first. Then fill the other positions in order from the digits that remain.')
        P = q.part('<p>A code is chosen at random. Given that it contains both of these digits, find the probability that they are next to each other.</p>', 3).ans('value', F_(R(2, L)), tx(R(2, L)), sf=True).step(rf'${L-1}\times2\times{P_(m-2, L-2)}={2*(L-1)*P_(m-2, L-2)}$ codes have them next to each other', 'M1A1', ((L-1)*2*P_(m-2, L-2), 2*(L-1)*P_(m-2, L-2))).step(rf'$\frac{{{2*(L-1)*P_(m-2, L-2)}}}{{{two}}}={tx(R(2, L))}\;\;({d_(F_(R(2, L)))})$' if L not in (4, 5) else rf'$\frac{{{2*(L-1)*P_(m-2, L-2)}}}{{{two}}}={tx(R(2, L))}$', 'A1', (R(2*(L-1)*P_(m-2, L-2), two), R(2, L))).note('Count the codes in which the two digits are neighbours, in either order, and divide by the answer to part (d).')
        g = r.choice(['0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9'])
        p0 = F_(R(inc, tot))
        ns = mp.log(1-mp.mpf(g))/mp.log(1-p0)
        M = int(mp.ceil(ns))
        need(.03 < ns-mp.floor(ns) < .97)
        P = q.part(T('<p>A computer creates codes at random, and each code is independent of the others. Find the least number of codes it must create so that the probability that at least one of them is of the type in part (c) is greater than $§$.</p>', q.g('g', g)), 4).ans('value', sp.Integer(M)).step(f'$p=\\frac{{{inc}}}{{{tot}}}={tx(R(inc, tot))}$', 'A1', (R(inc, tot), R(1, math.factorial(L)))).step(rf'$1-\left(1-{tx(R(inc, tot))}\right)^n>{g}$', 'M1').step(f'$n>{d_(ns)}$', '(A1)', ((1-p0)**ns, 1-mp.mpf(g))).step(f'$n={M}$', 'A1').note('Use the complement: none of the codes is of this type. Then round up.')
    else:
        a, b = r.int(4, 8), r.int(3, 7)
        c, d = r.int(1, a-1), r.int(1, b-1)
        need(a != b and c+d >= 3 and a+b-c-d >= 3)
        q.stem = T(r'<p>A robot starts at the point $O(0,\,0)$ of a square grid. In each move it goes $1$ unit to the right or $1$ unit up. The point $A$ has coordinates $§$ and the point $B$ has coordinates $§$.</p>', q.g('A', (c, d), co((c, d))), q.g('B', (a, b), co((a, b))))
        nB = C(a+b, a)
        P = q.part('<p>Find the number of different paths from $O$ to $B$.</p>', 2).ans('value', sp.Integer(nB)).step(f'recognises that ${a}$ of the ${a+b}$ moves go to the right', '(M1)').step(f'${nB}$', 'A1').note('A path is fixed when you know which moves go to the right.', 'Calculation → binomial(n, k).')
        n1, n2 = C(c+d, c), C(a+b-c-d, a-c)
        P = q.part('<p>Find the number of these paths that do not pass through $A$.</p>', 3).ans('value', sp.Integer(nB-n1*n2)).step(f'${n1}\\times{n2}={n1*n2}$ paths pass through $A$', 'M1A1', (n1*n2, n1*n2)).step(f'${nB}-{n1*n2}={nB-n1*n2}$', 'A1').slip(sp.Integer(n1*n2), 'This is the number of paths that do pass through A.').note('Count the paths from O to A and from A to B, and multiply. Then subtract from the total.')
        p = r.choice(['0.4', '0.45', '0.55', '0.6', '0.65', '0.7'])
        pm = mp.mpf(p)
        need(R(a, a+b) != R(p))
        pB = bpmf(a+b, pm, a)
        P = q.part(T('<p>The robot now chooses each move at random. The probability that a move goes to the right is $§$, and the moves are independent. Find the probability that the robot passes through $B$.</p>', q.g('p', p)), 3).ans('value', pB, sf=True).step(f'recognises a binomial distribution with $n={a+b}$', '(M1)').step(rf'${Pr}(Y={a})$', '(A1)').step(f'${ap(pB)}$', 'A1').note('The robot can be at B only after this number of moves. Count the moves to the right.', 'Distributions → Binomial → P(X = k).')
        ca = mp.mpf(n1*n2)/nB
        P = q.part('<p>Given that the robot passes through $B$, find the probability that it also passed through $A$.</p>', 3).ans('value', ca, tx(R(n1*n2, nB)), sf=True).step('recognises that all paths from $O$ to $B$ have the same probability', 'R1').step(rf'$\frac{{{n1*n2}}}{{{nB}}}$', 'M1', (R(n1*n2, nB), R(n1*n2, nB))).step(rf'${tx(R(n1*n2, nB))}$', 'A1').note('Every path to B has the same numbers of moves right and up. So the paths are equally likely.')
        q.part(T(r'<p>By considering where the robot is after $n$ moves, explain why $\displaystyle\sum_{r=0}^{n}\left(\begin{matrix}n\\r\end{matrix}\right)^2=\left(\begin{matrix}2n\\n\end{matrix}\right)$ for $n\in\mathbb{Z}^+$.</p>'), 4).proof().step(r'the right side counts the paths from $O$ to the point $(n,\,n)$, which have $2n$ moves', 'R1').step(r'after $n$ moves the robot has moved $r$ units to the right, for some $r$ from $0$ to $n$, and there are $\left(\begin{matrix}n\\r\end{matrix}\right)$ ways to do this', 'A1').step(r'the last $n$ moves must include $n-r$ to the right, in $\left(\begin{matrix}n\\n-r\end{matrix}\right)=\left(\begin{matrix}n\\r\end{matrix}\right)$ ways', 'A1').step('multiplying the two numbers and adding for all values of $r$ counts every path exactly once', 'R1').note('Count the paths to one point in two ways: all at once, and by the position after half of the moves.')


@family('func.growth_study', 'Growth models in depth', {'logistic': ['SL2.9', 'AHL5.15', 'SL5.6', 'SL2.5', 'SL1.7'], 'doses': ['SL1.3', 'SL1.8', 'SL2.9', 'SL1.7'], 'two_populations': ['SL2.9', 'SL2.10', 'SL5.7', 'SL5.11', 'SL2.2']}, (2,), 'B', {'logistic': 4, 'doses': 4, 'two_populations': 3}, points='')
def growth_study(q, r, route):
    if route == 'logistic':
        what, unit = r.choice([('The number of fish in a lake', 'months'), ('The number of rabbits on an island', 'months'), ('The number of people who have heard a rumour in a town', 'days'), ('The number of bacteria, in thousands, in a dish', 'hours')])
        L, A = r.int(6, 40)*100, r.int(7, 60)
        kk = mp.mpf(r.int(15, 70))/100
        t1 = r.int(3, 8)
        N1 = int(mp.nint(L/(1+A*mp.exp(-kk*t1))))
        need(N1 > L/(1+A)*1.5 and N1 < .8*L)
        kv = -mp.log((mp.mpf(L)/N1-1)/A)/t1
        kb = back(kv)
        Nt = rf'\frac{{{L}}}{{1+{A}\mathrm{{e}}^{{-kt}}}}'
        q.stem = T(rf'<p>{what} after $t$ {unit} is modelled by $N(t)=§$, for $t\geq0$, where $k$ is a positive constant.</p>', q.g('N', L/(1+A*sp.exp(-k*t)), Nt))
        n0 = mp.mpf(L)/(1+A)
        P = q.part(T('<p>Find $N(0)$, and write down the value that $N(t)$ approaches as $t$ increases.</p>'), 2).ans('value', n0, sf=True, names=('N(0)',)).ans('value', sp.Integer(L), names=('limit',)).step(rf'$\frac{{{L}}}{{{1+A}}}={ap(n0)}$', 'A1', (R(L, 1+A), n0)).step(f'${L}$', 'A1').note('At t = 0 the exponential is 1. For large t it approaches 0.')
        P = q.part(T(f'<p>After $§$ {unit} the model gives the value $§$. Find the value of $k$.</p>', q.g('t1', t1), q.g('N1', N1)), 3).ans('value', kv, f'k={sf3(kv)}', sf=True).step(rf'$\frac{{{L}}}{{1+{A}\mathrm{{e}}^{{-{t1}k}}}}={N1}$', 'M1', (L/(1+A*mp.exp(-t1*kv)), N1)).step(rf'$\mathrm{{e}}^{{-{t1}k}}={d_(mp.exp(-t1*kv))}$', '(A1)').step(f'$k={ap(kv)}$', 'A1').note('Put in the two values, isolate the exponential and take logarithms.', 'Equations → solver.')
        pc = r.choice([85, 90, 92, 95, 98])
        tp = lambda kq: -mp.log((100/mp.mpf(pc)-1)/A)/kq
        P = q.part(T(f'<p>Find the time at which $N(t)$ reaches $§\\%$ of its limiting value.</p>', q.g('pc', pc)), 3).ans('value', tp(kv), sf=True, band=tp(kb)).step(rf'$1+{A}\mathrm{{e}}^{{-kt}}=\frac{{100}}{{{pc}}}$', 'M1').step(rf'$kt={d_(tp(kv)*kv)}$', '(A1)').step(f'$t={ap(tp(kv))}$', 'A1').note('The limiting value cancels, so you do not need it.')
        q.part(T(r"<p>Show that $N'(t)=\dfrac{k}{§}\,N(t)\left(§-N(t)\right)$.</p>", q.g('L', L), q.g('L', L)), 4).proof().step(rf"$N'(t)=\frac{{{L*A}k\,\mathrm{{e}}^{{-kt}}}}{{\left(1+{A}\mathrm{{e}}^{{-kt}}\right)^2}}$", 'M1A1').step(rf'${L}-N(t)=\frac{{{L*A}\,\mathrm{{e}}^{{-kt}}}}{{1+{A}\mathrm{{e}}^{{-kt}}}}$', 'A1').step(r"attempt to write $N'(t)$ as a product that contains $N(t)$", 'M1').step(AG_, 'AG').note('Differentiate with the chain rule. Then find the difference between the limit and N(t), and compare.')
        P = q.part(r'<p>Hence find the greatest rate of growth.</p>', 3).ans('value', kv*L/4, sf=True, band=kb*L/4).step(rf'the product is greatest when $N(t)={tx(R(L, 2))}$', 'M1A1').step(f'$\\frac{{{L}k}}{{4}}={ap(kv*L/4)}$ per {unit[:-1]}', 'A1').note('The rate is a quadratic function of N. Its maximum is halfway between its zeros.')
    elif route == 'doses':
        D, T0 = r.int(4, 40)*10, r.choice([4, 6, 8, 12])
        pc = r.choice([10, 15, 20, 25, 30, 35, 40, 45])
        u = 1-mp.mpf(pc)/100
        us = dstr(1-R(pc, 100))
        q.stem = T(f'<p>A patient who has none of a certain medicine in the body starts to take a dose of $§$ mg of it every $§$ hours. During each interval of $§$ hours, $§\\%$ of the medicine that is in the body is removed. Let $A_n$ mg be the amount in the body immediately after the $n$th dose.</p>', q.g('D', D), q.g('T', T0), q.g('T', T0), q.g('pc', pc))
        U = 1-R(pc, 100)
        A3 = D*(1+U+U*U)
        P = q.part(T('<p>Find $A_3$.</p>'), 2).ans('value', F_(A3), sf=True).step(rf'${D}+{D}\times{us}+{D}\times{us}^2$', 'M1', (A3, A3)).step(f'${ap(F_(A3))}$', 'A1').note('Add the new dose to what is left of the older doses.')
        lim = D/(1-U)
        q.part(T('<p>Show that $A_n=§\\left(1-§^n\\right)$.</p>', q.g('lim', lim), q.g('U', U, us)), 3).proof().step(rf'recognises a geometric series with first term ${D}$ and common ratio ${us}$', 'M1A1').step(rf'$\frac{{{D}\left(1-{us}^n\right)}}{{1-{us}}}$', 'M1').step(rf'$A_n={tx(lim)}\left(1-{us}^n\right)$', 'AG').note('Write the amounts that are left from all the doses. They form a geometric sequence.')
        lv = r.choice([80, 85, 90, 95])
        ns = mp.log(1-mp.mpf(lv)/100)/mp.log(u)
        need(.03 < ns-mp.floor(ns) < .97)
        M = int(mp.ceil(ns))
        P = q.part(T('<p>Find the least number of doses after which $A_n$ is greater than $§\\%$ of its limiting value.</p>', q.g('lv', lv)), 3).ans('value', sp.Integer(M)).step(rf'$1-{us}^n>{dstr(R(lv, 100))}$', 'M1').step(f'$n>{d_(ns)}$', '(A1)', (u**ns, 1-mp.mpf(lv)/100)).step(f'$n={M}$', 'A1').note('The bracket tells you what fraction of the limiting value has been reached. Round up.')
        kv = -mp.log(u)/T0
        P = q.part(T('<p>Between two doses the amount in the body after $t$ hours is $B\\mathrm{e}^{-kt}$, where $B$ is the amount immediately after a dose. Find the value of $k$, and the time in which half of the medicine would be removed if no more doses were taken.</p>'), 4).ans('value', kv, f'k={sf3(kv)}', sf=True, names=('k',)).ans('value', mp.log(2)/kv, sf=True, names=('time',), band=mp.log(2)/back(kv)).step(rf'$\mathrm{{e}}^{{-{T0}k}}={us}$', 'M1', (mp.exp(-T0*kv), u)).step(f'$k={ap(kv)}$', 'A1').step(rf'$\mathrm{{e}}^{{-kt}}=\frac{{1}}{{2}}$', 'M1').step(f'$t={ap(mp.log(2)/kv)}$ hours', 'A1').note('Use one interval to find k. Then put the exponential equal to one half.')
        mx = r.int(int(D*1.15)//10+1, int(F_(lim)*.93)//10+1)*10
        need(D*1.12 < mx < F_(lim)*.95)
        Tn = -mp.log(1-mp.mpf(D)/mx)/kv
        P = q.part(T('<p>The amount in the body must never be greater than $§$ mg, however many doses are taken. Find the shortest time between doses of $§$ mg for which this is true.</p>', q.g('mx', mx), q.g('D', D)), 4).ans('value', Tn, sf=True, band=-mp.log(1-mp.mpf(D)/mx)/back(kv)).step(rf'common ratio $\mathrm{{e}}^{{-kT}}$ for an interval of $T$ hours', 'A1').step(rf'$\frac{{{D}}}{{1-\mathrm{{e}}^{{-kT}}}}={mx}$', 'M1', (D/(1-mp.exp(-kv*Tn)), mx)).step(rf'$\mathrm{{e}}^{{-kT}}={d_(1-mp.mpf(D)/mx)}$', '(A1)').step(f'$T={ap(Tn)}$ hours', 'A1').note('The amounts after each dose increase towards the sum to infinity, so this sum must not be greater than the limit.')
    else:
        what, unit = r.choice([('Two towns, A and B', 'years'), ('Two islands, A and B', 'years'), ('Two web pages, A and B', 'weeks')])
        w = {'Two towns, A and B': 'population of town', 'Two islands, A and B': 'number of birds on island', 'Two web pages, A and B': 'number of visitors per day to page'}[what]
        a, g = r.int(10, 40)*100, r.choice(['0.05', '0.06', '0.07', '0.08', '0.09', '0.1', '0.12'])
        G = mp.mpf(g)
        b, c = a+r.int(4, 30)*100, r.int(5, 40)*10
        f1, f2 = lambda s: a*mp.exp(G*s), lambda s: mp.mpf(b)+c*s
        need(a*G < c*.7)
        q.stem = T(rf'<p>{what[4:].split(",")[0].capitalize()} A and B are studied for several {unit}. After $t$ {unit}, the {w} A is modelled by $P(t)=§$ and the {w} B is modelled by $Q(t)=§$, for $t\geq0$.</p>', q.g('P', a*sp.exp(R(g)*t), rf'{a}\mathrm{{e}}^{{{g}t}}'), q.g('Q', b+c*t, f'{b}+{c}t'))
        D = lambda s: f2(s)-f1(s)
        hi = 5
        while D(hi) > 0:
            hi += 1
        X = mp.findroot(D, (hi-1, hi), solver='anderson', tol=1e-25)
        need(8 < X < 60)
        gp = (mp.exp(G)-1)*100
        P = q.part('<p>Find the percentage increase per '+unit[:-1]+' in the '+w+' A.</p>', 2).ans('value', gp, sf=True).step(rf'$\mathrm{{e}}^{{{g}}}-1$', '(M1)').step(f'${ap(gp)}$ percent', 'A1').slip(G*100, 'The number in the exponent is a continuous rate. Compare the values at the start and at the end of one period.').note('Divide the value after one period by the value at the start.')
        P = q.part('<p>Find the value of $t$ for which $P(t)=Q(t)$.</p>', 2).ans('value', X, f't={sf3(X)}', sf=True).step('attempt to find the intersection of the two graphs', '(M1)').step(f'$t={ap(X)}$', 'A1').note('Make sure that the window of the graph is large enough.', 'Functions → graph → Calculate → Intersection.')
        tm = mp.log(c/(a*G))/G
        need(1 < tm < X)
        P = q.part('<p>Before this time, $Q(t)$ is greater than $P(t)$. Find the greatest difference between them, and the value of $t$ at which it occurs.</p>', 4).ans('value', D(tm), sf=True, names=('difference',)).ans('value', tm, f't={sf3(tm)}', sf=True, names=('t',)).step(rf'${c}-{dstr(a*R(g))}\mathrm{{e}}^{{{g}t}}=0$, or the maximum of the graph of $Q(t)-P(t)$', 'M1A1', (c-a*G*mp.exp(G*tm), 0)).step(f'$t={ap(tm)}$', 'A1').step(f'difference ${ap(D(tm))}$', 'A1').note('Graph the difference of the two functions and find its maximum.', 'Functions → graph → Calculate → Maximum.')
        t2 = r.int(5, 20)
        av = a*(mp.exp(G*t2)-1)/(G*t2)
        P = q.part(T(rf'<p>The mean value of $P(t)$ during the first $§$ {unit} is $\dfrac{{1}}{{§}}\displaystyle\int_0^{{§}}P(t)\,\mathrm{{d}}t$. Find this mean value.</p>', q.g('t2', t2), q.g('t2', t2), q.g('t2', t2)), 2).ans('value', av, sf=True).step(rf'$\frac{{1}}{{{t2}}}\times{d_(av*t2)}$', '(M1)', (av, av)).step(f'${ap(av)}$', 'A1').note('Find the integral and divide it by the length of the interval.', 'Calculation → int(function, t, lower, upper).')
        m = r.choice([2, 3])
        P = q.part(T(r'<p>Find $P^{-1}(x)$, and state what $P^{-1}(x)$ represents in this context.</p>'), 3).ans('expr', sp.log(x/a)/R(g), rf'\frac{{1}}{{{g}}}\ln\left(\frac{{x}}{{{a}}}\right)').step(rf'$x={a}\mathrm{{e}}^{{{g}t}}$', 'M1').step(rf'$\frac{{1}}{{{g}}}\ln\left(\frac{{x}}{{{a}}}\right)$', 'A1').step(f'it is the number of {unit} after which the {w} A is $x$', 'A1').note('Exchange the two variables and take logarithms. The inverse function takes a number and gives a time.')
        gap = r.int(3, 9)
        need(gap < X)
        P = q.part(T(f'<p>In a new model for B, the start value is the same, but $Q(t)$ increases by $§$ per {unit[:-1]}, where $§$ is replaced by a constant $m$. Find the value of $m$ for which $P(t)=Q(t)$ when $t=§$.</p>'.replace('by $§$ per', 'by $m$ per').replace(', where $§$ is replaced by a constant $m$', ', where $m$ is a constant'), q.g('t3', int(X)+gap)), 2)
        t3 = int(X)+gap
        mv = (f1(t3)-b)/t3
        P.ans('value', mv, f'm={sf3(mv)}', sf=True).step(rf'${b}+{t3}m={a}\mathrm{{e}}^{{{dstr(R(g)*t3)}}}$', '(M1)', (b+t3*mv, f1(t3))).step(f'$m={ap(mv)}$', 'A1').note('Put the time into both models and solve for the rate.')
