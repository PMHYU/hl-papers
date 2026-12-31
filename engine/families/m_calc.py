import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T
from .e_statistics import back, F_, inv, bpmf, btail
from .e_geometry import V, co, col
from .d_statistics import table
from .i_calculator import dstr, TH, lam, nth, vec, ln_
from .j_calculator import zeros, L1, br, fr, DASH, LT, GT, Phi
from .k_exact import R, pi, x, y, n, k, t, cf
from .l_calc import deg, D

Pr = r'\mathrm{P}'
pc = lambda v: sf3(v) + r'\%'


@family('stat.normal_calc', 'Normal distribution in context', {'unknown_mean': ['SL4.12', 'SL4.9'], 'interval': ['SL4.9', 'SL4.12', 'SL4.11'], 'two_groups': ['SL4.9', 'SL4.6', 'SL4.11']}, (2,), 'A', {'unknown_mean': 3, 'interval': 3, 'two_groups': 4}, points='')
def normal_calc(q, r, route):
    if route == 'unknown_mean':
        what, one, noun, unit, lab, sd = r.choice([('A machine fills bottles with juice. The volumes of juice, $X$ ml,', 'bottle', 'contains more than', 'ml', r.int(20, 100)*10, r.int(3, 9)), ('A machine fills bags with rice. The masses, $X$ g, of the rice in the bags', 'bag', 'contains more than', 'g', r.int(20, 100)*10, r.int(3, 12)), ('A machine cuts metal rods. The lengths, $X$ mm, of the rods', 'rod', 'is longer than', 'mm', r.int(30, 120)*5, r.int(2, 6))])
        p = r.choice(['1', '1.5', '2', '2.5', '3', '4', '5'])
        z = inv(F_(sp.Rational(p))/100)
        mu = lab - z*sd
        q.stem = T(r'<p>§ are normally distributed with mean $\mu$ and standard deviation $§$. The label on each § states $§$ §. It is found that $§\%$ of the §s are below the amount on the label.</p>'.replace('amount', 'length' if one == 'rod' else 'amount'), what, q.g('sd', sd), one, q.g('lab', lab), unit, q.g('p', p), one)
        P = q.part(r'<p>Find the value of $\mu$.</p>', 3).ans('value', mu, rf'\mu={sf3(mu)}', sf=True).step(f'$z={dots(z)}$', '(A1)').step(rf'$\frac{{{lab}-\mu}}{{{sd}}}={dots(z)}$', '(M1)', ((lab-mu)/sd, z)).step(rf'$\mu={approx(mu)}$', 'A1').slip(lab + z*sd, 'The label is below the mean, so its standardised value is negative.').note('Find the standardised value for the given area. It is negative because the area on the left is small.', 'Distributions → Normal, μ = 0, σ = 1 → enter the area on the left.')
        d = r.int(2, 2*sd)
        hi = int(mp.nint(mu)) + d
        v = 1 - Phi((hi-mu)/sd)
        need(.03 < v < .45)
        vb = 1 - Phi((hi-back(mu))/sd)
        P = q.part(T('<p>Find the probability that a § chosen at random § $§$ §.</p>', one, noun, q.g('hi', hi), unit), 2).ans('value', v, sf=True, band=vb).step(rf'${Pr}(X{GT}{hi})$', '(M1)').step(f'${approx(v)}$', 'A1').note('Use the unrounded mean.', 'Distributions → Normal → right tail.')
        N = r.choice([200, 400, 500, 1000])
        P = q.part(T('<p>On one day the machine produces $§$ of these §s. Find the expected number of §s for which $X&gt;§$.</p>', q.g('N', N), one, one, q.g('hi', hi)), 2).ans('value', N*v, sf=True, band=N*back(v)).step(rf'${N}\times{dots(v)}$', '(M1)').step(f'${approx(N*v)}$', 'A1').note('Multiply the number of items by the probability. An expected number does not have to be an integer.')
        need(abs(mu - lab) > 3 and mu < 10000)
    elif route == 'interval':
        what, unit, mu, sd = r.choice([('The times, $X$ minutes, that runners take to complete a race', 'minutes', r.int(40, 70), r.int(5, 11)), ('The heights, $X$ cm, of the plants in a greenhouse', 'cm', r.int(45, 95), r.int(5, 14)), ('The masses, $X$ g, of the eggs from a farm', 'g', r.int(52, 68), r.int(4, 8)), ('The lifetimes, $X$ hours, of a type of battery', 'hours', r.int(80, 200), r.int(8, 25))])
        a, b = mu - r.int(2, 2*sd), mu + r.int(2, 2*sd)
        need(mu - a != b - mu)
        p = Phi(mp.mpf(b-mu)/sd) - Phi(mp.mpf(a-mu)/sd)
        q.stem = T('<p>§ are normally distributed with mean $§$ and standard deviation $§$.</p>', what, q.g('mu', mu), q.g('sd', sd))
        P = q.part(T(rf'<p>Find ${Pr}(§&lt;X&lt;§)$.</p>', q.g('a', a), q.g('b', b)), 2).ans('value', p, sf=True).step('attempt to use the normal distribution with these bounds', '(M1)').step(f'${approx(p)}$', 'A1').note('Enter both bounds, the mean and the standard deviation.', 'Distributions → Normal → interval between two values.')
        c = r.choice([60, 70, 75, 80, 90, 95])
        w = inv(mp.mpf(100+c)/200)*sd
        P = q.part(T(rf'<p>It is given that ${Pr}(§-k&lt;X&lt;§+k)=§$. Find the value of $k$.</p>', q.g('mu', mu), q.g('mu', mu), q.g('c', R(c, 100), dstr(R(c, 100)))), 3).ans('value', w, f'k={sf3(w)}', sf=True).step(rf'recognises that ${Pr}(X{LT}{mu}+k)={dstr(R(100+c, 200))}$', '(M1)').step(f'${mu}+k={dots(mu+w)}$', '(A1)', (Phi(w/sd), mp.mpf(100+c)/200)).step(f'$k={approx(w)}$', 'A1').slip(inv(mp.mpf(c)/100)*sd if c > 50 else 0, 'Half of the remaining area is on the left of the interval. Include it.').note('The interval is symmetric about the mean, so each tail has half of what is left over.', 'Distributions → Normal → enter the area on the left and read the bound.')
        v = Phi(mp.mpf(mu-a)/sd)
        cd = p/v
        P = q.part(T('<p>Given that $X$ is greater than $§$, find the probability that $X$ is less than $§$.</p>', q.g('a', a), q.g('b', b)), 2).ans('value', cd, sf=True, band=back(p)/back(v)).step(rf'$\frac{{{Pr}({a}{LT}X{LT}{b})}}{{{Pr}(X{GT}{a})}}=\frac{{{dots(p)}}}{{{dots(v)}}}$', '(M1)', (p/v, cd)).step(f'${approx(cd)}$', 'A1').slip(p, 'You know already that the value is greater than the lower number, so divide by the probability of that.').note('This is a conditional probability, because one fact is already known.')
    else:
        item, one, noun, g1, g2, unit, m1, m2, s1, s2 = r.choice([('apples', 'apple', 'has a mass greater than', 'green', 'red', 'g', r.int(120, 150), r.int(155, 185), r.int(8, 16), r.int(10, 20)), ('fish', 'fish', 'is longer than', 'male', 'female', 'cm', r.int(30, 38), r.int(39, 48), r.int(3, 5), r.int(3, 6)), ('students', 'student', 'takes more than', 'junior', 'senior', 'minutes', r.int(20, 27), r.int(28, 38), r.int(3, 6), r.int(4, 8))])
        share = r.choice([30, 35, 40, 45, 55, 60, 65])
        need(m2 - m1 > 3)
        c = r.int(m1+1, m2-1)
        say = {'apples': 'The masses of', 'fish': 'The lengths of', 'students': 'The times taken to solve a puzzle by'}[item]
        q.stem = T('<p>In a large group of §, $§\\%$ are § and the rest are §. § the § § are normally distributed with mean $§$ § and standard deviation $§$ §. § the § § are normally distributed with mean $§$ § and standard deviation $§$ §.</p>', item, q.g('sh', share), g1, g2, say, g1, item, q.g('m1', m1), unit, q.g('s1', s1), unit, say, g2, item, q.g('m2', m2), unit, q.g('s2', s2), unit)
        p1, p2 = 1-Phi(mp.mpf(c-m1)/s1), 1-Phi(mp.mpf(c-m2)/s2)
        tot = mp.mpf(share)/100*p1 + (1-mp.mpf(share)/100)*p2
        need(p1 > .03 and p2 < .97)
        P = q.part(T('<p>Find the probability that a § § chosen at random § $§$ §.</p>', g1, one, noun, q.g('c', c), unit), 2).ans('value', p1, sf=True).step(rf'${Pr}(X{GT}{c})$', '(M1)').step(f'${approx(p1)}$', 'A1').note('Use the mean and standard deviation of this group.', 'Distributions → Normal → right tail.')
        P = q.part(T('<p>One of all the § is chosen at random. Find the probability that § § $§$ §.</p>', item, 'this student' if one == 'student' else 'it', noun, q.g('c', c), unit), 3).ans('value', tot, sf=True, band=mp.mpf(share)/100*back(p1) + (1-mp.mpf(share)/100)*back(p2)).step(f'probability for the other group: ${dots(p2)}$', '(A1)').step(rf'${dstr(R(share, 100))}\times{dots(p1)}+{dstr(R(100-share, 100))}\times{dots(p2)}$', '(M1)', (mp.mpf(share)/100*p1 + (1-mp.mpf(share)/100)*p2, tot)).step(f'${approx(tot)}$', 'A1').slip((p1+p2)/2, 'The groups are not the same size. Weight each probability by its share.').note('Draw a tree diagram: first the group, then greater or not.')
        w = mp.mpf(share)/100*p1/tot
        P = q.part(T('<p>The chosen § § $§$ §. Find the probability that § is §.</p>', one, noun, q.g('c', c), unit, 'this student' if one == 'student' else 'it', ('a ' if one == 'student' else '')+g1+(' student' if one == 'student' else '')), 2).ans('value', w, sf=True, band=mp.mpf(share)/100*back(p1)/back(tot)).step(rf'$\frac{{{dstr(R(share, 100))}\times{dots(p1)}}}{{{dots(tot)}}}$', '(M1)').step(f'${approx(w)}$', 'A1').note('Divide the branch that you want by the total from part (b).')


@family('stat.distribution_calc', 'Discrete distributions from a rule', {'formula': ['SL4.7', 'AHL4.14'], 'best_of': ['SL4.7', 'SL4.6', 'SL4.8'], 'variance_link': ['AHL4.14', 'SL4.7', 'SL2.7']}, (2,), 'A', {'formula': 3, 'best_of': 4, 'variance_link': 4}, points='')
def distribution_calc(q, r, route):
    if route == 'formula':
        nn = r.int(4, 6)
        kind = r.choice(['sq', 'lin', 'pow'])
        a = r.int(1, 6)
        if kind == 'sq':
            f, ft = x*(nn+a-x), rf'cx\left({nn+a}-x\right)'
        elif kind == 'lin':
            f, ft = x**2 + a, rf'c\left(x^2+{a}\right)'
        else:
            f, ft = sp.Rational(a+2, a+3)**x, rf'c\left(\frac{{{a+2}}}{{{a+3}}}\right)^x'
        w = [f.subs(x, i) for i in range(1, nn+1)]
        s = sum(w)
        q.stem = T(rf'<p>The random variable $X$ has the probability distribution ${Pr}(X=x)=§$, for $x\in\{{§\}}$, where $c$ is a constant.</p>', q.g('f', sp.Symbol('c')*f, ft), r',\,'.join(q.g(f'v{i}', i) for i in range(1, nn+1)))
        c = 1/s
        cd = c if sp.Rational(c).q < 2000 and kind != 'pow' else F_(c)
        ct = tx(cd) if isinstance(cd, sp.Basic) else sf3(cd)
        P = q.part('<p>Find the value of $c$.</p>', 2).ans('value', cd, f'c={ct}', sf=not isinstance(cd, sp.Basic)).step('recognises that the probabilities add up to $1$', '(M1)').step(f'$c={ct if isinstance(cd, sp.Basic) else approx(cd)}$', 'A1', (c*s, 1)).note('Add the values of the expression without c, for every x. Then c is one divided by this sum.')
        m = F_(sum(i*v for i, v in enumerate(w, 1))/s)
        v2 = F_(sum(i*i*v for i, v in enumerate(w, 1))/s)
        cb = back(F_(c))
        P = q.part(r'<p>Find $\mathrm{E}(X)$.</p>', 2).ans('value', m, sf=True, band=m*cb/F_(c)).step(rf'attempt to use $\sum x\,{Pr}(X=x)$', '(M1)').step(f'${approx(m)}$', 'A1').note('Multiply each value by its probability and add.', 'Statistics → values and probabilities as frequencies → mean.')
        P = q.part(r'<p>Find $\mathrm{Var}(X)$.</p>', 2).ans('value', v2-m*m, sf=True, band=v2*cb/F_(c) - back(m)**2).step(rf'$\mathrm{{E}}(X^2)-\left(\mathrm{{E}}(X)\right)^2={dots(v2)}-{dots(m)}^2$', '(M1)').step(f'${approx(v2-m*m)}$', 'A1').slip(v2, 'This is the mean of the squares. Subtract the square of the mean.').note('Find the mean of the squares and subtract the square of the mean. Do not round in between.')
    elif route == 'best_of':
        a, b = r.choice([('Mia', 'Leo'), ('Zoe', 'Sam'), ('Ravi', 'Ella'), ('Nora', 'Tom')])
        game = r.choice(['chess', 'table tennis', 'badminton', 'darts'])
        p = R(r.int(52, 72), 100)
        pf, qf = F_(p), 1-F_(p)
        q.stem = T('<p>§ and § play a match of §. The first player to win $§$ games wins the match. In each game the probability that § wins is $§$, and otherwise § wins. The results of the games are independent. Let $X$ be the number of games in the match.</p>', a, b, game, q.g('w', 3), a, q.g('p', p, dstr(p)), b)
        P3, P4 = pf**3+qf**3, 3*(pf**3*qf + qf**3*pf)
        P5 = 6*pf**2*qf**2
        P = q.part(T(rf'<p>Find ${Pr}(X=§)$.</p>', q.g('x3', 3)), 2).ans('value', P3, sf=True).step(rf'${dstr(p)}^3+{dstr(1-p)}^3$', '(M1)').step(f'${approx(P3)}$', 'A1').slip(pf**3, f'{b} can also win three games in a row.').note('The match is over after three games only if one player wins all of them.')
        P = q.part(T(rf'<p>Find ${Pr}(X=§)$.</p>', q.g('x4', 4)), 3).ans('value', P4, sf=True).step('recognises that the winner of the match loses exactly one of the first three games and wins the fourth', '(M1)').step(rf'$3\times{dstr(p)}^3\times{dstr(1-p)}+3\times{dstr(1-p)}^3\times{dstr(p)}$', '(A1)').step(f'${approx(P4)}$', 'A1').slip(4*(pf**3*qf + qf**3*pf), 'The last game must be won by the winner of the match, so the lost game is one of the first three.').note('The winner always wins the last game. The lost game can be in any of the earlier places.')
        E_ = 3*P3+4*P4+5*P5
        P = q.part(r'<p>Find the expected number of games in the match.</p>', 3).ans('value', E_, sf=True, band=3*back(P3)+4*back(P4)+5*(1-back(P3)-back(P4))).step(rf'${Pr}(X=5)=1-{dots(P3)}-{dots(P4)}={dots(P5)}$', '(A1)', (1-P3-P4, P5)).step(rf'$3\times{dots(P3)}+4\times{dots(P4)}+5\times{dots(P5)}$', '(M1)').step(f'${approx(E_)}$', 'A1').note('The three probabilities add up to 1. Then use the formula for an expected value.')
    else:
        a, b = r.int(1, 3), r.int(4, 7)
        p1, p2 = R(r.int(10, 35), 100), R(r.int(10, 35), 100)
        p3 = 1-p1-p2
        kv = r.int(b+1, 14)
        m = p1*a + p2*b + p3*kv
        var = p1*a*a + p2*b*b + p3*kv*kv - m*m
        q.stem = T(r'<p>The table shows the probability distribution of the random variable $X$, where $k&gt;§$.</p>', q.g('b', b))
        q.stem += table(['$x$', f'${q.g("a", a)}$', f'${q.g("b", b)}$', '$k$'], [rf'${Pr}(X=x)$', f'${q.g("p1", p1, dstr(p1))}$', f'${q.g("p2", p2, dstr(p2))}$', '$p$'])
        P = q.part('<p>Find the value of $p$.</p>', 1).ans('value', p3, f'p={dstr(p3)}').step(f'$p={dstr(p3)}$', 'A1').note('The probabilities add up to 1.')
        P = q.part(r'<p>Find an expression for $\mathrm{E}(X)$, in terms of $k$.</p>', 2).ans('expr', p1*a+p2*b+p3*k, f'{dstr(p1*a+p2*b)}+{dstr(p3)}k').step(rf'${dstr(p1)}\times{a}+{dstr(p2)}\times{b}+{dstr(p3)}k$', '(M1)').step(f'$={dstr(p1*a+p2*b)}+{dstr(p3)}k$', 'A1').note('Multiply each value by its probability and add. Keep k as a letter.')
        g_ = lambda s: p1*a*a + p2*b*b + p3*s*s - (p1*a+p2*b+p3*s)**2
        vv = sp.Rational(var)
        sol = [s for s in sp.solve(sp.expand(g_(k)) - vv, k)]
        need(sum(1 for s in sol if s > b) == 1)
        P = q.part(T(r'<p>Given that $\mathrm{Var}(X)=§$, find the value of $k$.</p>', q.g('v', vv, str(float(vv)) if vv.q > 1 else tx(vv))), 4).ans('value', sp.Integer(kv), f'k={kv}').step(rf'$\mathrm{{E}}(X^2)={dstr(p1*a*a+p2*b*b)}+{dstr(p3)}k^2$', '(A1)').step(rf'${dstr(p1*a*a+p2*b*b)}+{dstr(p3)}k^2-\left({dstr(p1*a+p2*b)}+{dstr(p3)}k\right)^2={float(vv) if vv.q > 1 else vv}$', 'M1', (g_(kv), var)).step('attempt to solve for $k$ with technology', '(M1)').step(f'$k={kv}$', 'A1').note('Write the variance as the mean of the squares minus the square of the mean. Then solve and check the condition on k.', 'Grapher → Intersection, or Equations.')
        need(len(str(float(vv))) < 9)


@family('stat.cumulative', 'Cumulative frequency and percentiles', {'read_graph': ['SL4.2', 'SL4.3'], 'compare_groups': ['SL4.2', 'SL4.3', 'SL4.1'], 'weighted': ['SL4.3', 'SL4.2', 'AHL1.16']}, (2,), 'A', {'read_graph': 2, 'compare_groups': 2, 'weighted': 3}, points='AB')
def cumulative(q, r, route):
    if route == 'read_graph':
        what, axis, unit, w = r.choice([('The times taken by the runners in a race', 'time (minutes)', 'minutes', 10), ('The masses of the parcels sent in one day', 'mass (kg)', 'kg', 2), ('The marks of the students in an examination', 'mark', 'marks', 10), ('The heights of the trees in a wood', 'height (m)', 'm', 4)])
        c = 6
        N = r.choice([40, 80, 120, 160, 200])
        st = N//40
        cum = [0]
        inc = [r.int(1, 4), r.int(4, 9), r.int(8, 14), r.int(6, 11), r.int(2, 6)]
        inc.append(40 - sum(inc))
        need(1 <= inc[5] <= 5)
        for i in inc:
            cum.append(cum[-1] + i*st)
        need(cum[-1] == N)
        xs = [w*i for i in range(c+1)]
        f = lambda s: next(cum[i] + (cum[i+1]-cum[i])*(s-xs[i])/w for i in range(c) if xs[i] <= s <= xs[i+1])
        back_ = lambda h: next(xs[i] + mp.mpf(w)*(h-cum[i])/(cum[i+1]-cum[i]) for i in range(c) if cum[i] <= h <= cum[i+1])
        q.stem = T('<p>§ are shown in the cumulative frequency table. There are $§$ values.</p>', what, q.g('N', N))
        q.stem += table([axis] + [rf'$\leq{q.g(f"x{i}", xs[i])}$' for i in range(1, c+1)], ['cumulative frequency'] + [f'${q.g(f"c{i}", cum[i])}$' for i in range(1, c+1)])
        q.stem += '<p>All the values are greater than zero. Assume that the values in each class are spread evenly, so that the points of the cumulative frequency graph are joined by straight lines.</p>'
        med, q1, q3 = back_(R(N, 2)), back_(R(N, 4)), back_(R(3*N, 4))
        P = q.part('<p>Estimate the median and the interquartile range.</p>', 4)
        P.ans('tuple', (med, q3-q1), rf'\text{{median}}={sf3(med)},\;\text{{IQR}}={sf3(q3-q1)}', names=('median', 'IQR'), sf=True, band=(back(med), back(q3)-back(q1)))
        P.step(f'attempt to read the graph at ${N//2}$, ${N//4}$ or ${3*N//4}$', '(M1)').step(f'median ${approx(med)}$', 'A1').step(f'quartiles ${dots(q1)}$ and ${dots(q3)}$', '(A1)').step(rf'$\text{{median}}={sf3(med)},\;\text{{IQR}}={sf3(q3-q1)}$', 'A1').note('Find the heights at one half, one quarter and three quarters of the total frequency, and read across.')
        g = r.int(1, c-2)
        cut = xs[g] + w*R(r.choice([1, 3]), 4) if w > 4 else xs[g] + R(w, 2)
        above = N - f(cut)
        P = q.part(T('<p>Estimate the percentage of the values that are greater than $§$ §.</p>', q.g('cut', cut, dstr(cut)), unit), 2).ans('value', F_(100*above/N), pc(F_(100*above/N)), sf=True).step(f'cumulative frequency at ${dstr(cut)}$: ${dstr(sp.nsimplify(f(cut)))}$', '(A1)').step(f'${approx(F_(100*above/N), chr(92)+"%")}$', 'A1').slip(F_(100*f(cut)/N), 'The graph gives the number of values up to this point. Subtract from the total.').note('Read the cumulative frequency, subtract it from the total, and change the result to a percentage.')
    elif route == 'compare_groups':
        what, unit, place = r.choice([('waiting times', 'minutes', 'clinic'), ('journey times', 'minutes', 'bus line'), ('daily sales', 'items', 'shop'), ('daily numbers of visitors', 'visitors', 'museum')])
        five = lambda: sorted(r.sample(range(4, 60), 5))
        A, B = five(), five()
        need(all(A[i+1]-A[i] >= 3 and B[i+1]-B[i] >= 3 for i in range(4)))
        ia, ib = A[3]-A[1], B[3]-B[1]
        need(abs(A[2]-B[2]) >= 3 and abs(ia-ib) >= 3)
        q.stem = T('<p>The table summarises the §§ at two §s, $A$ and $B$.</p>', what, f', in {unit},' if unit == 'minutes' else '', place)
        hd = ['minimum', 'lower quartile', 'median', 'upper quartile', 'maximum']
        q.stem += table([''] + hd, *[[f'${w}$'] + [f'${q.g(f"{w.lower()}{i}", v)}$' for i, v in enumerate(W)] for w, W in (('A', A), ('B', B))])
        P = q.part(T('<p>Find the interquartile range for each §.</p>', place), 2).ans('tuple', (ia, ib), f'A:\\;{ia},\\;B:\\;{ib}', names=('A', 'B')).step(f'$A:\\;{ia},\\;B:\\;{ib}$', 'A1A1').note('Subtract the lower quartile from the upper quartile.')
        lo, hi = R(A[1]) - R(3, 2)*ia, R(A[3]) + R(3, 2)*ia
        out = [v for v in (A[0], A[4]) if v < lo or v > hi]
        P = q.part(T('<p>Determine whether the maximum value for $A$ is an outlier.</p>'), 2).proof().step(rf'${A[3]}+1.5\times{ia}={dstr(hi)}$', 'M1', (A[3]+R(3, 2)*ia, hi)).step(f'${A[4]}{GT if A[4] > hi else (LT if A[4] < hi else "=")}{dstr(hi)}$, so it is {"" if A[4] > hi else "not "}an outlier', 'A1').note('A value is an outlier if it is more than 1.5 interquartile ranges beyond the nearer quartile.')
        P = q.part(T('<p>Compare the § at the two §s. Write down one comment about the average and one comment about the spread.</p>', what, place), 2).proof()
        hiM, loI = ('A', 'B') if A[2] > B[2] else ('B', 'A'), ('A', 'B') if ia < ib else ('B', 'A')
        P.step(f'the {what} at ${hiM[0]}$ are greater on average, because the median is greater (${max(A[2], B[2])}{GT}{min(A[2], B[2])}$)', 'R1').step(f'the {what} at ${loI[0]}$ vary less, because the interquartile range is smaller (${min(ia, ib)}{LT}{max(ia, ib)}$)', 'R1').note('Compare the medians for the average and the interquartile ranges for the spread. Say what each one means in this context.')
    else:
        a, b = r.int(12, 30), r.int(12, 30)
        ma, mb = R(r.int(400, 800), 10), R(r.int(400, 800), 10)
        sa, sb = R(r.int(40, 130), 10), R(r.int(40, 130), 10)
        need(a != b and abs(ma-mb) > 4)
        M = (a*ma+b*mb)/(a+b)
        what = r.choice(['the marks in a test', 'the masses, in kilograms,', 'the scores in a competition'])
        q.stem = T('<p>A summary is made of § for two groups of people. Group $A$ has $§$ people, with mean $§$ and standard deviation $§$. Group $B$ has $§$ people, with mean $§$ and standard deviation $§$.</p>', what, q.g('a', a), q.g('ma', ma, dstr(ma)), q.g('sa', sa, dstr(sa)), q.g('b', b), q.g('mb', mb, dstr(mb)), q.g('sb', sb, dstr(sb)))
        P = q.part('<p>Find the mean for all the people together.</p>', 2).ans('value', F_(M), sf=True).step(rf'$\frac{{{a}\times{dstr(ma)}+{b}\times{dstr(mb)}}}{{{a+b}}}$', '(M1)').step(f'$={approx(F_(M))}$', 'A1').slip(F_((ma+mb)/2), 'The groups have different sizes, so do not average the two means.').note('Change each mean into a total.')
        s2 = a*(sa**2+ma**2) + b*(sb**2+mb**2)
        va = s2/(a+b) - M**2
        P = q.part(T(r'<p>For a set of $n$ values, the variance is $\dfrac{\sum x^2}{n}-\bar{x}^2$. Find $\sum x^2$ for group $A$.</p>').replace('<p>For', '<p>For'), 2).ans('value', F_(a*(sa**2+ma**2)), sf=True).step(rf'${dstr(sa)}^2=\frac{{\sum x^2}}{{{a}}}-{dstr(ma)}^2$', '(M1)').step(f'$\\sum x^2={approx(F_(a*(sa**2+ma**2)))}$', 'A1').note('The variance is the square of the standard deviation. Rearrange the formula.')
        P = q.part('<p>Find the standard deviation for all the people together.</p>', 3).ans('value', mp.sqrt(F_(va)), sf=True).step(rf'attempt to add the two values of $\sum x^2$ &nbsp; $({dots(F_(s2))})$', '(M1)').step(rf'variance $=\frac{{{dots(F_(s2))}}}{{{a+b}}}-{dots(F_(M))}^2$', '(A1)').step(f'standard deviation ${approx(mp.sqrt(F_(va)))}$', 'A1').step('<i>Rounding too early can change this answer a lot, because two large numbers are subtracted.</i>').slip((F_(sa)*a+F_(sb)*b)/(a+b), 'Standard deviations cannot be averaged. Combine the sums of squares.').note('Sums of squares can be added. Standard deviations cannot. Keep all the figures.')


@family('calc.motion_calc', 'Motion with a calculator', {'braking': ['SL5.9', 'SL5.5'], 'direction': ['SL5.9', 'SL5.11', 'SL2.10'], 'v_and_s': ['AHL5.18', 'SL5.9', 'SL5.6']}, (2,), 'A', {'braking': 2, 'direction': 4, 'v_and_s': 4}, points='')
def motion_calc(q, r, route):
    if route == 'braking':
        v0, c, kd = r.int(12, 34), r.int(2, 7), R(r.int(5, 30), 100)
        v = (v0+c)*sp.exp(-kd*t) - c
        ts = mp.log(mp.mpf(v0+c)/c)/F_(kd)
        need(2 < ts < 25)
        what = r.choice(['car', 'train', 'boat', 'cyclist'])
        need(what != 'cyclist' or v0 <= 16)
        q.stem = T(r'<p>A § moves in a straight line and slows down until it stops. Its velocity, $v$ m s$§$, at time $t$ seconds is given by $v(t)=§$, from $t=0$ until it stops.</p>', what, '^{' + S('-1') + '}', q.g('v', v, rf'{v0+c}\mathrm{{e}}^{{-{dstr(kd)}t}}-{c}'))
        P = q.part(T('<p>Find the time that the § takes to stop.</p>', what), 2).ans('value', ts, sf=True).step('attempt to solve $v(t)=0$', '(M1)').step(f'$t={approx(ts)}$ (s)', 'A1').note('It stops when its velocity is 0.', 'Grapher → Calculate → Zeros.')
        d = mp.mpf(v0+c)/F_(kd)*(1-mp.exp(-F_(kd)*ts)) - c*ts
        P = q.part(T('<p>Find the distance that the § travels before it stops.</p>', what), 2).ans('value', d, sf=True).step(rf'$\int_0^{{{dots(ts)}}}v(t)\,\mathrm{{d}}t$', '(M1)').step(f'${approx(d)}$ (m)', 'A1').note('The distance is the area under the velocity graph.', 'Grapher → Calculate → Integral.')
        a_ = lam(sp.diff(v, t), t)
        t1 = r.int(1, int(ts)-1)
        P = q.part(T(r'<p>Find the acceleration of the § when $t=§$.</p>', what, q.g('t1', t1)), 2).ans('value', a_(mp.mpf(t1)), sf=True).step(f"attempt to find $v{DASH}({t1})$", '(M1)').step(f'${approx(a_(mp.mpf(t1)))}$ (m s$^{{-2}}$)', 'A1').slip(-a_(mp.mpf(t1)), 'The velocity is decreasing, so the acceleration is negative.').note('Acceleration is the derivative of velocity. It is negative because the object slows down.')
    elif route == 'direction':
        a, b, c, w = r.int(2, 9), r.int(1, 5), r.int(1, 6), r.choice([1, 2])
        kind = r.choice([0, 1])
        v = a*sp.sin(w*t)*sp.exp(-t/sp.Integer(r.int(3, 8))) - R(c, 4) if kind else a*sp.cos(w*t) + R(b, 2)*t - c
        Tm = r.int(4, 7)
        vl = lam(v, t)
        z = zeros(vl, mp.mpf('0.0001'), Tm, 400)
        need(2 <= len(z) <= 3 and min(z[i+1]-z[i] for i in range(len(z)-1)) > .3 and z[0] > .1 and Tm - z[-1] > .15)
        if kind:
            e = [q_ for q_ in sp.preorder_traversal(v) if isinstance(q_, sp.exp)][0].args[0]/t
            vt = rf'{a}\mathrm{{e}}^{{-\frac{{t}}{{{(-1/e)}}}}}\sin {"" if w == 1 else w}t-{dstr(R(c, 4))}'
        else:
            vt = rf'{a}\cos {"" if w == 1 else w}t+{"" if b == 2 else dstr(R(b, 2))}t-{c}'
        q.stem = T(r'<p>A particle moves in a straight line. Its velocity, $v$ m s$§$, at time $t$ seconds is given by $v(t)=§$, for $0\leq t\leq§$, where the angle is in radians.</p>', '^{' + S('-1') + '}', q.g('v', v, vt), q.g('Tm', Tm))
        zt = r',\;'.join(f't={sf3(s)}' for s in z)
        P = q.part('<p>Find the times at which the particle changes direction.</p>', len(z)).ans('set', z, zt, sf=True)
        P.step(f'${zt}$', 'A1'*len(z)).note('The direction changes where the velocity changes sign.', 'Settings → Radians. Grapher → Calculate → Zeros.')
        pts = [mp.mpf(0)] + z + [mp.mpf(Tm)]
        seg = [mp.quad(vl, [pts[i], (pts[i]+pts[i+1])/2, pts[i+1]]) for i in range(len(pts)-1)]
        tot, dis = sum(abs(s) for s in seg), sum(seg)
        need(abs(dis) > .1 and tot - abs(dis) > .2)
        P = q.part('<p>Find the total distance travelled by the particle.</p>', 2).ans('value', tot, sf=True).step(rf'$\int_0^{{{Tm}}}\left|v(t)\right|\,\mathrm{{d}}t$', '(M1)').step(f'${approx(tot)}$ (m)', 'A1').slip(abs(dis), 'This is the distance between the start and the end. The particle also moves back.').note('Integrate the modulus of the velocity.', 'Calculation → integral of abs(v).')
        P = q.part('<p>Find the displacement of the particle from its starting point at the end of the motion.</p>', 2).ans('value', dis, sf=True).step(rf'$\int_0^{{{Tm}}}v(t)\,\mathrm{{d}}t$', '(M1)').step(f'${approx(dis)}$ (m)', 'A1').slip(tot, 'This is the total distance. Displacement can have parts that cancel.').note('Integrate the velocity without the modulus.')
    else:
        a, b, v0 = r.int(1, 6), r.int(1, 5), r.int(2, 9)
        kind = r.choice(['log', 'exp'])
        if kind == 'log':
            v = v0 + a*sp.log(x+1)
            vt = rf'{v0}+{cf(a)}\ln\left(s+1\right)'
        else:
            v = v0*sp.exp(-R(b, 10)*x)
            vt = rf'{v0}\mathrm{{e}}^{{-{dstr(R(b, 10))}s}}'
        vl, dv = lam(v), lam(sp.diff(v, x))
        s1 = r.int(1, 8)
        acc = vl(mp.mpf(s1))*dv(mp.mpf(s1))
        q.stem = T(r'<p>A particle moves in a straight line. When its displacement from a fixed point is $s$ metres, its velocity is $v$ m s$§$, where $v=§$, for $s\geq0$. The particle is at $s=0$ when $t=0$, where $t$ is the time in seconds.</p>', '^{' + S('-1') + '}', q.g('v', v.subs(x, sp.Symbol('s')), vt))
        P = q.part(T('<p>Find the acceleration of the particle when $s=§$.</p>', q.g('s1', s1)), 3).ans('value', acc, sf=True).step(r'uses $a=v\frac{\mathrm{d}v}{\mathrm{d}s}$', '(M1)').step(rf'$v={dots(vl(mp.mpf(s1)))}$ and $\frac{{\mathrm{{d}}v}}{{\mathrm{{d}}s}}={dots(dv(mp.mpf(s1)))}$', '(A1)').step(f'${approx(acc)}$ (m s$^{{-2}}$)', 'A1').slip(dv(mp.mpf(s1)), 'This is the rate of change with respect to distance. Multiply by v.').note('The velocity is given in terms of displacement, so use v times dv/ds.')
        s2 = s1 + r.int(1, 8)
        tm = mp.quad(lambda u: 1/vl(u), [0, s2])
        P = q.part(T(r'<p>By writing $\dfrac{\mathrm{d}t}{\mathrm{d}s}=\dfrac{1}{v}$, find the time that the particle takes to reach $s=§$.</p>', q.g('s2', s2)), 3).ans('value', tm, sf=True).step(rf'$t=\int_0^{{{s2}}}\frac{{1}}{{{vt}}}\,\mathrm{{d}}s$', '(M1)(A1)').step(f'${approx(tm)}$ (s)', 'A1').note('Velocity is ds/dt. Turn it upside down and integrate with respect to s.', 'Calculation → integral, with s as the variable x.')


@family('calc.optimise_calc', 'Optimization with a calculator', {'journey': ['SL5.8', 'SL2.10', 'SL2.1'], 'inscribed': ['SL5.8', 'SL2.10', 'SL5.11'], 'can': ['SL5.8', 'SL3.1', 'SL2.10']}, (2,), 'A', {'journey': 4, 'inscribed': 3, 'can': 3}, points='ABCDP')
def optimise_calc(q, r, route):
    if route == 'journey':
        a, L = R(r.int(8, 30), 10), R(r.int(40, 90), 10)
        v1, v2 = R(r.int(18, 45), 10), R(r.int(60, 120), 10)
        need(v2 - v1 >= 2)
        who, slow, fast, where = r.choice([('A walker', 'walks across the sand', 'jogs along the straight road', 'in the desert'), ('A swimmer', 'swims', 'runs along the straight beach', 'in the sea'), ('A cyclist', 'rides across the field', 'rides along the straight road', 'in a field')])
        f = sp.sqrt(a**2 + x**2)/v1 + (L-x)/v2
        fl = lam(f)
        xm = F_(a)*F_(v1)/mp.sqrt(F_(v2)**2-F_(v1)**2)
        need(.2 < xm < L-1 and abs(xm-mp.nint(xm)) > .02)
        ln = {'jogs along the straight road': 'road', 'runs along the straight beach': 'beach', 'rides along the straight road': 'road'}[fast]
        q.stem = T(r'<p>§ is at the point $A$ §, $§$ km from the nearest point, $B$, of a straight §. The destination, $C$, is on the §, $§$ km from $B$. The person § in a straight line at $§$ km h$§$ to a point $P$ between $B$ and $C$, and then § at $§$ km h$§$ to $C$. Let $BP=x$ km.</p>', who, where, q.g('a', a, dstr(a)), ln, ln, q.g('L', L, dstr(L)), slow, q.g('v1', v1, dstr(v1)), '^{' + S('-1') + '}', fast.replace(' straight', ''), q.g('v2', v2, dstr(v2)), '^{' + S('-1') + '}')
        g = Plane(300, 170).seg((0, 0), (10, 0)).seg((0, 0), (0, 4), True).seg((0, 4), (3.5, 0)).text((0, 4), 'A', -4, -12).text((0, 0), 'B', -6, 13).text((3.5, 0), 'P', 0, 13).text((10, 0), 'C', 4, 13).mid((0, 0), (0, 4), dstr(a)).dot((0, 4)).dot((3.5, 0)).dot((10, 0)).text((1.75, 0), 'x', 0, 11, True)
        q.figure = g.svg()
        q.stem += '{FIG}'
        ft = rf'\frac{{\sqrt{{x^2+{dstr(a**2)}}}}}{{{dstr(v1)}}}+\frac{{{dstr(L)}-x}}{{{dstr(v2)}}}'
        P = q.part('<p>Find an expression, in terms of $x$, for the total time in hours.</p>', 3).ans('expr', f, ft).step(f'$AP=\\sqrt{{x^2+{dstr(a**2)}}}$', 'A1').step('attempt to divide a distance by a speed', '(M1)').step(f'${ft}$', 'A1').note('Find both distances in terms of x. Time is distance divided by speed.')
        P = q.part('<p>Find the value of $x$ that gives the least total time.</p>', 2).ans('value', xm, f'x={sf3(xm)}', sf=True).step('attempt to find the minimum of the graph or to solve $T' + DASH + '(x)=0$', '(M1)').step(f'$x={approx(xm)}$', 'A1').note('Draw the graph of your expression for x between 0 and the full distance.', 'Grapher → Calculate → Minimum.')
        dT = (F_(a)/F_(v1) + F_(L)/F_(v2) - fl(xm))*60
        need(dT > .5)
        P = q.part('<p>Find how many minutes this route saves, compared with going straight to $B$ and then to $C$.</p>', 3).ans('value', dT, sf=True).step(f'least time ${dots(fl(xm))}$ hours', '(A1)').step(rf'$\frac{{{dstr(a)}}}{{{dstr(v1)}}}+\frac{{{dstr(L)}}}{{{dstr(v2)}}}={dots(fl(mp.mpf(0)))}$ hours', '(A1)', (F_(a)/F_(v1) + F_(L)/F_(v2), fl(mp.mpf(0)))).step(f'saving ${approx(dT)}$ minutes', 'A1').slip(dT/60, 'This is in hours. Multiply by 60.').note('Going through B means x = 0. Subtract the two times before you round, and change hours to minutes.')
    elif route == 'inscribed':
        kind = r.choice(['cos', 'exp', 'para'])
        a, b = r.int(2, 9), r.int(1, 4)
        if kind == 'cos':
            f, ft, hi = a*sp.cos(x/b), rf'{a}\cos\left({tx(x/b)}\right)', mp.pi*b/2
            dom, dg = tx(pi*b/2), pi*b/2
            dom = (-pi*R(b, 2), pi*R(b, 2))
        elif kind == 'exp':
            f, ft, hi = a*sp.exp(-x**2/b**2), rf'{a}\mathrm{{e}}^{{{tx(-x**2/b**2)}}}', mp.mpf(4*b)
            dom = None
        else:
            m = r.int(2, 6)
            f, ft, hi = m*m - x**2 + 0, rf'{m*m}-x^2', mp.mpf(m)
            f, ft = R(a, 4)*(m*m - x**2), lin([(R(a, 4)*m*m, ''), (-R(a, 4), 'x^2')])
            dom = (-m, m)
        A = lam(2*x*f)
        xm = root(lam(sp.diff(2*x*f, x)), mp.mpf('0.01'), hi*mp.mpf('0.6') if kind == 'exp' else hi)
        need(abs(xm-mp.nint(xm)) > .02)
        dm = T(r'for $§\leq x\leq§$', q.g('lo', dom[0]), q.g('hi', dom[1])) if dom else r'for $x\in\mathbb{R}$'
        q.stem = T('<p>A rectangle has two vertices on the $x$-axis and two vertices on the curve $y=§$, §. The rectangle is above the $x$-axis and is symmetric about the $y$-axis. One of its vertices is at $\\left(x,\\,§\\right)$, where $x&gt;§$.</p>', q.g('f', f, ft), dm, S('0'), S('0'))
        at = {'cos': rf'{2*a}x\cos\left({tx(x/b)}\right)', 'exp': rf'{2*a}x\mathrm{{e}}^{{{tx(-x**2/b**2)}}}', 'para': rf'2x\left({ft}\right)'}[kind]
        P = q.part('<p>Write down an expression for the area of the rectangle, in terms of $x$.</p>', 2).ans('expr', 2*x*f, at).step('width $2x$', 'A1').step(f'area ${at}$', 'A1').slip(x*f, 'The rectangle goes from −x to x, so its width is 2x.').note('The rectangle has the same width on both sides of the y-axis.')
        P = q.part('<p>Find the greatest possible area of the rectangle.</p>', 3).ans('value', A(xm), sf=True).step('attempt to find the maximum of the area', '(M1)').step(f'$x={dots(xm)}$', '(A1)').step(f'greatest area ${approx(A(xm))}$', 'A1').slip(xm, 'This is the value of x. The question asks for the area.').note('Draw the graph of the area and read the y-coordinate of the maximum.', 'Grapher → Calculate → Maximum.')
        tot = 2*mp.quad(lam(f), [0, hi]) if kind != 'exp' else None
        if kind == 'exp':
            w = A(xm)/lam(f)(xm)
            P = q.part('<p>Find the perimeter of this rectangle.</p>', 2).ans('value', 2*(2*xm + lam(f)(xm)), sf=True, band=2*(2*back(xm) + lam(f)(back(xm)))).step(f'height ${dots(lam(f)(xm))}$', '(A1)').step(f'${approx(2*(2*xm + lam(f)(xm)))}$', 'A1').note('Use the x-value of the maximum to find both the width and the height.')
        else:
            P = q.part('<p>Find the percentage of the region between the curve and the $x$-axis that is inside this rectangle.</p>', 3).ans('value', 100*A(xm)/tot, pc(100*A(xm)/tot), sf=True, band=100*back(A(xm))/back(tot)).step('attempt to integrate the function over its domain', '(M1)').step(f'${dots(tot)}$', 'A1').step(f'${approx(100*A(xm)/tot, chr(92)+"%")}$', 'A1').note('Find the area under the curve with technology, and divide.')
    else:
        Vv = r.int(20, 90)*10
        c1, c2 = r.int(2, 5), r.int(6, 12)
        what = r.choice(['tin', 'can', 'container'])
        rr = sp.Symbol('r')
        q.stem = T(r'<p>A closed § has the shape of a cylinder with radius $r$ cm and height $h$ cm. Its volume is $§$ cm$§$. The material for the curved surface costs $§$ cents per $100$ cm$§$, and the material for the top and the base costs $§$ cents per $100$ cm$§$.</p>'.replace('$100$', '$§$'), what, q.g('V', Vv), '^{' + S('3') + '}', q.g('c1', c1), q.g('u', 100), '^{' + S('2') + '}', q.g('c2', c2), q.g('u', 100), '^{' + S('2') + '}')
        C = (R(2*c1*Vv, 100)/rr + R(2*c2, 100)*pi*rr**2)
        ct = rf'\frac{{{dstr(R(2*c1*Vv, 100))}}}{{r}}+{dstr(R(2*c2, 100))}\pi r^2'
        P = q.part(T('<p>Show that the total cost, $K$ cents, of the material is given by $K=§$.</p>', q.g('C', C, ct)), 4).proof().step(rf'$h=\frac{{{Vv}}}{{\pi r^2}}$', 'A1').step(rf'cost of the curved surface: $\frac{{{c1}}}{{100}}\times2\pi rh=\frac{{{dstr(R(2*c1*Vv, 100))}}}{{r}}$', 'M1A1').step(rf'cost of the top and the base: $\frac{{{c2}}}{{100}}\times2\pi r^2={dstr(R(2*c2, 100))}\pi r^2$', 'A1').step(f'$K={ct}$', 'AG').note('Use the volume to remove h. Then multiply each area by its own cost.')
        r0 = mp.cbrt(mp.mpf(2*c1*Vv)/(4*c2*mp.pi))
        C0 = lam(C, rr)(r0)
        P = q.part('<p>Find the value of $r$ for which the cost is least, and find this least cost.</p>', 3).ans('tuple', (r0, C0), f'r={sf3(r0)},\\;K={sf3(C0)}', names=('r', 'K'), sf=True).step(f"attempt to find the minimum of the graph or to solve $K{DASH}(r)=0$", '(M1)').step(f'$r={sf3(r0)},\\;K={sf3(C0)}$ &nbsp; $({dots(r0)},\\;{dots(C0)})$', 'A1A1').note('Draw the graph of K for positive r and use the minimum tool.', 'Grapher → Calculate → Minimum.')
        h0 = Vv/(mp.pi*r0**2)
        P = q.part(T('<p>Find the height of this §.</p>', what), 1).ans('value', h0, sf=True, band=Vv/(mp.pi*back(r0)**2)).step(f'${approx(h0)}$ (cm)', 'A1').note('Put the unrounded radius into the formula for the volume.')


@family('calc.rates_calc', 'Related rates of change', {'cone': ['AHL5.14', 'SL3.1'], 'moving_apart': ['AHL5.14', 'SL3.2'], 'angle': ['AHL5.14', 'SL3.3', 'AHL5.15']}, (2,), 'A', {'cone': 4, 'moving_apart': 4, 'angle': 4}, points='OP')
def rates_calc(q, r, route):
    pw = lambda s: '^{' + S(s) + '}'
    if route == 'cone':
        Rr, H = r.int(4, 15), r.int(12, 40)
        need(Rr < H)
        rate = r.int(5, 60)
        what = r.choice(['A paper cup', 'A water tank', 'A funnel that is closed at the bottom', 'A glass'])
        scale = 'm' if 'tank' in what else 'cm'
        if scale == 'm':
            Rr, H, rate = R(r.int(4, 9), 2), R(r.int(10, 18), 2), R(r.int(2, 15), 10)
        ratio = R(Rr)/H
        h1 = R(r.int(int(H*2*R(1, 4)), int(H*2) - 2), 2)
        q.stem = T(r'<p>§ has the shape of a cone with its vertex at the bottom. Its radius at the top is $§$ § and its height is $§$ §. Water flows into it at a constant rate of $§$ §$§$ per minute. When the depth of the water is $h$ §, the volume of the water is $V$ §$§$.</p>', what, q.g('Rr', Rr, dstr(R(Rr))), scale, q.g('H', H, dstr(R(H))), scale, q.g('rate', rate, dstr(R(rate))), scale, pw('3'), scale, scale, pw('3'))
        c = ratio**2/3
        P = q.part(T(r'<p>Show that $V=§$.</p>', q.g('Vf', c*pi*sp.Symbol('h')**3, rf'{tx(c)}\pi h^3')), 2).proof().step(rf'similar triangles: the radius of the water surface is ${tx(ratio)}h$', 'M1').step(rf'$V=\frac{{1}}{{3}}\pi\left({tx(ratio)}h\right)^2h$', 'A1', (ratio**2/3, c)).step(rf'$V={tx(c)}\pi h^3$', 'AG').note('The water forms a smaller cone with the same shape. Write its radius in terms of its depth.')
        v = F_(rate)/(3*F_(c)*mp.pi*F_(h1)**2)
        P = q.part(T('<p>Find the rate at which the depth of the water is increasing when the depth is $§$ §.</p>', q.g('h1', h1, dstr(h1)), scale), 4).ans('value', v, sf=True).step(rf'$\frac{{\mathrm{{d}}V}}{{\mathrm{{d}}h}}={tx(3*c)}\pi h^2$', 'A1').step(r'$\frac{\mathrm{d}V}{\mathrm{d}t}=\frac{\mathrm{d}V}{\mathrm{d}h}\times\frac{\mathrm{d}h}{\mathrm{d}t}$', '(M1)').step(rf'${dstr(R(rate))}={tx(3*c)}\pi\times{dstr(h1)}^2\times\frac{{\mathrm{{d}}h}}{{\mathrm{{d}}t}}$', '(A1)', (F_(rate), 3*F_(c)*mp.pi*F_(h1)**2*v)).step(f'${approx(v)}$ ({scale} per minute)', 'A1').note('Differentiate V with respect to h, and connect the rates with the chain rule. Put the depth in only after you have differentiated.')
        tm = F_(c)*mp.pi*F_(h1)**3/F_(rate)
        P = q.part(T('<p>Initially there is no water. Find the time that the water takes to reach this depth.</p>'), 2).ans('value', tm, sf=True).step(rf'$\frac{{{tx(c)}\pi\times{dstr(h1)}^3}}{{{dstr(R(rate))}}}$', '(M1)').step(f'${approx(tm)}$ (minutes)', 'A1').note('The flow is constant, so divide the volume by the rate.')
    elif route == 'moving_apart':
        v1, v2, ang = r.int(12, 60), r.int(12, 60), r.int(40, 140)
        need(v1 != v2 and ang != 90)
        a0 = r.int(5, 40)
        t1 = R(r.int(1, 6), 2)
        what, u = r.choice([('ship', 'port'), ('car', 'junction'), ('cyclist', 'crossroads'), ('train', 'station')])
        if what == 'cyclist':
            v1, v2 = r.int(12, 25), r.int(12, 25)
            need(v1 != v2)
        q.stem = T(r'<p>Two straight routes leave a §, $O$, and the angle between them is $§^\circ$. A § moves along the first route at $§$ km h$§$. At noon it is at $O$. Another § moves along the second route away from $O$ at $§$ km h$§$. At noon it is $§$ km from $O$. After $t$ hours the distance between them is $s$ km.</p>', u, q.g('ang', ang), what, q.g('v1', v1), pw('-1'), what, q.g('v2', v2), pw('-1'), q.g('a0', a0))
        c = mp.cos(deg(ang))
        s_ = lambda u_: mp.sqrt((v1*u_)**2 + (a0+v2*u_)**2 - 2*v1*u_*(a0+v2*u_)*c)
        s1 = s_(F_(t1))
        A1, B1 = v1*F_(t1), a0 + v2*F_(t1)
        P = q.part(T('<p>Find the value of $s$ when $t=§$.</p>', q.g('t1', t1, dstr(t1))), 3).ans('value', s1, f's={sf3(s1)}', sf=True).step(f'distances from $O$: ${dstr(v1*t1)}$ and ${dstr(a0+v2*t1)}$', '(A1)', (v1*t1, A1), (a0+v2*t1, B1)).step('attempt to use the cosine rule', '(M1)').step(f'$s={approx(s1)}$ (km)', 'A1').note('Find both distances from O at this time. Then use the cosine rule.', 'Settings → Angle measure → Degrees.')
        ds = (A1*v1 + B1*v2 - c*(v1*B1 + A1*v2))/s1
        s1b = back(s1)
        need(ds > 3)
        P = q.part(T('<p>Find the rate at which the distance between them is increasing at this time.</p>'), 5).ans('value', ds, sf=True, band=(A1*v1 + B1*v2 - c*(v1*B1 + A1*v2))/s1b).step(rf'$s^2=x^2+y^2-2xy\cos {ang}^\circ$, where $x$ and $y$ are the distances from $O$', '(A1)').step('attempt to differentiate with respect to $t$', 'M1').step(rf'$2s\frac{{\mathrm{{d}}s}}{{\mathrm{{d}}t}}=2x\frac{{\mathrm{{d}}x}}{{\mathrm{{d}}t}}+2y\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}t}}-2\cos {ang}^\circ\left(y\frac{{\mathrm{{d}}x}}{{\mathrm{{d}}t}}+x\frac{{\mathrm{{d}}y}}{{\mathrm{{d}}t}}\right)$', 'A1').step(f'substitutes $x={dstr(v1*t1)}$, $y={dstr(a0+v2*t1)}$ and the two speeds', '(M1)').step(f'${approx(ds)}$ (km h$^{{-1}}$)', 'A1').alt('Using a function of time').step(rf'$s(t)=\sqrt{{\left({v1}t\right)^2+\left({a0}+{v2}t\right)^2-2\times{v1}t\left({a0}+{v2}t\right)\cos {ang}^\circ}}$', '(M1)A1').step(f"recognises that the rate is $s{DASH}({dstr(t1)})$", '(M1)').step('uses technology to find the derivative', '(A1)').step(f'${approx(ds)}$ (km h$^{{-1}}$)', 'A1').note('Differentiate the cosine rule, with the product rule for xy. You can also write s as a function of t and let the calculator differentiate.', 'Calculation → diff, with t as the variable x.')
    else:
        d = r.int(20, 150)
        v = R(r.int(10, 60), 10)
        what, one = r.choice([('A balloon', 'balloon'), ('A drone', 'drone'), ('A lift on the outside of a building', 'lift')])
        h1 = r.int(int(d*.3)+1, int(d*1.6))
        need(one != 'lift' or h1 < 140)
        q.stem = T(r'<p>§ rises vertically from level ground at a constant speed of $§$ m s$§$. It is watched from a point $P$ on the ground, $§$ m from the point where it started. After $t$ seconds its height is $h$ m and its angle of elevation from $P$ is $\theta$ radians.</p>', what, q.g('v', v, dstr(v)), pw('-1'), q.g('d', d))
        P = q.part(r'<p>Write down an expression for $\theta$ in terms of $h$.</p>', 1).ans('expr', sp.atan(sp.Symbol('h')/d), rf'\theta=\arctan\left(\frac{{h}}{{{d}}}\right)').step(rf'$\theta=\arctan\left(\frac{{h}}{{{d}}}\right)$', 'A1').note('The height is opposite the angle and the distance on the ground is adjacent.')
        w = F_(v)*d/(d*d + mp.mpf(h1)**2)
        P = q.part(T(rf'<p>Find the rate of change of $\theta$, in radians per second, when the height of the {one} is $§$ m.</p>', q.g('h1', h1)), 4).ans('value', w, sf=True).step(r'$\frac{\mathrm{d}\theta}{\mathrm{d}t}=\frac{\mathrm{d}\theta}{\mathrm{d}h}\times\frac{\mathrm{d}h}{\mathrm{d}t}$', '(M1)').step(rf'$\frac{{\mathrm{{d}}\theta}}{{\mathrm{{d}}h}}=\frac{{{d}}}{{{d*d}+h^2}}$', 'A1').step(rf'$\frac{{{d}}}{{{d*d}+{h1}^2}}\times{dstr(v)}$', '(A1)').step(f'$={approx(w)}$', 'A1').note('Differentiate arctan with the chain rule and multiply by the speed. The angle must be in radians.')
        h2 = mp.sqrt(F_(v)*d/(w/2) - d*d)
        P = q.part(T(rf'<p>Find the height of the {one} when the rate of change of $\theta$ is half of its value in part (b).</p>'), 3).ans('value', h2, sf=True, band=mp.sqrt(F_(v)*d/(back(w)/2) - d*d)).step(rf'$\frac{{{dstr(v*d)}}}{{{d*d}+h^2}}=\frac{{1}}{{2}}\times{dots(w)}$', 'M1A1', (F_(v)*d/(d*d+h2**2), w/2)).step(f'$h={approx(h2)}$ (m)', 'A1').slip(mp.mpf(2*h1), 'The rate is not proportional to the height.').note('Put your expression for the rate equal to half of your answer and solve for h.', 'Equations → solver, or Grapher → Intersection.')




@family('vec.motion_calc', 'Moving objects and vectors', {'closest': ['AHL3.14', 'AHL3.13', 'SL5.8'], 'two_objects': ['AHL3.14', 'AHL3.15'], 'speed_direction': ['AHL3.12', 'AHL3.14', 'AHL3.13']}, (2,), 'A', {'closest': 4, 'two_objects': 4, 'speed_direction': 3}, points='AB')
def motion_vec(q, r, route):
    ve = lambda *a_: V(*a_)
    if route == 'closest':
        P0, v = ve(r.int(-30, 30), r.int(-30, 30), r.int(5, 25)), ve(r.nz(-9, 9), r.nz(-9, 9), r.nz(-3, 3))
        den = v.dot(v)
        tm = -R(P0.dot(v), den)
        need(1 < tm < 12 and tm.q > 1)
        need(P0[2] + v[2]*20 > 0 or v[2] > 0 or tm*(-v[2]) < P0[2] - 1)
        what = r.choice(['A drone', 'A model plane', 'A small helicopter'])
        dist = mp.sqrt(F_((P0+tm*v).dot(P0+tm*v)))
        need(dist > 4)
        q.stem = T(r'<p>§ flies in a straight line at a constant velocity. Its position after $t$ seconds, relative to a control station at the origin on horizontal ground, is $\boldsymbol{r}=§+t§$, where distances are in metres.</p>', what, q.g('P0', tuple(P0), col(P0)), q.g('v', tuple(v), col(v)))
        w = what.split()[-1]
        P = q.part(T('<p>Find the speed of the §.</p>', w), 2).ans('value', mp.sqrt(den), sf=True).step(rf'$\sqrt{{{"+".join((br(c) if c < 0 else str(c)) + "^2" for c in v)}}}$', '(M1)').step(f'${approx(mp.sqrt(den))}$ (m s$^{{-1}}$)', 'A1').note('Speed is the magnitude of the velocity vector.')
        e = lin([(den, 't^2'), (2*P0.dot(v), 't'), (P0.dot(P0), '')])
        P = q.part(T('<p>Find the time at which the § is closest to the control station.</p>', w), 4).ans('value', F_(tm), f't={sf3(F_(tm))}', sf=True).step('attempt to find the distance from the origin, or to use a scalar product that is zero', 'M1').step(rf'distance $=\sqrt{{{e}}}$', 'A1').step('attempt to find the minimum', '(M1)').step(f'$t={approx(F_(tm))}$ (s)', 'A1').alt('Using perpendicular vectors').step(r'$\boldsymbol{r}\cdot\boldsymbol{v}=0$', 'M1').step(f'${lin([(P0.dot(v), ""), (den, "t")])}=0$', 'A1', (P0.dot(v)+den*tm, 0)).step('attempt to solve for $t$', '(M1)').step(f'$t={approx(F_(tm))}$ (s)', 'A1').note('At the closest point the position vector is perpendicular to the velocity. You can also find the minimum of the distance on a graph.', 'Grapher → draw the distance → Calculate → Minimum.')
        tb = back(F_(tm))
        db = mp.sqrt(sum((F_(a_)+tb*F_(b_))**2 for a_, b_ in zip(P0, v)))
        P = q.part('<p>Find this least distance.</p>', 2).ans('value', dist, sf=True, band=db).step(f'substitutes $t={dots(F_(tm))}$ into the distance', '(M1)').step(f'${approx(dist)}$ (m)', 'A1').note('Put the time into the position vector and find its length.')
    elif route == 'two_objects':
        s1, s2 = r.int(2, 6), r.int(2, 6)
        need(s1 != s2)
        X = ve(r.int(-20, 25), r.int(-20, 25), r.int(8, 25))
        u, v = ve(r.nz(-7, 7), r.nz(-7, 7), r.nz(-3, 3)), ve(r.nz(-7, 7), r.nz(-7, 7), r.nz(-3, 3))
        P0, Q0 = X - s1*u, X - s2*v
        need(u.cross(v).norm() != 0 and P0[2] > 1 and Q0[2] > 1 and (u[2] > 0 or v[2] > 0))
        q.stem = T(r'<p>The positions of two drones, $A$ and $B$, after $t$ seconds are given by $\boldsymbol{r}_A=§+t§$ and $\boldsymbol{r}_B=§+t§$, where distances are in metres.</p>'.replace('_A', r'_{\mathrm{A}}').replace('_B', r'_{\mathrm{B}}'), q.g('P0', tuple(P0), col(P0)), q.g('u', tuple(u), col(u)), q.g('Q0', tuple(Q0), col(Q0)), q.g('v', tuple(v), col(v)))
        P = q.part('<p>Show that the paths of the drones cross, and find the coordinates of the point where they cross.</p>', 4).ans('tuple', tuple(X), co(X))
        P.step(r'attempt to equate two position vectors with different parameters $\lambda$ and $\mu$', 'M1').step(rf'solves two of the equations to get $\lambda={s1}$ and $\mu={s2}$', 'A1').step('checks that these values satisfy the third equation', 'R1', (P0[2]+s1*u[2], Q0[2]+s2*v[2])).step(f'${co(X)}$', 'A1').note('Use different letters for the two parameters. Two equations give the values, and the third one is the check.', 'Equations → system with 2 unknowns.')
        P = q.part('<p>Determine whether the drones collide.</p>', 1).proof().step(f'$A$ is at this point when $t={s1}$ and $B$ when $t={s2}$, so they do not collide', 'R1').note('A collision needs the same place at the same time.')
        W, dv = P0-Q0, u-v
        f = lambda s: mp.sqrt(sum((F_(a_)+s*F_(b_))**2 for a_, b_ in zip(W, dv)))
        tm = -R(W.dot(dv), dv.dot(dv))
        need(tm > R(1, 2) and tm.q > 1 and f(F_(tm)) > .3)
        P = q.part('<p>Find the least distance between the drones.</p>', 3).ans('value', f(F_(tm)), sf=True).step(rf'$\boldsymbol{{r}}_{{\mathrm{{A}}}}-\boldsymbol{{r}}_{{\mathrm{{B}}}}={col(W)}+t{col(dv)}$', '(A1)').step(f'attempt to find the minimum of the length of this vector &nbsp; $(t={dots(F_(tm))})$', '(M1)').step(f'${approx(f(F_(tm)))}$ (m)', 'A1').note('Subtract the two positions at the same time t. Then find the least length on a graph.', 'Grapher → Calculate → Minimum.')
    else:
        P0 = ve(r.int(-12, 12), r.int(-12, 12), 0)
        d = ve(r.nz(-6, 6), r.nz(-6, 6), r.int(1, 5))
        need(math.gcd(math.gcd(abs(d[0]), abs(d[1])), d[2]) == 1)
        L = mp.sqrt(F_(d.dot(d)))
        need(abs(L-mp.nint(L)) > .01)
        sp_ = r.int(20, 90)
        what = r.choice(['A plane', 'A rocket', 'A bird'])
        if what == 'A bird':
            sp_ = r.int(6, 18)
        w = what.split()[1]
        q.stem = T(r'<p>§ leaves the ground at the point $A§$ and moves in a straight line in the direction of the vector $§$, at a constant speed of $§$ m s$§$. The $xy$-plane is horizontal ground, the $z$-axis is vertical, and distances are in metres.</p>', what, q.g('A', tuple(P0), co(P0)), q.g('d', tuple(d), col(d)), q.g('s', sp_), '^{' + S('-1') + '}')
        vv = tuple(sp_*F_(c)/L for c in d)
        vt = r'\begin{pmatrix}' + r'\\'.join(sf3(c) for c in vv) + r'\end{pmatrix}'
        P = q.part(T('<p>Find the velocity vector of the §.</p>', w), 3).ans('tuple', vv, vt, sf=True).step(rf'magnitude of the direction vector: $\sqrt{{{d.dot(d)}}}={dots(L)}$', '(A1)').step(rf'$\frac{{{sp_}}}{{\sqrt{{{d.dot(d)}}}}}{col(d)}$', '(M1)').step(f'${vt}$', 'A1').slip(tuple(sp_*F_(c) for c in d), 'The direction vector does not have length 1. Divide by its length first.').note('Make the direction a unit vector, and multiply by the speed.')
        H = r.int(3, 30)*(10 if what != 'A bird' else 1)
        th = H/vv[2]
        P = q.part(T('<p>Find the time that the § takes to reach a height of $§$ m.</p>', w, q.g('H', H)), 2).ans('value', th, sf=True, band=H/back(vv[2])).step(f'${dots(vv[2])}\\,t={H}$', '(M1)').step(f'$t={approx(th)}$ (s)', 'A1').note('Only the vertical component changes the height.')
        an = D(mp.asin(F_(d[2])/L))
        P = q.part(T('<p>Find the angle that the path of the § makes with the ground.</p>', w), 2).ans('value', an, sf3(an) + r'^\circ', sf=True).step(rf'$\sin\theta=\frac{{{d[2]}}}{{\sqrt{{{d.dot(d)}}}}}$', '(M1)').step(rf'$\theta={approx(an, chr(94)+chr(92)+"circ")}$', 'A1').slip(90-an, 'This is the angle with the vertical.').note('Compare the vertical component with the length of the vector.', 'Settings → Angle measure → Degrees.')
