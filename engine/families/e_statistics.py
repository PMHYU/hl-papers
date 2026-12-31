import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes

R, pi = sp.Rational, sp.pi
x, m, n = sp.symbols('x m n')
LT, GT = '&lt;', '&gt;'
F_ = lambda v: mp.mpf(str(sp.N(v, 30))) if isinstance(v, sp.Basic) else mp.mpf(v)
Phi = mp.ncdf
inv = lambda p: mp.sqrt(2)*mp.erfinv(2*mp.mpf(p) - 1)
dec = lambda q: tx(q) if sp.sympify(q).q == 1 else str(float(q))
back = lambda v: mp.mpf(sf3(v).replace(r'\,', ''))
Pr, Ex, Va = r'\mathrm{P}', r'\mathrm{E}', r'\mathrm{Var}'
bpmf = lambda N, p, k: mp.binomial(N, k)*mp.mpf(p)**k*(1-mp.mpf(p))**(N-k)
btail = lambda N, p, k: mp.fsum(bpmf(N, p, j) for j in range(k, N+1))
fr = lambda a, b: rf'\frac{{{a}}}{{{b}}}'


@family('stat.production', 'Normal and binomial models in production',
        {'grading': ['SL4.9', 'SL4.8', 'SL4.12', 'SL4.6'], 'two_machines': ['AHL4.13', 'SL4.9', 'SL4.8', 'SL4.6'], 'guarantee': ['SL4.12', 'SL4.9', 'SL4.7', 'SL4.6']},
        (2,), 'B', {'grading': 3, 'two_machines': 4, 'guarantee': 4}, points='AB')
def production(q, r, route):
    if route == 'grading':
        sent, one, many, var, u, mr, sr, box, boxes = r.choice([
            ('The masses of apples grown in an orchard', 'apple', 'apples', 'mass', 'g', (140, 180), (12, 22), 'bag', 'bags'),
            ('The masses of eggs laid by hens on a farm', 'egg', 'eggs', 'mass', 'g', (57, 66), (4, 7), 'box', 'boxes'),
            ('The lengths of cucumbers grown in a greenhouse', 'cucumber', 'cucumbers', 'length', 'cm', (27, 34), (2, 4), 'crate', 'crates'),
            ('The masses of potatoes grown on a farm', 'potato', 'potatoes', 'mass', 'g', (180, 240), (20, 35), 'sack', 'sacks')])
        mu, sd = r.int(*mr), r.int(*sr)
        a = round(mu - r.uniform(1.0, 1.7)*sd)
        p = r.int(15, 40)
        low = Phi(mp.mpf(a - mu)/sd)
        need(.04 < low < .17)
        L = mu + inv(1 - mp.mpf(p)/100)*sd
        c = mp.mpf(p)/100/(1 - low)
        N, k = r.choice([6, 8, 10, 12, 15]), r.int(2, 6)
        need(abs(k - N*c) < 2.2 and k < N)
        d = btail(N, c, k)
        M, j = r.int(5, 12), r.int(1, 5)
        need(.12 < d < .88 and j < M and abs(j - M*d) < 1.8)
        e = bpmf(M, d, j)
        t = r.choice([w for w in (1, 2, 3, 5) if w/100 < low*.6])
        mu2 = a - inv(mp.mpf(t)/100)*sd
        big = 'heavier' if var == 'mass' else 'longer'
        q.stem = (f'<p>{sent} are normally distributed with mean ${q.g("mu", mu)}$ {u} and standard deviation ${q.g("sd", sd)}$ {u}.</p>'
                  f'<p>Any {one} with a {var} less than ${q.g("a", a)}$ {u} is rejected.</p>')
        P = q.part(f'<p>Find the probability that a randomly chosen {one} is rejected.</p>', 2).ans('value', low, sf=True)
        P.step(rf'${Pr}(X{LT}{a})$ &nbsp; <b>or</b> &nbsp; a normal curve with the correct region shaded', '(M1)').step(f'$={approx(low)}$', 'A1').slip(1 - low, 'That is the probability that it is accepted.').note('Write down the probability statement before you use the calculator. It earns the method mark.', 'Distributions → Normal, then shade the left-hand region.')
        P = q.part(f'<p>The {"heaviest" if var == "mass" else "longest"} ${q.g("p", p)}\\%$ of all the {many} are classed as large. Find the least {var} of a large {one}.</p>', 2).ans('value', L, sf=True)
        P.step(rf'${Pr}(X{GT}w)={dec(R(p, 100))}$ &nbsp; <b>or</b> &nbsp; ${Pr}(X{LT}w)={dec(R(100-p, 100))}$', '(M1)').step(f'$w={approx(L)}\\;(\\text{{{u}}})$', 'A1').slip(2*mu - L, 'You used the area on the wrong side. Large means the top of the distribution.')
        P.note('The calculator needs the area to the left of the value, so subtract the percentage from 100.', 'Distributions → Normal → enter the area and read the bound, or invnorm(area, μ, σ).')
        P = q.part(f'<p>Find the probability that a randomly chosen {one} is large, given that it is not rejected.</p>', 3).ans('value', c, sf=True, band=mp.mpf(p)/100/(1 - back(low)))
        P.step(rf'recognises a conditional probability: $\frac{{{Pr}(\text{{large}})}}{{{Pr}(\text{{not rejected}})}}$', '(M1)').step(rf'$\frac{{{dec(R(p, 100))}}}{{1-{dots(low)}}}$', 'A1').step(f'$={approx(c)}$', 'A1').slip(mp.mpf(p)/100, 'That ignores the condition. Divide by the probability of not being rejected.').note('Every large one is also not rejected, so the top of the fraction is just P(large).')
        P = q.part(f'<p>The {many} that are not rejected are packed at random in {boxes} of ${q.g("N", N)}$. Find the probability that a {box} contains at least ${q.g("k", k)}$ large {many}.</p>', 3).ans('value', d, sf=True, band=btail(N, back(c), k))
        P.step(rf'recognises a binomial distribution with $n={N}$ and $p={dots(c)}$', '(M1)').step(rf'${Pr}(Y\geq {k})$ &nbsp; <b>or</b> &nbsp; $1-{Pr}(Y\leq {k-1})$', '(A1)').step(f'$={approx(d)}$', 'A1')
        P.slip(d - bpmf(N, c, k), f'You left out exactly {k}. “At least” includes it.').slip(btail(N, mp.mpf(p)/100, k), 'The packed ones have already passed the check, so use the conditional probability from part (c).').note('Use the probability from part (c): only those that were not rejected are packed.', f'Distributions → Binomial with the unrounded probability, then P(X ≥ {k}).')
        P = q.part(f'<p>A shop buys ${q.g("M", M)}$ of these {boxes}. Find the probability that exactly ${q.g("j", j)}$ of them contain at least ${q.g("k", k)}$ large {many}.</p>', 3).ans('value', e, sf=True, band=bpmf(M, back(d), j))
        P.step(rf'recognises a second binomial distribution, with $n={M}$ and $p={dots(d)}$', 'M1').step(rf'$\binom{{{M}}}{{{j}}}\times {dots(d)}^{{{j}}}\times {dots(1-d)}^{{{M-j}}}$', '(A1)').step(f'$={approx(e)}$', 'A1').note(f'Now one trial is a whole {box}, and the answer to part (d) is the probability of success.')
        P = q.part(f'<p>With a new type of seed or feed, only ${q.g("t", t)}\\%$ of the {many} have a {var} less than ${q.g("a", a)}$ {u}. The {"masses" if var == "mass" else "lengths"} are still normally distributed with the same standard deviation. Find the new mean.</p>'.replace('a new type of seed or feed', 'a new feed' if one == 'egg' else 'a new fertilizer'), 3).ans('value', mu2, sf=True)
        P.step(rf'$z={dots(inv(mp.mpf(t)/100))}$', '(A1)').step(rf'$\frac{{{a}-\mu}}{{{sd}}}={dots(inv(mp.mpf(t)/100))}$', 'M1', ((a - mu2)/sd, inv(mp.mpf(t)/100))).step(rf'$\mu={approx(mu2)}\;(\text{{{u}}})$', 'A1').slip(2*a - mu2, 'The z-value is negative here, because the value is below the mean.').note('The mean is unknown, so standardize: find z from the percentage, then solve for μ.', 'invnorm(area to the left, 0, 1) gives z.')
    elif route == 'two_machines':
        thing, things, verb, var, u, T0, w = r.choice([('bottle', 'bottles', 'fill', 'volume of water', 'ml', 500, 1), ('rod', 'rods', 'cut', 'length', 'mm', 250, .5), ('bag', 'bags', 'fill', 'mass of flour', 'g', 1000, 2), ('tin', 'tins', 'fill', 'mass of paint', 'g', 750, 1.5), ('candle', 'candles', 'make', 'height', 'mm', 180, .5)])
        s = lambda lo, hi: R(round(r.uniform(lo, hi)*w*10), 10)
        m1, m2 = T0 + s(-.8, 1.4), T0 + s(-1.4, .8)
        s1, s2 = s(1.6, 3), s(2.2, 4)
        lo, hi = T0 - round(r.uniform(3.4, 5)*w), T0 + round(r.uniform(3.4, 5)*w)
        need(m1 != m2 and s1 != s2)
        pa = r.choice([30, 35, 40, 45, 55, 60, 65, 70])
        acc = lambda mm, ss: Phi((hi - F_(mm))/F_(ss)) - Phi((lo - F_(mm))/F_(ss))
        a1, a2 = acc(m1, s1), acc(m2, s2)
        w1 = mp.mpf(pa)/100
        tot = w1*a1 + (1-w1)*a2
        rej = 1 - tot
        need(.04 < rej < .28 and abs(a1 - a2) > .04)
        ba = w1*(1-a1)/rej
        N = r.choice([20, 25, 30, 40, 50])
        k = round(float(N*rej)) + r.int(0, 2)
        need(k >= 1)
        tail = btail(N, rej, k+1)
        need(.04 < tail < .75)
        tg = R(round(1000*float(1 - (a1*r.uniform(.15, .85) + a2*r.uniform(.15, .85))/1)), 1000)
        lo_, hi_ = sorted([1-a1, 1-a2])
        tg = R(round(1000*float(lo_ + (hi_-lo_)*r.uniform(.2, .8))), 10)
        xx = (F_(tg)/100 - (1-a2))/(a2 - a1)
        need(.08 < xx < .92 and abs(xx - w1) > .05)
        q.stem = (f'<p>Two machines, $A$ and $B$, {verb} {things} in a factory. Machine $A$ produces ${q.g("pa", pa)}\\%$ of the {things} and machine $B$ produces the rest.</p>'
                  f'<p>The {var} is normally distributed for each machine. For machine $A$ the mean is ${q.g("m1", dec(m1))}$ {u} and the standard deviation is ${q.g("s1", dec(s1))}$ {u}. For machine $B$ the mean is ${q.g("m2", dec(m2))}$ {u} and the standard deviation is ${q.g("s2", dec(s2))}$ {u}.</p>'
                  f'<p>A {thing} is accepted if the {var} is between ${q.g("lo", lo)}$ {u} and ${q.g("hi", hi)}$ {u}. Otherwise it is rejected.</p>')
        P = q.part(f'<p>Find the probability that a {thing} produced by machine $A$ is accepted.</p>', 2).ans('value', a1, sf=True).step(rf'${Pr}({lo}{LT}X{LT}{hi})$ with the values for machine $A$', '(M1)').step(f'$={approx(a1)}$', 'A1').slip(1-a1, 'That is the probability that it is rejected.').note('Write the probability statement first, then use the calculator.', 'Distributions → Normal → the region between two values.')
        P = q.part(f'<p>Find the probability that a randomly chosen {thing} is accepted.</p>', 3).ans('value', tot, sf=True, band=w1*back(a1) + (1-w1)*back(a2))
        P.step(f'for machine $B$, ${Pr}(\\text{{accepted}})={dots(a2)}$', 'A1').step(rf'${dec(R(pa, 100))}\times {dots(a1)}+{dec(R(100-pa, 100))}\times {dots(a2)}$', 'M1', (w1*a1 + (1-w1)*a2, tot)).step(f'$={approx(tot)}$', 'A1').slip((a1+a2)/2, 'The machines do not produce equal numbers, so weight the two probabilities.').note('Draw a tree diagram: machine first, then accepted or rejected. Add the two branches you need.')
        P = q.part(f'<p>A randomly chosen {thing} is rejected. Find the probability that it was produced by machine $A$.</p>', 3).ans('value', ba, sf=True, band=w1*(1-back(a1))/(1-back(tot)))
        P.step(r"attempt to use Bayes' theorem or a conditional probability", 'M1').step(rf'$\frac{{{dec(R(pa, 100))}\times {dots(1-a1)}}}{{{dots(rej)}}}$', 'A1').step(f'$={approx(ba)}$', 'A1').slip(1-a1, 'That is the probability of rejection for machine A. The condition is the other way round.').note('The condition “rejected” goes in the denominator. Its probability is 1 minus your answer to part (b).')
        P = q.part(f'<p>A random sample of ${q.g("N", N)}$ {things} is taken from the whole production. Find the mean and the standard deviation of the number of rejected {things} in the sample.</p>', 3)
        P.ans('value', N*rej, sf=True, names=('mean',), band=N*(1-back(tot))).ans('value', mp.sqrt(N*rej*(1-rej)), sf=True, names=('standard deviation',), band=mp.sqrt(N*(1-back(tot))*back(tot)))
        P.step(f'recognises a binomial distribution with $n={N}$ and $p={dots(rej)}$', '(M1)').step(f'mean $={approx(N*rej)}$', 'A1').step(rf'standard deviation $=\sqrt{{{N}\times {dots(rej)}\times {dots(tot)}}}={approx(mp.sqrt(N*rej*(1-rej)))}$', 'A1', (mp.sqrt(N*rej*tot), mp.sqrt(N*rej*(1-rej)))).note('For a binomial distribution the mean is np and the variance is np(1 − p). Take the square root for the standard deviation.')
        P = q.part(f'<p>Find the probability that more than ${q.g("k", k)}$ of the {things} in the sample are rejected.</p>', 2).ans('value', tail, sf=True, band=btail(N, 1-back(tot), k+1)).step(rf'${Pr}(Y\geq {k+1})$ &nbsp; <b>or</b> &nbsp; $1-{Pr}(Y\leq {k})$', '(M1)').step(f'$={approx(tail)}$', 'A1').slip(btail(N, rej, k), f'“More than {k}” does not include {k}.').note(f'“More than {k}” means {k+1} or more.', 'Distributions → Binomial.')
        P = q.part(f'<p>The proportion of {things} produced by machine $A$ is changed so that ${q.g("tg", dec(tg))}\\%$ of all the {things} are rejected. Find the new percentage produced by machine $A$.</p>', 3).ans('value', 100*xx, sf3(100*xx) + r'\%', sf=True, band=100*(F_(tg)/100 - (1-back(a2)))/(back(a2) - back(a1)))
        P.step(rf'${dots(1-a1)}\times\frac{{p}}{{100}}+{dots(1-a2)}\left(1-\frac{{p}}{{100}}\right)={dec(tg/100)}$', 'M1A1', ((1-a1)*xx + (1-a2)*(1-xx), F_(tg)/100)).step(f'$p={approx(100*xx)}$, so ${sf3(100*xx)}\\%$', 'A1').note('Let p% come from A, so the rest come from B. The tree diagram is the same as in part (b).', 'Equations → solve the linear equation.')
    else:
        sent, one, many, u, rng = r.choice([('The lifetimes of a type of light bulb', 'bulb', 'bulbs', 'hours', (1100, 2200)), ('The lifetimes of a type of battery', 'battery', 'batteries', 'hours', (300, 700)), ('The lifetimes of a type of phone screen', 'screen', 'screens', 'days', (900, 1500)), ('The distances travelled by a type of tyre before it wears out', 'tyre', 'tyres', 'km', (32000, 48000))])
        v = 'distance' if one == 'tyre' else 'lifetime'
        step = 1000 if one == 'tyre' else 10
        mu0 = r.int(*rng)
        sd0 = mu0*r.uniform(.08, .14)
        rd = lambda val: int(round(val/step)*step)
        a, b = rd(mu0 - r.uniform(.5, 1.3)*sd0), rd(mu0 + r.uniform(.5, 1.5)*sd0)
        p1, p2 = int(round(100*float(Phi((a-mu0)/sd0)))), int(round(100*(1-float(Phi((b-mu0)/sd0)))))
        need(8 <= p1 <= 35 and 6 <= p2 <= 35 and p1 != p2)
        Z1, Z2 = inv(mp.mpf(p1)/100), inv(1 - mp.mpf(p2)/100)
        sg = (b-a)/(Z2-Z1)
        mu = a - Z1*sg
        g = rd(float(mu - r.uniform(1.4, 2.1)*float(sg)))
        need(g < a)
        pg = Phi((g-mu)/sg)
        need(.015 < pg < .1)
        gain, loss = R(r.int(8, 40), 10)*r.choice([1, 5]), R(r.int(15, 90), 10)*r.choice([1, 5])
        need(loss > 1.3*gain)
        gn, ls = F_(gain), F_(loss)
        E = gn*(1-pg) - ls*pg
        tgt = r.choice([500, 1000, 2000, 5000, 10000])
        need(E > .3)
        cond = mp.mpf(p2)/100/(1-pg)
        want = gain - R(r.choice([1, 2, 5]), 100)*gain
        want = R(int(want*100), 100)
        pn = (gn - F_(want))/(gn + ls)
        need(F_(want) > E*1.005 and .001 < pn < pg*.8)
        mu3 = g - inv(pn)*sg
        sfb = lambda t: rf'{int(t):,}'.replace(',', r'\,') if t >= 10000 else str(t)
        q.stem = (f'<p>{sent} are normally distributed with mean $\\mu$ {u} and standard deviation $\\sigma$ {u}. Of these {many}, ${q.g("p1", p1)}\\%$ have a {v} less than ${q.g("a", a, sfb(a))}$ {u} and ${q.g("p2", p2)}\\%$ have a {v} greater than ${q.g("b", b, sfb(b))}$ {u}.</p>')
        P = q.part(r'<p>Find the value of $\mu$ and the value of $\sigma$.</p>', 5).ans('value', mu, sf=True, names=('μ',)).ans('value', sg, sf=True, names=('σ',))
        P.step(rf'attempt to find an inverse normal value: ${dots(Z1)}$ or ${dots(Z2)}$', '(M1)').step(rf'$\frac{{{a}-\mu}}{{\sigma}}={dots(Z1)}$', 'A1', ((a-mu)/sg, Z1)).step(rf'$\frac{{{b}-\mu}}{{\sigma}}={dots(Z2)}$', 'A1', ((b-mu)/sg, Z2)).step(rf'$\mu={approx(mu)}$', 'A1').step(rf'$\sigma={approx(sg)}$', 'A1')
        P.note('Each percentage gives one z-value and one equation. For the upper value, use the area to the left.', 'invnorm(area, 0, 1) for each z-value, then Equations → system of two linear equations.')
        q.part_intro = ''
        P = q.part(f'<p>The company guarantees that each {one} has a {v} of at least ${q.g("g", g, sfb(g))}$ {u}. Find the probability that a randomly chosen {one} does not meet the guarantee.</p>', 2).ans('value', pg, sf=True, band=Phi((g-back(mu))/back(sg)))
        P.step(rf'${Pr}(X{LT}{sfb(g)})$', '(M1)').step(f'$={approx(pg)}$', 'A1').slip(1-pg, 'That is the probability that it meets the guarantee.').note('Use the unrounded mean and standard deviation. Small tail probabilities change noticeably when you round.')
        P = q.part(f'<p>The company makes a profit of ${q.g("gain", gain, f"{float(gain):.2f}")}$ euros on each {one} that meets the guarantee, and a loss of ${q.g("loss", loss, f"{float(loss):.2f}")}$ euros on each one that does not. Find the expected profit per {one}.</p>', 3).ans('value', E, sf=True, band=gn*(1-back(pg)) - ls*back(pg))
        P.step(rf'${float(gain):.2f}\times {dots(1-pg)}-{float(loss):.2f}\times {dots(pg)}$', 'M1A1', (gn*(1-pg) - ls*pg, E)).step(f'$={approx(E)}$ (euros)', 'A1').slip(gn*(1-pg) + ls*pg, 'A loss is a negative profit, so subtract it.').note('Multiply each outcome by its probability and add. A loss counts as negative.')
        P = q.part(f'<p>Find the expected total profit from the sale of ${q.g("tgt", tgt, sfb(tgt))}$ {many}.</p>', 1).ans('value', tgt*E, sf=True, band=tgt*back(E))
        P.step(rf'${sfb(tgt)}\times {dots(E)}={approx(tgt*E)}$ (euros)', 'A1').note('Multiply the unrounded expected profit by the number sold.')
        P = q.part(f'<p>A randomly chosen {one} meets the guarantee. Find the probability that it has a {v} greater than ${q.g("b", b, sfb(b))}$ {u}.</p>', 2).ans('value', cond, sf=True, band=mp.mpf(p2)/100/(1-back(pg)))
        P.step(rf'$\frac{{{dec(R(p2, 100))}}}{{{dots(1-pg)}}}$', 'M1').step(f'$={approx(cond)}$', 'A1').slip(mp.mpf(p2)/100, 'That ignores the condition that it meets the guarantee.').note('This is a conditional probability. The top is the percentage given at the start.')
        P = q.part(f'<p>The company improves the design. The mean increases and the {'distances' if one == 'tyre' else 'lifetimes'} are still normally distributed, but the standard deviation and the profit and loss on each {one} do not change. The expected profit per {one} is now ${q.g("want", want, f"{float(want):.2f}")}$ euros. Find the new mean.</p>', 5).ans('value', mu3, sf=True, band=g - inv(back(pn))*back(sg))
        P.step(f'lets $p$ be the new probability of not meeting the guarantee: ${float(gain):.2f}(1-p)-{float(loss):.2f}p={float(want):.2f}$', 'M1', (gn*(1-pn) - ls*pn, F_(want))).step(f'$p={dots(pn)}$', 'A1').step(rf'$z={dots(inv(pn))}$', '(A1)').step(rf'$\frac{{{g}-\mu}}{{{dots(sg)}}}={dots(inv(pn))}$', 'M1', ((g-mu3)/sg, inv(pn))).step(rf'$\mu={approx(mu3)}$ ({u})', 'A1')
        P.note('Work backwards: expected profit gives the probability, the probability gives z, and z gives the mean.', 'Equations for p, then invnorm(p, 0, 1).')


@family('stat.density_study', 'Continuous random variables in context',
        {'sine': ['AHL4.14', 'AHL5.16', 'SL5.11', 'SL4.8'], 'taxi': ['AHL4.14', 'SL5.11', 'SL2.10', 'SL4.6'], 'two_conditions': ['AHL4.14', 'SL5.11', 'AHL1.16', 'SL2.10']},
        (2,), 'B', {'sine': 4, 'taxi': 4, 'two_conditions': 4}, points='')
def density_study(q, r, route):
    if route == 'sine':
        a = r.int(2, 12)
        w, wu, who, whos, waits = r.choice([('The time, $X$ minutes, that a customer waits in a queue', 'minutes', 'customer', 'customers', 'waits'), ('The time, $X$ minutes, that a passenger waits for a tram', 'minutes', 'passenger', 'passengers', 'waits'), ('The time, $X$ hours, that a visitor spends in a theme park', 'hours', 'visitor', 'visitors', 'stays')])
        need(wu != 'hours' or 4 <= a <= 10)
        an = sp.pi*x/a
        at = rf'\frac{{\pi x}}{{{a}}}'
        g = x*sp.sin(an)
        gt = rf'kx\sin\left({at}\right)'
        K = sp.pi/a**2
        G = lambda t: mp.pi/a**2*(-(mp.mpf(a)/mp.pi)*t*mp.cos(mp.pi*t/a) + (mp.mpf(a)/mp.pi)**2*mp.sin(mp.pi*t/a))
        f = lambda t: mp.pi/a**2*t*mp.sin(mp.pi*t/a)
        ax = Axes(-.08*a, 1.1*a, -.12*float(f(mp.mpf('.65')*a)), 1.3*float(f(mp.mpf('.65')*a)), w=300, h=170)
        ax.plot(lambda t: float(f(t)), 0, a).xtick(a, str(a))
        q.figure = ax.svg()
        q.stem = f'<p>{w} is modelled by a continuous random variable with probability density function</p><p class="eq">$f(x)=\\begin{{cases}}{q.g("g", sp.Symbol("k")*g, gt)},&{S("0")}\\leq x\\leq {q.g("a", a)}\\\\{S("0")},&\\text{{otherwise.}}\\end{{cases}}$</p>{{FIG}}'
        P = q.part(rf'<p>Show that $k={q.g("k", K, tx(K))}$.</p>', 5).proof()
        P.step(rf'$k\int_0^{{{a}}}x\sin\left({at}\right)\mathrm{{d}}x=1$', 'M1').step('attempt to use integration by parts', 'M1')
        anti = rf'-\frac{{{a}x}}{{\pi}}\cos\left({at}\right)+\frac{{{a*a}}}{{\pi^2}}\sin\left({at}\right)'
        P.step(rf'$\left[{anti}\right]_0^{{{a}}}$', 'A1A1', (sp.simplify(sp.diff(-a*x/sp.pi*sp.cos(an) + a*a/sp.pi**2*sp.sin(an), x) - g), 0)).step(rf'$=\frac{{{a*a}}}{{\pi}}$, so $\frac{{{a*a}}}{{\pi}}k=1$', 'A1', (sp.integrate(g, (x, 0, a)), a*a/sp.pi)).step(f'$k={tx(K)}$', 'AG')
        P.note('The total area is 1. Take u = x in the integration by parts, and show the values at both limits.')
        mean = mp.quad(lambda t: t*f(t), [0, a])
        P = q.part(r'<p>Find $\mathrm{E}(X)$.</p>', 2).ans('value', mean, sf=True).step(rf'$\int_0^{{{a}}}x\,f(x)\,\mathrm{{d}}x$', '(M1)').step(f'$={approx(mean)}$', 'A1').slip(mp.mpf(a)/2, 'The graph is not symmetric, so the mean is not in the middle.').note('E(X) is the integral of x f(x). Check that your answer agrees with the graph.', 'Calculation → Toolbox → integral, in radians.')
        md = root(lambda t: G(t) - mp.mpf(1)/2, mp.mpf(a)*.2, mp.mpf(a))
        P = q.part('<p>Find the median of $X$.</p>', 3).ans('value', md, sf=True).step(rf'attempt to solve $\int_0^m f(x)\,\mathrm{{d}}x=\frac{{1}}{{2}}$', 'M1A1', (G(md), mp.mpf(1)/2)).step(f'$m={approx(md)}$', 'A1').slip(mean, 'That is the mean. The median splits the area into two halves.').note('The area up to the median is ½. Solve the equation graphically if the algebra does not help.', 'Grapher: plot the integral from 0 to x and intersect it with y = 0.5.')
        mo = root(lambda t: mp.tan(mp.pi*t/a) + mp.pi*t/a, mp.mpf(a)*mp.mpf('.5001'), mp.mpf(a)*mp.mpf('.95'))
        P = q.part('<p>Find the mode of $X$.</p>', 2).ans('value', mo, sf=True).step('attempt to find the maximum point of the graph of $f$', '(M1)').step(f'$x={approx(mo)}$', 'A1').slip(f(mo), 'That is the greatest value of f. The mode is the x-value where it occurs.').note('The mode is the x-coordinate of the highest point.', 'Grapher: Calculate → Maximum.')
        h = R(r.int(3*a, 7*a), 10) if a < 8 else R(r.int(int(.3*a), int(.7*a)))
        ph = 1 - G(F_(h))
        need(.2 < ph < .85)
        N = r.int(5, 12)
        k = r.int(2, N-1)
        need(abs(k - N*ph) < 1.8)
        long_ = f'{waits} for more than ${q.g("h", h, dec(h))}$ {wu}'
        P = q.part(f'<p>Find the probability that a randomly chosen {who} {long_}.</p>', 2).ans('value', ph, sf=True).step(rf'$\int_{{{dec(h)}}}^{{{a}}}f(x)\,\mathrm{{d}}x$', '(M1)').step(f'$={approx(ph)}$', 'A1').slip(1-ph, 'That is the probability of a shorter time.').note('Probability is area under the density. The upper limit is the end of the interval.')
        pb = bpmf(N, ph, k)
        P = q.part(f'<p>Find the probability that exactly ${q.g("kk", k)}$ out of ${q.g("N", N)}$ randomly chosen {whos} {ur(waits)} for more than ${q.g("h", h, dec(h))}$ {wu}.</p>', 2).ans('value', pb, sf=True, band=bpmf(N, back(ph), k)).step(rf'recognises a binomial distribution with $n={N}$ and $p={dots(ph)}$', '(M1)').step(f'$={approx(pb)}$'.replace('=', '', 1) if False else f'${Pr}(Y={k})={approx(pb)}$', 'A1').note('Each person is an independent trial with the probability from the part before.', 'Distributions → Binomial.')
        h2 = h + (R(r.int(1*a, 2*a), 10) if a < 8 else r.int(1, 2))
        need(h2 < a*R(9, 10))
        p2 = 1 - G(F_(h2))
        P = q.part(f'<p>A {who} has already {"waited" if waits == "waits" else "stayed"} for ${q.g("h", h, dec(h))}$ {wu}. Find the probability that the total {'waiting time' if waits == 'waits' else 'time spent in the park'} is more than ${q.g("h2", h2, dec(h2))}$ {wu}.</p>', 3).ans('value', p2/ph, sf=True, band=back(p2)/back(ph))
        P.step(rf'recognises a conditional probability: $\frac{{{Pr}(X{GT}{dec(h2)})}}{{{Pr}(X{GT}{dec(h)})}}$', 'M1').step(rf'$\frac{{{dots(p2)}}}{{{dots(ph)}}}$', '(A1)').step(f'$={approx(p2/ph)}$', 'A1').slip(p2, 'That ignores the time that has already passed.').note('“Has already” gives you a condition. Divide by the probability of that condition.')
    elif route == 'taxi':
        a, c = r.int(1, 5), r.int(3, 14)
        need(c > a + 1)
        s = R(a*a, c-a)
        need(s.q <= 3 and s.p <= 9)
        I0 = R(a**3, 3) + R(a*a*(c-a), 2)
        K = 1/I0
        need(K.p <= 12 and K.q <= 250)
        f1, f2 = x**2, s*(c-x)
        t2 = ('' if s == 1 else tx(s)) + rf'k\left({c}-x\right)'
        left = K*R(a**3, 3)
        need(abs(left - R(1, 2)) > R(1, 20))
        what, short, v = r.choice([('The distance, $X$ km, of a taxi journey in a city', 'journey', 'distance'), ('The mass, $X$ kg, of a parcel handled by a courier company', 'parcel', 'mass'), ('The time, $X$ hours, taken for a repair by a plumber', 'repair', 'time')])
        uu = {'distance': 'km', 'mass': 'kg', 'time': 'hours'}[v]
        need(v != 'time' or c <= 8)
        cst = {'journey': 'a journey', 'parcel': 'sending a parcel', 'repair': 'a repair'}[short]
        fF = lambda t: K*f1.subs(x, t) if t <= a else K*f2.subs(x, t)
        ax = Axes(-.08*c, 1.1*c, -.12*a*a, 1.25*a*a, w=300, h=170)
        ax.plot(lambda t: t*t, 0, a).plot(lambda t: float(s)*(c-t), a, c).line(a, 0, a, a*a).xtick(a, str(a)).xtick(c, str(c))
        q.figure = ax.svg()
        q.stem = f'<p>{what} is modelled by a continuous random variable with probability density function</p><p class="eq">$f(x)=\\begin{{cases}}kx^{S("2")},&{S("0")}\\leq x\\leq {q.g("a", a)}\\\\{q.g("f2", sp.Symbol("k")*s*(c-x), t2)},&{q.g("a", a)}<x\\leq {q.g("c", c)}\\\\{S("0")},&\\text{{otherwise.}}\\end{{cases}}$</p>{{FIG}}'
        P = q.part(f'<p>Show that $k={q.g("k", K, tx(K))}$.</p>', 4).proof()
        P.step('attempt to set the sum of the two areas equal to $1$', 'M1').step(rf'$k\left[\frac{{x^3}}{{3}}\right]_0^{{{a}}}={tx(R(a**3, 3))}k$', 'A1', (sp.integrate(f1, (x, 0, a)), R(a**3, 3))).step(rf'area of the triangle: $\frac{{1}}{{2}}\times {c-a}\times {a*a}k={tx(R(a*a*(c-a), 2))}k$', 'A1', (sp.integrate(f2, (x, a, c)), R(a*a*(c-a), 2))).step(f'${tx(I0)}k=1$', 'A1', (R(a**3, 3) + R(a*a*(c-a), 2), I0)).step(f'$k={tx(K)}$', 'AG')
        P.note('The total area is 1. The second piece is a triangle, so you can use ½ × base × height instead of an integral.')
        P = q.part(f'<p>Find ${Pr}(X\\leq {q.g("a", a)})$.</p>', 2).ans('value', F_(left), tx(left), sf=True).step(rf'${tx(K)}\int_0^{{{a}}}x^2\,\mathrm{{d}}x$', '(M1)').step(f'$={tx(left)}\\;\\;({dots(F_(left))})$', 'A1').slip(1-F_(left), 'That is the probability of a larger value.').note('This is just the area of the first piece.')
        if left < R(1, 2):
            med = c - mp.sqrt(F_(1/(K*s)))
            eq = rf'${tx(K)}\times\frac{{1}}{{2}}{"" if s == 1 else chr(92) + "times" + tx(s)}\left({c}-m\right)^2=\frac{{1}}{{2}}$'
            ch = (F_(K*s)/2*(c-med)**2, mp.mpf(1)/2)
        else:
            med = mp.cbrt(F_(3/(2*K)))
            eq = rf'${tx(K)}\times\frac{{m^3}}{{3}}=\frac{{1}}{{2}}$'
            ch = (F_(K)*med**3/3, mp.mpf(1)/2)
        P = q.part('<p>Find the median of $X$.</p>', 4).ans('value', med, sf=True).step(rf'as ${tx(left)}{LT if left < R(1, 2) else GT}\frac{{1}}{{2}}$, the median is {"greater" if left < R(1, 2) else "less"} than ${a}$', 'R1', lambda: (left < R(1, 2)) == (med > a)).step(f'attempt to set up an equation for the median', 'M1').step(eq, 'A1', ch).step(f'$m={approx(med)}$', 'A1')
        P.note('Your answer to the part before tells you which piece contains the median. Then the area on one side must be ½.', 'Equations → solver.')
        E = K*(sp.integrate(x*f1, (x, 0, a)) + sp.integrate(x*f2, (x, a, c)))
        E2 = K*(sp.integrate(x*x*f1, (x, 0, a)) + sp.integrate(x*x*f2, (x, a, c)))
        V = E2 - E**2
        P = q.part(rf'<p>Find ${Ex}(X)$ and ${Va}(X)$.</p>', 4).ans('value', F_(E), sf=True, names=('E(X)',)).ans('value', F_(V), sf=True, names=('Var(X)',), band=F_(E2) - back(F_(E))**2)
        P.step(rf'${tx(K)}\left(\int_0^{{{a}}}x^3\,\mathrm{{d}}x+\int_{{{a}}}^{{{c}}}{"" if s == 1 else tx(s)}x\left({c}-x\right)\mathrm{{d}}x\right)$', 'M1').step(f'${Ex}(X)={approx(F_(E))}$', 'A1').step(rf'attempt to use ${Va}(X)={Ex}(X^2)-\left({Ex}(X)\right)^2$, with ${Ex}(X^2)={dots(F_(E2))}$', '(M1)').step(f'${Va}(X)={approx(F_(V))}$', 'A1')
        P.slip((F_(E), F_(E2)), 'You gave E(X²) as the variance. Subtract the square of the mean.') if False else None
        P.note('Split every integral at the point where the formula changes. Keep the mean unrounded for the variance.', 'Calculation → integral, once for each piece.')
        fx, rate = (R(r.int(20, 80), 2), R(r.int(40, 120), 2)) if v == 'time' else (R(r.int(4, 20), 2), R(r.int(5, 40), 10))
        money = lambda t: f'{float(t):.2f}'
        P = q.part(f'<p>The cost of {cst}, in euros, is a fixed charge of ${q.g("fx", fx, money(fx))}$ plus ${q.g("rate", rate, money(rate))}$ for each {uu[:-1] if v == "time" else uu}, with part of {"an" if v == "time" else "a"} {uu[:-1] if v == "time" else uu} charged in proportion. Find the mean and the standard deviation of the cost.</p>', 3)
        ME, SE = F_(rate*E + fx), F_(rate)*mp.sqrt(F_(V))
        P.ans('value', ME, sf=True, names=('mean',), band=F_(rate)*back(F_(E)) + F_(fx)).ans('value', SE, sf=True, names=('standard deviation',), band=F_(rate)*mp.sqrt(back(F_(V))))
        P.step(rf'mean $={money(rate)}\times {dots(F_(E))}+{money(fx)}={approx(ME)}$', 'A1', (F_(rate)*F_(E) + F_(fx), ME)).step(rf'recognises that the fixed charge does not affect the standard deviation: ${money(rate)}\times\sqrt{{{dots(F_(V))}}}$', '(M1)', (F_(rate)*mp.sqrt(F_(V)), SE)).step(f'standard deviation $={approx(SE)}$', 'A1').note('Adding a constant moves the mean only. Multiplying changes both the mean and the standard deviation.')
        x0 = R(r.int(a*10+3, c*10-6), 10)
        need(x0 > a + R(c-a, 4) and x0 < a + R(3*(c-a), 4) and (rate*x0*100).is_integer)
        lim = fx + rate*x0
        pq = F_(K*s)/2*F_(c-x0)**2
        P = q.part(f'<p>Find the probability that the cost of {cst} is more than ${q.g("lim", lim, money(lim))}$ euros.</p>', 3).ans('value', pq, sf=True)
        P.step(rf'${money(rate)}x+{money(fx)}{GT}{money(lim)}$ gives $x{GT}{dec(x0)}$', 'M1A1', (rate*x0 + fx, lim)).step(f'${approx(pq)}$', 'A1').slip(1-pq, 'That is the probability that the cost is less.').note('Turn the cost back into a value of X first, then find the area to the right of it.')
    else:
        c = r.int(1, 6)
        al = R(r.int(1, 14), r.choice([4, 5, 8, 10]))
        need(R(1, 5) <= al <= R(29, 20) and al not in (1,))
        a_, b_ = al/c, 3*(1-al)/sp.Integer(c)**3
        E = c*(3-al)/4
        need(sp.nsimplify(E).q <= 20 and a_.q <= 60 and b_.q <= 1000 and a_ + b_*c*c >= 0)
        f = a_ + b_*x**2
        F = a_*x + b_*x**3/3
        V = sp.integrate(x*x*f, (x, 0, c)) - E**2
        E2 = sp.integrate(x*x*f, (x, 0, c))
        what, one = r.choice([('The radius, $X$ cm, of a circular water lily leaf', 'leaf'), ('The radius, $X$ mm, of a circular raindrop mark on paper', 'mark'), ('The radius, $X$ km, of a circular region affected by a storm', 'region')])
        uu = {'leaf': 'cm', 'mark': 'mm', 'region': 'km'}[one]
        q.stem = f'<p>{what} is modelled by a continuous random variable with probability density function</p><p class="eq">$f(x)=\\begin{{cases}}a+bx^{S("2")},&{S("0")}\\leq x\\leq {q.g("c", c)}\\\\{S("0")},&\\text{{otherwise,}}\\end{{cases}}$</p><p>where $a$ and $b$ are constants.</p>'
        e1 = lin([(c, 'a'), (R(c**3, 3), 'b')])
        P = q.part(f'<p>Show that ${q.g("e1", 0, e1, hide=True) if False else e1_tag(q, c, e1)}={S("1")}$.</p>', 2).proof().step(rf'$\int_0^{{{c}}}\left(a+bx^2\right)\mathrm{{d}}x=1$', 'M1').step(rf'$\left[ax+\frac{{bx^3}}{{3}}\right]_0^{{{c}}}=1$', 'A1').step(f'${e1}=1$', 'AG', (c*a_ + R(c**3, 3)*b_, 1)).note('The total area under a density is 1. Show the integrated expression before you substitute the limits.')
        e2 = lin([(R(c*c, 2), 'a'), (R(c**4, 4), 'b')])
        P = q.part(rf'<p>Given that ${Ex}(X)={q.g("E", E, tx(E))}$, find the value of $a$ and the value of $b$.</p>', 5).ans('value', F_(a_), tx(a_), sf=True, names=('a',)).ans('value', F_(b_), tx(b_), sf=True, names=('b',))
        P.step(rf'$\int_0^{{{c}}}x\left(a+bx^2\right)\mathrm{{d}}x={tx(E)}$', 'M1').step(f'${e2}={tx(E)}$', 'A1', (R(c*c, 2)*a_ + R(c**4, 4)*b_, E)).step('attempt to solve the two equations simultaneously', 'M1').step(f'$a={tx(a_)}$', 'A1').step(f'$b={tx(b_)}$', 'A1')
        P.note('The mean gives a second equation in a and b. Solve it with the equation from part (a).', 'Equations → system of two linear equations.')
        P = q.part(rf'<p>Find ${Va}(X)$.</p>', 3).ans('value', F_(V), sf=True).step(rf'${Ex}(X^2)=\int_0^{{{c}}}x^2\left({tx(a_)}{signed(b_, "x^2") if False else ("+" if b_ > 0 else "-") + ("" if abs(b_) == 1 else tx(abs(b_))) + "x^2"}\right)\mathrm{{d}}x={dots(F_(E2))}$', 'M1A1').step(f'${Va}(X)={approx(F_(V))}$', 'A1').slip(F_(E2), 'That is E(X²). Subtract the square of the mean.').note('Var(X) = E(X²) − (E(X))². The mean is given, so only one integral is left.')
        Q3 = root(lambda t: F_(a_)*t + F_(b_)*t**3/3 - mp.mpf(3)/4, mp.mpf(0), mp.mpf(c))
        P = q.part('<p>Find the upper quartile of $X$.</p>', 3).ans('value', Q3, sf=True).step(rf'attempt to solve $\int_0^{{q}}f(x)\,\mathrm{{d}}x=\frac{{3}}{{4}}$', 'M1').step(rf'${lin([(a_, "q"), (b_/3, "q^3")])}=\frac{{3}}{{4}}$', 'A1', (F_(a_)*Q3 + F_(b_)*Q3**3/3, mp.mpf(3)/4)).step(f'$q={approx(Q3)}$', 'A1').slip(root(lambda t: F_(a_)*t + F_(b_)*t**3/3 - mp.mpf(1)/4, mp.mpf(0), mp.mpf(c)), 'That is the lower quartile.').note('Three quarters of the area lies below the upper quartile. Only a solution inside the interval counts.', 'Grapher: intersect the cumulative area with y = 0.75.')
        AE = mp.pi*F_(E2)
        P = q.part(f'<p>Find the expected area of a {one}, in {uu}².</p>', 2).ans('value', AE, sf=True, band=mp.pi*back(F_(E2))).step(rf'recognises that ${Ex}(\pi X^2)=\pi\,{Ex}(X^2)$', 'M1').step(rf'$={approx(AE)}\;(\text{{{uu}}}^2)$', 'A1').slip(mp.pi*F_(E)**2, 'The mean of the squares is not the square of the mean. Use E(X²).').note('The area is πX², so you need E(X²), which you found for the variance.')
        pm = 1 - F_(F.subs(x, E))
        N = r.int(3, 9)
        pn = 1 - (1-pm)**N
        need(pn < .9995)
        P = q.part(f'<p>A random sample of ${q.g("N", N)}$ of these is taken. Find the probability that at least one of them has a radius greater than ${Ex}(X)$.</p>'.replace('of these', {'leaf': 'leaves', 'mark': 'marks', 'region': 'regions'}[one]), 3).ans('value', pn, sf=True, band=1-(1-back(pm))**N)
        P.step(rf'${Pr}(X{GT}{tx(E)})={dots(pm)}$', '(A1)').step(rf'$1-{dots(1-pm)}^{{{N}}}$', 'M1', (1-(1-pm)**N, pn)).step(f'$={approx(pn)}$', 'A1').slip(pm**N, 'That is the probability that all of them are greater.').note('“At least one” is 1 minus “none”.')


def ur(v):
    return {'waits': 'wait', 'stays': 'stay'}[v]


def e1_tag(q, c, tex):
    a, b = sp.symbols('a b')
    return q.g('e1', c*a + R(c**3, 3)*b, tex)


@family('stat.games', 'Games of chance',
        {'taking_turns': ['SL1.8', 'SL4.6', 'SL4.8', 'SL4.7'], 'unknown_bag': ['SL4.6', 'SL2.7', 'SL4.7', 'SL4.8', 'AHL4.14'], 'two_dice': ['SL4.7', 'AHL4.14', 'SL4.6', 'SL4.8']},
        (2,), 'B', {'taking_turns': 4, 'unknown_bag': 3, 'two_dice': 3}, points='')
def games(q, r, route):
    if route == 'taking_turns':
        A, B = r.choice([('Ana', 'Ben'), ('Mia', 'Leo'), ('Zoe', 'Omar'), ('Ivy', 'Sam'), ('Nora', 'Finn')])
        w = r.int(5, 12)
        u = r.int(1, w//2)
        p = R(u, w)
        need(p < R(1, 2) and p >= R(1, 10) and sp.gcd(u, w) == 1)
        how = r.choice([f'spin a fair spinner that has {{w}} equal sectors, {{u}} of which {"is" if u == 1 else "are"} red. The first player to get red wins', f'draw a counter at random from a bag of {{w}} counters, {{u}} of which {"is" if u == 1 else "are"} red, and then replace it. The first player to get red wins'])
        k_ = 1 - p
        win = p/(1 - k_**2)
        q.stem = f'<p>{A} and {B} play a game. They take turns to ' + how.format(w=f'${q.g("w", w)}$', u=f'${q.g("u", u)}$') + f' the game. {A} goes first.</p>'
        s2 = k_**2*p
        P = q.part(f'<p>Find the probability that {A} wins the game on her second turn.</p>', 2).ans('value', F_(s2), tx(s2), sf=True).step(rf'${tx(k_)}\times{tx(k_)}\times{tx(p)}$', '(M1)').step(f'$={tx(s2)}\\;\\;({dots(F_(s2))})$', 'A1').slip(F_(k_*p), f'{B} also has a turn in between, and must fail as well.').note(f'Before her second turn, both players must have failed once.')
        P = q.part(f'<p>Show that the probability that {A} wins the game is ${q.g("win", win, tx(win))}$.</p>', 4).proof()
        P.step(rf'${tx(p)}+\left({tx(k_)}\right)^2\times{tx(p)}+\left({tx(k_)}\right)^4\times{tx(p)}+\ldots$', 'M1').step(rf'recognises an infinite geometric series with $u_1={tx(p)}$ and $r={tx(k_**2)}$', 'A1', (k_**2, (1-p)**2)).step(rf'$\frac{{{tx(p)}}}{{1-{tx(k_**2)}}}$', 'M1A1', (p/(1-k_**2), win)).step(f'$={tx(win)}$', 'AG').note('List her chances on turn 1, turn 2, turn 3. Each is the one before times the probability that both fail.')
        cf = p/win
        P = q.part(f'<p>Given that {A} wins the game, find the probability that she wins on her first turn.</p>', 2).ans('value', F_(cf), tx(cf), sf=True).step(rf'$\frac{{{tx(p)}}}{{{tx(win)}}}$', 'M1').step(f'$={tx(cf)}\\;\\;({dots(F_(cf))})$', 'A1').note('Divide by the probability of the condition, which you showed in the part before.')
        N = r.int(6, 15)
        k = r.int(N//2, N-1)
        tl = btail(N, F_(win), k)
        need(.08 < tl < .92)
        P = q.part(f'<p>They play ${q.g("N", N)}$ games, and {A} goes first in each one. Find the probability that {A} wins at least ${q.g("k", k)}$ of them.</p>', 3).ans('value', tl, sf=True).step(f'recognises a binomial distribution with $n={N}$ and $p={tx(win)}$', '(M1)').step(rf'${Pr}(Y\geq {k})$ &nbsp; <b>or</b> &nbsp; $1-{Pr}(Y\leq {k-1})$', '(A1)').step(f'$={approx(tl)}$', 'A1').slip(btail(N, F_(win), k+1), f'“At least {k}” includes {k}.').note('Each game is one trial. Check whether the end value is included.', 'Distributions → Binomial.')
        g = r.int(4, 20)
        need((g*win/(1-win)) > 1)
        fairv = F_(g*(1-win)/win)
        P = q.part(f'<p>{B} pays {A} $v$ euros each time {A} wins a game, and {A} pays {B} ${q.g("pay", g)}$ euros each time {B} wins. Find the value of $v$ for which neither player expects to gain.</p>', 3).ans('value', fairv, sf=True).step(rf'${tx(win)}v-{tx(1-win)}\times {g}=0$', 'M1A1', (F_(win)*fairv - F_(1-win)*g, 0)).step(f'$v={approx(fairv)}$', 'A1').slip(F_(g*win/(1-win)), 'You swapped the two probabilities.').note('A fair game has expected gain 0. Losses count as negative.')
        b = p/(1-p)
        P = q.part(f'<p>In a new version of the game, {A} still goes first and has the same probability of getting red on each turn as before. The probability that {B} gets red on each turn is $p$. Find the value of $p$ for which each player has an equal chance of winning.</p>', 4).ans('value', F_(b), tx(b), sf=True)
        P.step(rf'common ratio is ${tx(k_)}(1-p)$', 'A1').step(rf'attempt to set the sum equal to $\frac{{1}}{{2}}$: $\frac{{{tx(p)}}}{{1-{tx(k_)}(1-p)}}=\frac{{1}}{{2}}$', 'M1A1', (p/(1-k_*(1-b)), R(1, 2))).step(f'$p={tx(b)}\\;\\;({dots(F_(b))})$', 'A1').note(f'The first term is unchanged, but the ratio now uses both probabilities of failure.', 'Equations → solver, if you do not want to rearrange.')
    elif route == 'unknown_bag':
        red = r.int(3, 9)
        nn = r.int(red+2, 24)
        p2 = R(red*(red-1), nn*(nn-1))
        need(p2.q <= 200)
        K = red*(red-1)/p2
        col, oth, thing = r.choice([('red', 'blue', 'counters'), ('green', 'yellow', 'balls'), ('black', 'white', 'marbles'), ('gold', 'silver', 'tokens')])
        q.stem = f'<p>A bag contains $n$ {thing}, of which ${q.g("red", red)}$ are {col} and the rest are {oth}. Two {thing} are taken out at random, one after the other, without replacement. The probability that both are {col} is ${q.g("p2", p2, tx(p2))}$.</p>'
        P = q.part(f'<p>Show that $n^{S("2")}-n-{q.g("K", K)}={S("0")}$.</p>', 3).proof().step(rf'$\frac{{{red}}}{{n}}\times\frac{{{red-1}}}{{n-1}}={tx(p2)}$', 'M1A1', (R(red, nn)*R(red-1, nn-1), p2)).step(rf'$n(n-1)={K}$', 'A1', (nn*(nn-1), K)).step(f'$n^2-n-{K}=0$', 'AG').note('Without replacement, both numbers go down by one for the second draw. Set the product equal to the probability given.')
        P = q.part('<p>Find the value of $n$.</p>', 2).ans('value', sp.Integer(nn), f'n={nn}').step(f'attempt to solve the equation: $n={nn}$ or $n={1-nn}$', '(M1)', (nn*nn - nn, K), ((1-nn)**2 - (1-nn), K)).step(f'$n={nn}$', 'A1').note('A number of objects cannot be negative, so reject the other root.', 'Equations → polynomial of degree 2.')
        bl = nn - red
        p0, p1 = R(bl*(bl-1), nn*(nn-1)), R(2*red*bl, nn*(nn-1))
        P = q.part(f'<p>Let $X$ be the number of {col} {thing} that are taken out. Find ${Pr}(X={S("0")})$ and ${Pr}(X={S("1")})$.</p>', 3).ans('value', F_(p0), tx(p0), sf=True, names=('P(X = 0)',)).ans('value', F_(p1), tx(p1), sf=True, names=('P(X = 1)',))
        P.step(rf'${Pr}(X=0)={fr(bl, nn)}\times{fr(bl-1, nn-1)}={tx(p0)}$', 'A1').step(rf'recognises two orders: $2\times{fr(red, nn)}\times{fr(bl, nn-1)}$ &nbsp; <b>or</b> &nbsp; subtracts from $1$', 'M1').step(rf'${Pr}(X=1)={tx(p1)}$', 'A1', (1 - p0 - p2, p1)).slip(F_(p1/2), 'There are two orders, so double the product.').note('One of each colour can happen in two orders. The three probabilities add up to 1.')
        E = p1 + 2*p2
        V = p1 + 4*p2 - E**2
        P = q.part(rf'<p>Find ${Ex}(X)$ and ${Va}(X)$.</p>', 4).ans('value', F_(E), tx(E), sf=True, names=('E(X)',)).ans('value', F_(V), sf=True, names=('Var(X)',))
        P.step(rf'$1\times{tx(p1)}+2\times{tx(p2)}$', '(M1)', (p1 + 2*p2, E)).step(rf'${Ex}(X)={tx(E)}\;\;({dots(F_(E))})$', 'A1').step(rf'${Ex}(X^2)=1^2\times{tx(p1)}+2^2\times{tx(p2)}={tx(p1+4*p2)}$', '(A1)', (p1 + 4*p2, V + E**2)).step(f'${Va}(X)={approx(F_(V))}$', 'A1').note('For the variance, square the values of X, not the probabilities. Then subtract the square of the mean.', 'Statistics: enter the values of X and use the probabilities as frequencies to check.')
        cost, v1 = r.int(2, 9), r.int(1, 8)
        v2 = (cost - v1*p1)/p2
        need(v1 < cost and 2 < v2 < 400 and v2 > cost)
        P = q.part(f'<p>In a game, a player pays ${q.g("cost", cost)}$ euros to take out two {thing} in this way. The player receives nothing if $X={S("0")}$, ${q.g("v1", v1)}$ euros if $X={S("1")}$ and $w$ euros if $X={S("2")}$. Find the value of $w$ for which the game is fair.</p>', 3).ans('value', F_(v2), tx(v2) if v2.q == 1 else None, sf=True)
        P.step(rf'${v1}\times{tx(p1)}+w\times{tx(p2)}={cost}$', 'M1A1', (v1*p1 + v2*p2, cost)).step(f'$w={approx(F_(v2)) if v2.q > 1 else v2}$', 'A1').note('The game is fair when the expected amount received equals the amount paid.')
        N, k = r.int(10, 40), r.int(2, 6)
        tl = btail(N, F_(p2), k)
        need(.06 < tl < .9)
        P = q.part(f'<p>The game is played ${q.g("N", N)}$ times, and both {thing} are returned to the bag after each game. Find the probability that two {col} {thing} are taken out in at least ${q.g("k", k)}$ of the games.</p>', 3).ans('value', tl, sf=True).step(f'recognises a binomial distribution with $n={N}$ and $p={tx(p2)}$', '(M1)').step(rf'${Pr}(Y\geq {k})$ &nbsp; <b>or</b> &nbsp; $1-{Pr}(Y\leq {k-1})$', '(A1)').step(f'$={approx(tl)}$', 'A1').slip(btail(N, F_(p2), k+1), f'“At least {k}” includes {k}.').note('Returning the objects makes the games independent, so the binomial model applies.', 'Distributions → Binomial.')
    else:
        s = r.choice([4, 6, 8, 10, 12])
        kind = r.choice(['greater', 'smaller', 'difference'])
        sh = {4: 'tetrahedral (four-sided)', 6: 'six-sided', 8: 'eight-sided', 10: 'ten-sided', 12: 'twelve-sided'}[s]
        if kind == 'difference':
            pm = {0: R(1, s), **{j: R(2*(s-j), s*s) for j in range(1, s)}}
            df = 'the difference between the two scores, found by subtracting the smaller score from the greater. If the scores are equal, $X=' + S('0') + '$'
        else:
            pm = {j: R(2*j-1 if kind == 'greater' else 2*(s-j)+1, s*s) for j in range(1, s+1)}
            df = f'the {kind} of the two scores. If the scores are equal, $X$ is that score'
        vals = sorted(pm)
        q.stem = f'<p>Two fair {sh} dice have faces numbered from ${S("1")}$ to ${q.g("s", s)}$. Both dice are rolled, and the score on each is recorded. The random variable $X$ is {df}.</p>'
        j0 = r.choice([v for v in vals if 1 < v < vals[-1]])
        cnt = pm[j0]*s*s
        P = q.part(f'<p>Show that ${Pr}(X={q.g("j0", j0)})={q.g("pj", pm[j0], tx(pm[j0]))}$.</p>', 2).proof().step(f'there are ${s*s}$ equally likely outcomes', 'A1').step({'greater': f'${cnt}$ of them have greater score ${j0}$: ${j0-1}$ with only the first die showing ${j0}$, ${j0-1}$ with only the second, and one with both', 'smaller': f'${cnt}$ of them have smaller score ${j0}$: ${s-j0}$ with only the first die showing ${j0}$, ${s-j0}$ with only the second, and one with both', 'difference': f'${cnt}$ of them have difference ${j0}$: ${s-j0}$ pairs, each in two orders'}[kind], 'A1', (cnt, sum(1 for i in range(1, s+1) for k in range(1, s+1) if {'greater': max(i, k), 'smaller': min(i, k), 'difference': abs(i-k)}[kind] == j0))).step(f'${Pr}(X={j0})={tx(pm[j0])}$', 'AG').note('Sketch the grid of outcomes and count the cells. Say how many there are in total.')
        E = sum(v*p for v, p in pm.items())
        E2 = sum(v*v*p for v, p in pm.items())
        V = E2 - E**2
        P = q.part(rf'<p>Find ${Ex}(X)$ and ${Va}(X)$.</p>', 5).ans('value', F_(E), tx(E), sf=True, names=('E(X)',)).ans('value', F_(V), sf=True, names=('Var(X)',))
        ls = r',\,'.join(tx(pm[v]) for v in vals) if len(vals) <= 6 else r',\,'.join(tx(pm[v]) for v in vals[:3]) + r',\,\ldots'
        P.step(f'probabilities for $X={vals[0]},\\,{vals[1]},\\,{vals[2]},\\,\\ldots$ are ${ls}$', 'A1').step(rf'attempt to use $\sum x\,{Pr}(X=x)$', 'M1').step(rf'${Ex}(X)={tx(E)}\;\;({dots(F_(E))})$', 'A1').step(rf'${Ex}(X^2)={dots(F_(E2))}$', '(A1)').step(f'${Va}(X)={approx(F_(V))}$', 'A1').note('Find the whole distribution first and check that the probabilities add up to 1.', 'Statistics: values in V1 and numbers of outcomes in N1. Read the mean and the variance (not the sample variance).')
        c0 = r.choice([v for v in vals if vals[0] < v < vals[-1]-1])
        t0 = r.choice([v for v in vals if v > c0+0 and v <= vals[-1]])
        up = sum(p for v, p in pm.items() if v > c0)
        cd = sum(p for v, p in pm.items() if v >= t0 and v > c0)/up
        need(cd < 1)
        P = q.part(f'<p>Find ${Pr}(X\\geq {q.g("t0", t0)}\\,|\\,X>{q.g("c0", c0)})$.</p>', 3).ans('value', F_(cd), tx(cd), sf=True)
        num = sum(p for v, p in pm.items() if v >= t0)
        P.step(rf'$\frac{{{Pr}(X\geq {t0})}}{{{Pr}(X{GT}{c0})}}$', 'M1').step(rf'${Pr}(X\geq {t0})={tx(num)}$ and ${Pr}(X{GT}{c0})={tx(up)}$', 'A1').step(f'${tx(cd)}\\;\\;({dots(F_(cd))})$', 'A1', (num/up, cd)).note('Count outcomes: those that satisfy both conditions, over those that satisfy the condition given.')
        al, be = r.int(2, 9), r.nz(-12, 20)
        P = q.part(f'<p>A player scores $Y={q.g("Y", al*sp.Symbol("X") + be, lin([(al, "X"), (be, "")]))}$ points. Find the mean and the standard deviation of $Y$.</p>', 3)
        ME, SE = F_(al*E + be), al*mp.sqrt(F_(V))
        need(abs(ME) > .5)
        P.ans('value', ME, sf=True, names=('mean',)).ans('value', SE, sf=True, names=('standard deviation',), band=al*mp.sqrt(back(F_(V))))
        P.step(rf'mean $={al}\times {dots(F_(E))}{signed(be)}={approx(ME)}$', 'A1').step(rf'recognises that adding a constant does not change the spread: ${al}\times\sqrt{{{dots(F_(V))}}}$', '(M1)', (al*mp.sqrt(F_(V)), SE)).step(f'standard deviation $={approx(SE)}$', 'A1').slip(SE + be, 'Adding a constant moves every value equally, so it does not change the spread.').note('Multiplying scales the mean and the standard deviation. Adding only moves the mean.')
        top = vals[-1]
        pt = pm[top]
        N, k = r.int(8, 40), r.int(2, 5)
        tl = btail(N, F_(pt), k)
        need(.05 < tl < .9)
        P = q.part(f'<p>The two dice are rolled ${q.g("N", N)}$ times. Find the probability that $X={q.g("top", top)}$ at least ${q.g("k", k)}$ times.</p>', 3).ans('value', tl, sf=True).step(f'recognises a binomial distribution with $n={N}$ and $p={tx(pt)}$', '(M1)').step(rf'${Pr}(T\geq {k})$ &nbsp; <b>or</b> &nbsp; $1-{Pr}(T\leq {k-1})$', '(A1)').step(f'$={approx(tl)}$', 'A1').slip(btail(N, F_(pt), k+1), f'“At least {k}” includes {k}.').note('Success means X takes its largest value. Find that probability from the distribution first.', 'Distributions → Binomial.')
        cq = r.choice([90, 95, 98, 99])
        v = mp.log(1 - mp.mpf(cq)/100)/mp.log(1 - F_(pt))
        need(abs(v - mp.nint(v)) > .02 and int(mp.ceil(v)) != N)
        P = q.part(f'<p>Find the least number of times that the two dice must be rolled for the probability of getting $X={q.g("top", top)}$ at least once to be greater than ${q.g("cq", dec(R(cq, 100)))}$.</p>', 3).ans('value', sp.Integer(int(mp.ceil(v))))
        P.step(rf'$1-\left({tx(1-pt)}\right)^n{GT}{dec(R(cq, 100))}$', 'M1').step(f'$n{GT}{dots(v)}$', '(A1)', (1 - F_(1-pt)**v, mp.mpf(cq)/100)).step(f'$n={int(mp.ceil(v))}$', 'A1').slip(int(mp.floor(v)), 'Round up: the number below gives a probability that is too small.').note('“At least once” is 1 minus “never”. Solve, then round up to a whole number.', 'Equations → solver, or Sequences / a table of values.')
