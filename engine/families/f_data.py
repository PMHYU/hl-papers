import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots
from ..tex import tx, signed, lin
from .d_statistics import PAIRS, table, stats
from .e_statistics import R, LT, GT, F_, dec, back, fr, Pr, Ex, bpmf, btail, Phi, inv

n = sp.symbols('n')
OR = r' &nbsp; <b>or</b> &nbsp; '


big = lambda v: tx(v).replace(r'\frac', r'\dfrac')


def quart(v):
    v = sorted(v)
    m = len(v)
    med = lambda L: R(L[(len(L)-1)//2] + L[len(L)//2], 2)
    return med(v[:m//2]), med(v[(m+1)//2:])


@family('stat.data_study', 'Data in depth',
        {'two_lines': ['SL4.4', 'SL4.10', 'SL4.2', 'SL4.1'], 'frequency_table': ['SL4.3', 'SL4.2', 'SL4.6', 'SL4.8'], 'two_groups': ['SL4.3', 'SL4.1', 'SL4.9', 'SL4.12']},
        (2,), 'B', {'two_lines': 3, 'frequency_table': 3, 'two_groups': 4}, points='')
def data_study(q, r, route):
    if route == 'two_lines':
        desc, (x0, x1), sl, ic, yname, per = r.choice(PAIRS)
        N = r.choice([7, 8])
        need(x1 - x0 >= N)
        xs = r.sample(range(x0, x1+1), N)
        m0, c0 = r.uniform(*sl), r.uniform(*ic)
        ys = [int(round(m0*v + c0 + r.gauss(0, .1*abs(m0)*(x1-x0)))) for v in xs]
        need(min(ys) > 0 and len(set(ys)) == N and max(xs) - min(xs) > .6*(x1-x0))
        fx, fy = [mp.mpf(v) for v in xs], [mp.mpf(v) for v in ys]
        mx, my = sum(fx)/N, sum(fy)/N
        sxx, syy, sxy = sum((a-mx)**2 for a in fx), sum((b-my)**2 for b in fy), sum((a-mx)*(b-my) for a, b in zip(fx, fy))
        rr, a, c = sxy/mp.sqrt(sxx*syy), sxy/sxx, sxy/syy
        b, d = my - a*mx, mx - c*my
        need(.82 < abs(rr) < .985 and abs(b) > .05 and abs(d) > .05 and ('price' not in yname or a < 0))
        gd = 'Regression: x in X1, y in Y1. The Stats tab shows r, a and b.'
        q.stem = f'<p>The following table shows {desc.replace("$N$", chr(36)+q.g("N", N)+chr(36))}.</p>' + table(['$x$'] + [f'${q.g(f"x{j}", v)}$' for j, v in enumerate(xs)], ['$y$'] + [f'${q.g(f"y{j}", v)}$' for j, v in enumerate(ys)])
        P = q.part('<p>Find the value of Pearson’s product-moment correlation coefficient, $r$, and describe the correlation between $x$ and $y$.</p>', 3).ans('value', rr, f'r={sf3(rr)}', sf=True).step(f'$r={approx(rr)}$', 'A2').step(f'strong {"positive" if rr > 0 else "negative"} (linear) correlation', 'A1')
        P.slip(rr*rr, 'That is r². The question asks for r.').note('Describe both the strength and the direction: strong or weak, positive or negative.', gd)
        P = q.part('<p>The equation of the regression line of $y$ on $x$ is $y=ax+b$. Find the value of $a$ and the value of $b$, and interpret the value of $a$ in this context.</p>', 3)
        at = f'a={sf3(a)},\\;b={sf3(b)}'
        P.ans('tuple', (a, b), at, sf=True, names=('a', 'b')).step(f'${at}$ &nbsp; $({dots(a)},\\;{dots(b)})$', 'A1A1').step(f'on average, the {yname} {"increases" if a > 0 else "decreases"} by about ${sf3(abs(a))}${per[1]} {per[0]}', 'A1').slip((b, a), 'You swapped a and b.').note('The gradient says how much y changes when x increases by one unit. Use the words of the question, with units.', gd)
        need(max(xs) - min(xs) >= len(xs))
        v = r.choice([w for w in range(min(xs)+1, max(xs)) if w not in xs])
        P = q.part(f'<p>Use this line to estimate the value of $y$ when $x={q.g("v", v)}$.</p>', 2).ans('value', a*v+b, sf=True, band=back(a)*v + back(b)).step(rf'${dots(a)}\times {v}{"+" if b > 0 else ""}{dots(b)}$', '(M1)').step(f'$={approx(a*v+b)}$', 'A1').note('Known x, unknown y: use the line of y on x.')
        ins = [w for w in range(min(ys)+1, max(ys)) if w not in ys]
        need(ins)
        w = r.choice(ins)
        X, wrong = c*w + d, (w-b)/a
        need(abs(wrong - X) > .02*abs(X) and min(xs) < X < max(xs))
        P = q.part(f'<p>Use the regression line of $x$ on $y$ to estimate the value of $x$ when $y={q.g("w", w)}$.</p>', 4).ans('value', X, sf=True, band=back(c)*w + back(d))
        P.step('recognises that the variables must be interchanged', '(M1)').step(rf'$x={dots(c)}\,y{"+" if d > 0 else ""}{dots(d)}$', 'A1').step(rf'${dots(c)}\times {w}{"+" if d > 0 else ""}{dots(d)}$', 'M1', (c*w + d, X)).step(f'$={approx(X)}$', 'A1').slip(wrong, 'You used the line of y on x. To estimate x from y, use the line of x on y.').note('The line of x on y is a different line. Swap the two lists; do not rearrange the first equation.', 'Regression: put the y values in X1 and the x values in Y1.')
        P = q.part('<p>Write down the coordinates of the point where the two regression lines meet.</p>', 2).ans('tuple', (mx, my), rf'\left({sf3(mx)},\,{sf3(my)}\right)', sf=True).step(r'both lines pass through $\left(\bar{x},\,\bar{y}\right)$', 'R1').step(rf'$\left({sf3(mx)},\,{sf3(my)}\right)$ &nbsp; $({dots(mx)},\;{dots(my)})$', 'A1').note('Every regression line passes through the mean point, so you do not need to solve any equations.')
        q1, q3 = quart(ys)
        iq = q3 - q1
        up = q3 + R(3, 2)*iq
        z = max(ys) + r.int(1, max(2, int(iq)))
        need(abs(z - up) > .6 and iq > 0)
        out = z > up
        P = q.part(f'<p>The value $y={q.g("z", z)}$ is recorded for another observation. Determine whether this value would be an outlier for the values of $y$ in the table.</p>', 3).proof()
        P.step(f'lower quartile ${dec(q1)}$ and upper quartile ${dec(q3)}$', 'A1').step(rf'${dec(q3)}+1.5\times {dec(iq)}={dec(up)}$', 'M1', (q3 + R(3, 2)*iq, up)).step(f'${z}{GT if out else LT}{dec(up)}$, so it {"is" if out else "is not"} an outlier', 'A1', bool((z > up) == out)).note('An outlier is more than 1.5 × IQR above the upper quartile, or below the lower quartile. Show the boundary value.', 'Statistics → Stats gives both quartiles.')
    elif route == 'frequency_table':
        what, one, many, vals = r.choice([('the number of books read last month by each of the ${N}$ members of a book club', 'read at least {k} books', 'members', [0, 1, 2, 3, 4, 5]), ('the number of goals scored in each of ${N}$ football matches', 'had at least {k} goals', 'matches', [0, 1, 2, 3, 4, 5]),
                                          ('the number of people in each of ${N}$ cars that passed a checkpoint', 'contained at least {k} people', 'cars', [1, 2, 3, 4, 5, 6]), ('the number of pets owned by each of the ${N}$ students in a year group', 'own at least {k} pets', 'students', [0, 1, 2, 3, 4, 5])])
        N = r.choice([50, 80, 100, 125])
        w = [r.uniform(.4, 1.1), r.uniform(.9, 1.6), r.uniform(1, 1.6), r.uniform(.7, 1.3), r.uniform(.35, .8), r.uniform(.12, .4)]
        f = [max(2, round(N*u/sum(w))) for u in w]
        f[1] += N - sum(f)
        need(min(f) >= 2 and sum(f) == N)
        i, j = sorted(r.sample([0, 1, 2, 3, 4], 2))
        mean = R(sum(a*b for a, b in zip(vals, f)), N)
        need(f[i] != f[j])
        fm, sd = stats([float(v) for v in vals], f)
        label = {i: 'p', j: 'q'}
        q.stem = '<p>The following table shows ' + what.replace('{N}', q.g('N', N)) + '.</p>' + table(['Number'] + [f'${q.g(f"v{k}", v)}$' for k, v in enumerate(vals)], ['Frequency'] + [f'${label[k]}$' if k in label else f'${q.g(f"f{k}", u)}$' for k, u in enumerate(f)]) + f'<p>The mean of these data is ${q.g("mean", mean, dec(mean))}$.</p>'
        s1, s2 = N - sum(u for k, u in enumerate(f) if k not in label), sum(a*b for a, b in zip(vals, f)) - sum(vals[k]*u for k, u in enumerate(f) if k not in label)
        P = q.part('<p>Find the value of $p$ and the value of $q$.</p>', 5).ans('value', sp.Integer(f[i]), f'p={f[i]}', names=('p',)).ans('value', sp.Integer(f[j]), f'q={f[j]}', names=('q',))
        P.step('attempt to use the total frequency and the mean', 'M1').step(f'$p+q={s1}$', 'A1', (f[i]+f[j], s1)).step(f'${lin([(vals[i], "p"), (vals[j], "q")])}={s2}$', 'A1', (vals[i]*f[i]+vals[j]*f[j], s2)).step(f'$p={f[i]}$', 'A1').step(f'$q={f[j]}$', 'A1').note('Two unknowns need two equations: one from the total frequency and one from the sum of value × frequency.', 'Equations → system of two linear equations.')
        P = q.part('<p>Find the standard deviation of these data.</p>', 2).ans('value', sd, sf=True).step('enters the values with their frequencies', '(M1)').step(rf'$\sigma={approx(sd)}$', 'A1').slip(sd*mp.sqrt(mp.mpf(N)/(N-1)), 'You gave the sample value. Use σ.').note('Give σ, not s.', 'Statistics: values in V1 and frequencies in N1, then read σ.')
        k = vals[r.int(3, 4)]
        T = sum(u for v, u in zip(vals, f) if v >= k)
        need(3 <= T < N*.5)
        p2 = R(T*(T-1), N*(N-1))
        P = q.part(f'<p>Two different {many} are chosen at random. Find the probability that both of these {many} {one.format(k=chr(36) + q.g("k", k) + chr(36))}.</p>', 3).ans('value', F_(p2), sf=True)
        P.step(f'${T}$ {many} {one.format(k=chr(36) + str(k) + chr(36))}', '(A1)').step(rf'$\frac{{{T}}}{{{N}}}\times\frac{{{T-1}}}{{{N-1}}}$', 'M1', (R(T, N)*R(T-1, N-1), p2)).step(f'$={approx(F_(p2))}$', 'A1').slip(F_(R(T, N))**2, f'The two {many} are different, so the second probability changes.').note('Different means without replacement: take one away from the top and the bottom for the second choice.')
        a, b = r.int(2, 9), r.int(3, 30)
        P = q.part(f'<p>Each value $x$ in the table is changed to $y={q.g("a", a)}x+{q.g("b", b)}$. Find the mean and the standard deviation of the new values.</p>', 2).ans('value', a*mean+b, dec(a*mean+b), names=('mean',)).ans('value', a*sd, sf=True, names=('standard deviation',), band=a*back(sd))
        P.step(rf'mean $={a}\times {dec(mean)}+{b}={dec(a*mean+b)}$', 'A1', (a*mean+b, a*fm+b)).step(rf'standard deviation $={a}\times {dots(sd)}={approx(a*sd)}$', 'A1').note('Adding a constant moves the mean but does not change the spread. Multiplying changes both.')
        M = r.int(8, 20)
        pr = R(T, N)
        c = max(2, round(float(M*pr)) + r.int(0, 1))
        tl = btail(M, F_(pr), c)
        need(.05 < tl < .9)
        P = q.part(f'<p>A very large population has the same proportions as the data in the table. A random sample of ${q.g("M", M)}$ {many} is taken from this population. Find the probability that at least ${q.g("c", c)}$ of the {many} in the sample {one.format(k=chr(36) + q.g("k", k) + chr(36))}.</p>', 3).ans('value', tl, sf=True)
        P.step(rf'recognises a binomial distribution with $n={M}$ and $p={dec(pr)}$', '(M1)').step(rf'${Pr}(X\geq {c})${OR}$1-{Pr}(X\leq {c-1})$', '(A1)').step(f'$={approx(tl)}$', 'A1').note('A very large population means that the probability stays the same for each choice, so the number is binomial.', 'Distributions → Binomial.')
    else:
        what, g1, g2, who, top, it, has, cmp_, more = r.choice([('the marks of the students in two classes in the same test', 'Class 1', 'Class 2', 'students', 80, 'marks', 'One student in each class scored {x} marks', 'in which class this mark is higher', 'scored more than {x} marks'), ('the times, in minutes, taken by the runners of two clubs in the same race', 'Club 1', 'Club 2', 'runners', 60, 'times', 'One runner from each club took {x} minutes', 'in which club this time is longer', 'took more than {x} minutes'), ('the masses, in kilograms, of the parcels handled at two offices', 'Office 1', 'Office 2', 'parcels', 40, 'masses', 'One parcel at each office has a mass of {x} kg', 'at which office this mass is greater', 'has a mass of more than {x} kg')])
        n1, n2 = r.int(16, 40), r.int(16, 40)
        m1, m2 = [R(round(top*r.uniform(.5, .85)*10), 10) for _ in range(2)]
        s1, s2 = [R(round(top*r.uniform(.07, .16)*10), 10) for _ in range(2)]
        need(n1 != n2 and abs(m1-m2) > top*.05 and s1 != s2 and max(m1, m2) + 2*max(s1, s2) < 1.25*top)
        q.stem = f'<p>The following table gives a summary of {what}.</p>' + table(['', g1.replace('1', f'${S("1")}$'), g2.replace('2', f'${S("2")}$')], [f'Number of {who}', f'${q.g("n1", n1)}$', f'${q.g("n2", n2)}$'], ['Mean', f'${q.g("m1", m1, dec(m1))}$', f'${q.g("m2", m2, dec(m2))}$'], ['Standard deviation', f'${q.g("s1", s1, dec(s1))}$', f'${q.g("s2", s2, dec(s2))}$'])
        mu = F_(n1*m1 + n2*m2)/(n1+n2)
        P = q.part(f'<p>Find the mean for all the {who} together.</p>', 2).ans('value', mu, sf=True).step(rf'$\frac{{{n1}\times {dec(m1)}+{n2}\times {dec(m2)}}}{{{n1}+{n2}}}$', '(M1)').step(f'$={approx(mu)}$', 'A1').slip(F_(m1+m2)/2, 'The groups have different sizes, so the means must be weighted.').note('Find the two totals first, then divide by the number in both groups together.')
        q1, q2 = n1*(s1**2 + m1**2), n2*(s2**2 + m2**2)
        vr = F_(q1+q2)/(n1+n2) - mu**2
        sd = mp.sqrt(vr)
        P = q.part(rf'<p>Use the formula $\sigma^{S("2")}=\dfrac{{\sum x^{S("2")}}}{{n}}-\mu^{S("2")}$ to find the standard deviation for all the {who} together.</p>', 5).ans('value', sd, sf=True, band=mp.sqrt(F_(q1+q2)/(n1+n2) - back(mu)**2))
        P.step(rf'attempt to find $\sum x^2$ for one group', 'M1').step(rf'${n1}\left({dec(s1)}^2+{dec(m1)}^2\right)={dots(F_(q1), 8)}$', 'A1', (F_(q1), n1*(F_(s1)**2+F_(m1)**2))).step(rf'${n2}\left({dec(s2)}^2+{dec(m2)}^2\right)={dots(F_(q2), 8)}$', 'A1', (F_(q2), n2*(F_(s2)**2+F_(m2)**2))).step(rf'$\sigma^2=\frac{{{dots(F_(q1+q2), 8)}}}{{{n1+n2}}}-{dots(mu)}^2$', 'M1').step(rf'$\sigma={approx(sd)}$', 'A1')
        P.slip(F_(s1+s2)/2, 'Standard deviations cannot be averaged. Go back to the sums of squares.').note('Rearrange the formula to get the sum of squares for each group. Add the two sums, then use the formula again for everyone.')
        Mn, Sn = r.int(4, 8)*10, r.int(8, 18)
        a = Sn/sd
        b = Mn - a*mu
        need(abs(b) > .5)
        P = q.part(f'<p>All the {it} are changed by the formula $y=ax+b$, where $a>{S("0")}$, so that the new {it} have mean ${q.g("Mn", Mn)}$ and standard deviation ${q.g("Sn", Sn)}$. Find the value of $a$ and the value of $b$.</p>', 4).ans('value', a, f'a={sf3(a)}', sf=True, names=('a',), band=Sn/back(sd)).ans('value', b, f'b={sf3(b)}', sf=True, names=('b',), band=Mn - Sn/back(sd)*back(mu))
        P.step(rf'${dots(sd)}\,a={Sn}$', 'M1', (sd*a, Sn)).step(f'$a={approx(a)}$', 'A1').step(rf'${dots(mu)}\,a+b={Mn}$', 'M1', (mu*a+b, Mn)).step(f'$b={approx(b)}$', 'A1').note('Only a changes the standard deviation, so find a first. Then use the mean to find b.')
        x_ = int(round(float(m1 + s1*R(r.choice([-12, -8, 6, 9, 13, 16]), 10))))
        z1, z2 = F_(x_ - m1)/F_(s1), F_(x_ - m2)/F_(s2)
        need(abs(z1 - z2) > .15 and abs(z1) > .1 and abs(z2) > .1)
        P = q.part(f'<p>{has.format(x=chr(36) + q.g("x0", x_) + chr(36))}. By finding a standardized value for each of them, determine {cmp_} compared with the other {who}.</p>', 3).ans('value', z1, sf=True, names=(g1,)).ans('value', z2, sf=True, names=(g2,))
        P.step(rf'$z_1=\frac{{{x_}-{dec(m1)}}}{{{dec(s1)}}}={approx(z1)}$', 'M1', (F_(x_-m1)/F_(s1), z1)).step(rf'$z_2=\frac{{{x_}-{dec(m2)}}}{{{dec(s2)}}}={approx(z2)}$', 'A1', (F_(x_-m2)/F_(s2), z2)).step(f'the standardized value is greater for {g1 if z1 > z2 else g2}, so that is the answer', 'R1').note('A standardized value counts standard deviations above or below the mean. The greater one is higher within its own group.')
        G1 = g1.replace('1', f'${S("1")}$')
        lim = int(round(float(m1 + s1*R(r.choice([-14, -11, 7, 10, 14]), 10))))
        need(lim != x_)
        zz = F_(lim - m1)/F_(s1)
        pn = 1 - Phi(zz)
        P = q.part(f'<p>Assume that the {it} for {G1} are normally distributed with the mean and the standard deviation in the table. Find the probability that a randomly chosen {who[:-1]} from {G1} {more.format(x=chr(36) + q.g("lim", lim) + chr(36))}.</p>', 2).ans('value', pn, sf=True).step(rf'${Pr}(X{GT}{lim})$', '(M1)').step(f'$={approx(pn)}$', 'A1').slip(1-pn, 'That is the probability of a smaller value.').note('Write the probability statement first.', 'Distributions → Normal, then shade the right-hand region.')


@family('stat.conditional_study', 'Conditional probability in depth',
        {'day_by_day': ['SL4.11', 'SL4.6', 'AHL4.13', 'AHL1.15', 'SL1.3'], 'moving_counters': ['SL4.6', 'SL4.11', 'SL4.7', 'AHL4.13', 'SL2.7'], 'independent_events': ['SL4.11', 'SL4.6', 'SL4.5', 'SL1.6', 'SL2.7']},
        (1,), 'B', {'day_by_day': 4, 'moving_counters': 4, 'independent_events': 4}, points='')
def conditional_study(q, r, route):
    tf = lambda v: tx(sp.sympify(v))
    if route == 'day_by_day':
        den = r.choice([3, 4, 5, 6, 8, 10])
        a, b = R(r.int(1, den-1), den), R(r.int(1, den-1), den)
        need(a != b and a + b != 1 and a - b != 0)
        k = a - b
        Lm = b/(1-k)
        need(Lm.q <= 24 and 0 < Lm < 1)
        yes, no, verb, sent = r.choice([
            ('rains', 'does not rain', 'rain', 'On a day after a day with rain, the probability of rain is {a}. On a day after a day without rain, the probability of rain is {b}. It rains on day {1}.'),
            ('cycles', 'does not cycle', 'cycling', 'Ada goes to school either by bicycle or by bus. If she cycles on one day, the probability that she cycles on the next school day is {a}. If she takes the bus on one day, the probability that she cycles on the next school day is {b}. She cycles on day {1}.'),
            ('wins', 'does not win', 'a win', 'A chess player plays one game each day. After a win, the probability that the player wins the next game is {a}. After a game that is not a win, the probability that the player wins the next game is {b}. The player wins on day {1}.')])
        who = {'rains': 'it', 'cycles': 'Ada', 'wins': 'the player'}[yes]
        base = {'rains': 'rain', 'cycles': 'cycle', 'wins': 'win'}[yes]
        q.stem = '<p>' + sent.replace('{1}', f'${S("1")}$').replace('{a}', f'${q.g("a", a, r"\dfrac{%d}{%d}" % (a.p, a.q))}$').replace('{b}', f'${q.g("b", b, r"\dfrac{%d}{%d}" % (b.p, b.q))}$') + '</p>'
        p3 = a*a + (1-a)*b
        P = q.part(f'<p>Find the probability that {who} {yes} on day ${S("3")}$.</p>', 3).ans('value', p3)
        P.step('attempt to use a tree diagram with two branches for day $2$', '(M1)').step(rf'${tf(a)}\times {tf(a)}+{tf(1-a)}\times {tf(b)}$', 'A1', (a*a+(1-a)*b, p3)).step(f'$={tf(p3)}$', 'A1').slip(a*a, f'You counted only the path in which {who} {yes} on both days.').note('Draw a tree for days 2 and 3. Multiply along the branches, then add the paths that end the way you want.')
        c = a*a/p3
        P = q.part(f'<p>Given that {who} {yes} on day ${S("3")}$, find the probability that {who} also {yes} on day ${S("2")}$.</p>', 2).ans('value', c).step(rf'$\dfrac{{{big(a)}\times {big(a)}}}{{{big(p3)}}}$', 'M1', (a*a/p3, c)).step(f'$={tf(c)}$', 'A1').slip(a, 'That is the probability in the other order. The condition here is about day 3.').note('The condition goes in the denominator. You found its probability in part (a).')
        pr1 = rf'{tx(k)}p_n+{tx(b)}'
        P = q.part(rf'<p>Let $p_n$ be the probability that {who} {yes} on day $n$. Show that $p_{{n+{S("1")}}}={q.g("k", k)}p_n+{q.g("b2", b)}$.</p>', 2).proof()
        P.step(rf'$p_{{n+1}}={tf(a)}p_n+{tf(b)}\left(1-p_n\right)$', 'M1A1').step(rf'$p_{{n+1}}={pr1}$', 'AG').note(f'On day n there are two cases, with probabilities p and 1 − p. Write one term for each case.')
        co = 1 - Lm
        fm = rf'{tx(Lm)}+{tx(co)}\left({tx(k)}\right)^{{n-1}}'
        P = q.part(rf'<p>Use mathematical induction to prove that $p_n={q.g("form", Lm + co*k**(n-1), fm)}$ for all $n\in\mathbb{{Z}}^+$.</p>', 6).proof()
        P.step(rf'for $n=1$: $p_1=1$ and ${tx(Lm)}+{tx(co)}=1$, so the statement is true for $n=1$', 'A1', (Lm + co, 1)).step(rf'assumes that $p_m={tx(Lm)}+{tx(co)}\left({tx(k)}\right)^{{m-1}}$ for some $m\in\mathbb{{Z}}^+$', 'M1').step(rf'$p_{{m+1}}={tx(k)}\left({tx(Lm)}+{tx(co)}\left({tx(k)}\right)^{{m-1}}\right)+{tx(b)}$', 'M1').step(rf'$={tx(k*Lm)}{signed(b)}+{tx(co)}\left({tx(k)}\right)^{{m}}$', 'A1').step(rf'$={tx(Lm)}+{tx(co)}\left({tx(k)}\right)^{{m}}$, so the statement is true for $n=m+1$', 'A1', (k*Lm + b, Lm)).step('true for $n=1$, and true for $n=m$ implies true for $n=m+1$, so true for all positive integers $n$', 'R1')
        P.note('Use the recurrence from part (c) in the inductive step. Say clearly what you assume, and finish with a full concluding sentence.')
        P = q.part(f'<p>Write down the value that $p_n$ approaches as $n$ becomes large, and interpret this value in the context of the question.</p>', 2).ans('value', Lm).step(f'${tx(Lm)}$, because $\\left({tx(k)}\\right)^{{n-1}}\\to 0$', 'A1').step({'rains': 'in the long run it rains on this fraction of the days', 'cycles': 'in the long run Ada cycles on this fraction of the school days', 'wins': 'in the long run the player wins this fraction of the games'}[yes] + ', whatever happened on the first day', 'A1').note('A power of a number between −1 and 1 tends to 0. Say what the limit means for a day far in the future.')
    elif route == 'moving_counters':
        c1, c2 = r.choice([('red', 'blue'), ('black', 'white'), ('green', 'yellow'), ('gold', 'silver')])
        th = r.choice(['counters', 'balls', 'marbles', 'beads'])
        one = th[:-1]
        r1, w1, r2, w2 = r.int(2, 7), r.int(2, 7), r.int(1, 7), r.int(2, 7)
        N1, N2 = r1+w1, r2+w2
        need(r1 != w1 and N1 <= 10 and N2 <= 10 and N2 >= 4)
        pr = R(r1, N1)
        rr, wr = R(r2+1, N2+1), R(r2, N2+1)
        tot = pr*rr + (1-pr)*wr
        need(tot.q <= 110)
        q.stem = (f'<p>Bag $A$ contains ${q.g("r1", r1)}$ {c1} {th} and ${q.g("w1", w1)}$ {c2} {th}. Bag $B$ contains ${q.g("r2", r2)}$ {c1} {th if r2 > 1 else one} and ${q.g("w2", w2)}$ {c2} {th}.</p>'
                  f'<p>A {one} is taken at random from bag $A$ and put into bag $B$. Then a {one} is taken at random from bag $B$.</p>')
        P = q.part(f'<p>Find the probability that the {one} taken from bag $B$ is {c1}.</p>', 4).ans('value', tot)
        P.step('attempt to use a tree diagram, or to add the probabilities of two cases', 'M1').step(rf'$\frac{{{r1}}}{{{N1}}}\times\frac{{{r2+1}}}{{{N2+1}}}$', 'A1').step(rf'$\frac{{{w1}}}{{{N1}}}\times\frac{{{r2}}}{{{N2+1}}}$', 'A1').step(f'total $={tx(tot)}$', 'A1', (R(r1*(r2+1) + w1*r2, N1*(N2+1)), tot)).slip(pr*R(r2, N2) + (1-pr)*R(r2, N2), f'Bag B has one more {one} after the first step.').note(f'Bag B has one extra {one} when you choose from it. What it contains depends on the first {one}.')
        bk = pr*rr/tot
        P = q.part(f'<p>Given that the {one} taken from bag $B$ is {c1}, find the probability that the {one} taken from bag $A$ was {c1}.</p>', 2).ans('value', bk).step(rf'$\dfrac{{\dfrac{{{r1*(r2+1)}}}{{{N1*(N2+1)}}}}}{{{big(tot)}}}$', 'M1', (R(r1*(r2+1), N1*(N2+1))/tot, bk)).step(f'$={tx(bk)}$', 'A1').note('Divide the probability of the path “' + c1 + ', then ' + c1 + '” by your answer to part (a).')
        P = q.part(f'<p>Determine whether the events “the {one} taken from bag $A$ is {c1}” and “the {one} taken from bag $B$ is {c1}” are independent.</p>', 2).proof().step(rf'compares ${tx(bk)}$ with ${tx(pr)}$', 'M1').step('these are not equal, so the events are not independent', 'R1', bool(bk != pr)).note('Compare a conditional probability with the unconditional one. If they are equal, the events are independent.')
        E = pr + tot
        both, none = pr*rr, (1-pr)*(1-wr)
        ex1 = 1 - both - none
        P = q.part(f'<p>Let $X$ be the number of times that a {c1} {one} is taken in the two selections. Find the probability distribution of $X$ and find ${Ex}(X)$.</p>', 5)
        P.ans('tuple', (none, ex1, both), rf'\left({tx(none)},\,{tx(ex1)},\,{tx(both)}\right)', names=(r'P(X=0)', r'P(X=1)', r'P(X=2)')).ans('value', E, names=('E(X)',))
        P.step(rf'${Pr}(X=2)=\frac{{{r1}}}{{{N1}}}\times\frac{{{r2+1}}}{{{N2+1}}}={tx(both)}$', 'A1', (both, R(r1*(r2+1), N1*(N2+1)))).step(rf'${Pr}(X=0)=\frac{{{w1}}}{{{N1}}}\times\frac{{{w2+1}}}{{{N2+1}}}={tx(none)}$', 'A1', (none, R(w1*(w2+1), N1*(N2+1)))).step(rf'${Pr}(X=1)=1-{tx(both)}-{tx(none)}={tx(ex1)}$', 'A1', (1-both-none, ex1)).step(rf'the probabilities for $0,\,1,\,2$ are $\left({tx(none)},\,{tx(ex1)},\,{tx(both)}\right)$; attempt to use ${Ex}(X)=\sum x\,{Pr}(X=x)$', 'M1').step(rf'${Ex}(X)={tx(E)}$', 'A1', (ex1 + 2*both, E))
        P.note('Find the probabilities for 0 and 2 from single paths, then use the fact that the total is 1. Check your answer for E(X) against the probabilities.')
        m = r.int(1, 12)
        new = (pr*(r2+1) + (1-pr)*r2)/(N2+1+m)
        need(new.q <= 120)
        nu = pr*(r2+1) + (1-pr)*r2
        P = q.part(f'<p>The experiment is repeated from the beginning, but this time $n$ extra {c2} {th} are put into bag $B$ before the first step. The probability that the {one} taken from bag $B$ is {c1} is now ${q.g("new", new)}$. Find the value of $n$.</p>', 4).ans('value', sp.Integer(m), f'n={m}')
        P.step(rf'the denominator for bag $B$ is now ${N2+1}+n$', 'A1').step(rf'$\frac{{{r1}}}{{{N1}}}\times\frac{{{r2+1}}}{{{N2+1}+n}}+\frac{{{w1}}}{{{N1}}}\times\frac{{{r2}}}{{{N2+1}+n}}={tx(new)}$', 'M1').step(rf'$\frac{{{r1*(r2+1)+w1*r2}}}{{{N1}\left({N2+1}+n\right)}}={tx(new)}$', 'A1', (R(r1*(r2+1)+w1*r2, N1*(N2+1+m)), new)).step(f'$n={m}$', 'A1').note(f'Only the total number in bag B changes. Repeat part (a) with n in the denominators, then solve.')
    else:
        d1 = r.choice([3, 4, 5, 6, 8, 10])
        x = R(r.int(1, d1-1), d1)
        kk = r.choice([R(1, 2), R(2, 3), R(3, 4), R(3, 2), sp.Integer(2), sp.Integer(3), R(4, 3)])
        y = kk*x
        need(0 < y < 1 and y != x)
        u = x + y - x*y
        need(u.q <= 100)
        other = u/(kk*x)
        need(other > 1)
        kt = tx(kk)
        q.stem = f'<p>Two independent events $A$ and $B$ are such that ${Pr}(A)=x$, ${Pr}(B)={q.g("k", kk)}x$ and ${Pr}(A\\cup B)={q.g("u", u)}$.</p>'
        s = 1 + kk
        P = q.part('<p>Find the value of $x$.</p>', 5).ans('value', x, f'x={tx(x)}')
        P.step(rf'uses independence: ${Pr}(A\cap B)={kt}x^2$', 'A1').step(rf'attempt to use ${Pr}(A\cup B)={Pr}(A)+{Pr}(B)-{Pr}(A\cap B)$', 'M1').step(rf'$x+{kt}x-{kt}x^2={tx(u)}$', 'A1', (x + kk*x - kk*x*x, u)).step('attempt to solve the quadratic equation', 'M1').step(rf'$x={tx(x)}$, rejecting ${tx(other)}$ because a probability cannot be greater than $1$', 'A1', (other + kk*other - kk*other**2, u)).slip(R(u/s), 'You left out the intersection. Independent does not mean mutually exclusive.').note('Independent events: multiply to get the intersection. Then use the formula for the union and solve the quadratic equation.')
        ex1 = x*(1-y) + y*(1-x)
        P = q.part('<p>Find the probability that exactly one of the events $A$ and $B$ occurs.</p>', 2).ans('value', ex1).step(rf'${tx(u)}-{tx(x)}\times {tx(y)}${OR}${tx(x)}\times {tx(1-y)}+{tx(y)}\times {tx(1-x)}$', 'M1', (u - x*y, ex1)).step(f'$={tx(ex1)}$', 'A1').slip(u, 'That includes the case where both events occur.').note('Exactly one: take the union and remove the part where both occur.')
        cd = x*(1-y)/ex1
        P = q.part('<p>Given that exactly one of the events occurs, find the probability that it is $A$.</p>', 2).ans('value', cd).step(rf'$\dfrac{{{big(x*(1-y))}}}{{{big(ex1)}}}$', 'M1', (x*(1-y)/ex1, cd)).step(f'$={tx(cd)}$', 'A1').note('The condition goes in the denominator: it is your answer to part (b).')
        P = q.part("<p>Prove that, for any two independent events $A$ and $B$, the events $A'$ and $B$ are also independent.</p>", 3).proof()
        P.step(rf"${Pr}(A'\cap B)={Pr}(B)-{Pr}(A\cap B)$", 'M1').step(rf"$={Pr}(B)-{Pr}(A)\,{Pr}(B)$, because $A$ and $B$ are independent", 'A1').step(rf"$={Pr}(B)\left(1-{Pr}(A)\right)={Pr}(A')\,{Pr}(B)$, so $A'$ and $B$ are independent", 'R1').note('Work with general probabilities, not with the numbers from the question. A Venn diagram gives you the first line.')
        c = R(r.int(1, d1*2-1), d1*2)
        need(c not in (x, y) and x + c != 1)
        lo, hi = max(sp.Integer(0), x + c - 1), min(x, c)
        need(lo != hi)
        rg = rf'{tx(lo)}\leq {Pr}(A\cap C)\leq {tx(hi)}'
        P = q.part(rf'<p>A third event $C$ has ${Pr}(C)={q.g("c", c)}$. It is not known whether $A$ and $C$ are independent. Find the least and the greatest possible value of ${Pr}(A\cap C)$.</p>', 3)
        P.ans('value', lo, names=('least value',)).ans('value', hi, names=('greatest value',))
        P.step(rf'uses ${Pr}(A\cup C)\leq 1$, or one event inside the other', 'M1').step(f'least value ${tx(lo)}$' + (f', since ${tx(x)}+{tx(c)}-1={tx(lo)}$' if lo else ', when the events are mutually exclusive'), 'A1', (max(0, x+c-1), lo)).step(f'greatest value ${tx(hi)}$, when one event is contained in the other', 'A1').note('The intersection is greatest when one event lies inside the other. It is least when the union is as large as possible, but a union cannot be greater than 1.')
        P = q.part(rf'<p>Given instead that $A$ and $C$ are independent, find ${Pr}(A\cup C)$.</p>', 2).ans('value', x + c - x*c).step(rf'${tx(x)}+{tx(c)}-{tx(x)}\times {tx(c)}$', 'M1', (x+c-x*c, x+c-x*c)).step(f'$={tx(x+c-x*c)}$', 'A1').note('Now the intersection is the product, so use the formula for the union directly.')
