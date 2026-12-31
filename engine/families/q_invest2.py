import math
import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin
from ..fig import Axes, Plane
from .g_analysis import T, aim, sci
from .e_statistics import back, F_, btail
from .j_calculator import br, fr, LT, GT
from .k_exact import cf
from .q_invest import show, ask, V, W, AG, R, pi, one_, Pr, dstr_

x, y, n, k, t = sp.symbols('x y n k t')
bn = lambda a, b: rf'\left(\begin{{matrix}}{a}\\{b}\end{{matrix}}\right)'


@family('p3.counting', 'Counting with conditions', {'everything_misplaced': ['AHL1.10', 'AHL1.15', 'AHL5.19', 'SL4.7'], 'common_factors': ['SL1.6', 'AHL1.10', 'SL4.6', 'SL2.7'], 'no_neighbours': ['AHL1.10', 'SL4.6', 'SL1.6', 'SL5.1']}, (3,), '3', {'everything_misplaced': 5, 'common_factors': 5, 'no_neighbours': 5}, points='')
def counting(q, r, route):
    if route == 'everything_misplaced':
        thing, own, unit = r.choice([('letters are put at random into $n$ addressed envelopes, one in each', 'the correct envelope', 'letter'), ('students hand in their phones, and the phones are given back at random', 'their own phone', 'student'), ('guests leave their hats, and the hats are given back at random', 'their own hat', 'guest')])
        wh = {'letter': 'no letter is in the correct envelope', 'student': 'no student gets their own phone', 'guest': 'no guest gets their own hat'}[unit]
        ok, hint = {'letter': ('are in the correct envelope', 'You may suppose that letter $1$ is in envelope $j$, and consider whether letter $j$ is in envelope $1$.'),
                    'student': ('get their own phone', 'You may suppose that student $1$ gets the phone of student $j$, and consider whether student $j$ gets the phone of student $1$.'),
                    'guest': ('get their own hat', 'You may suppose that guest $1$ gets the hat of guest $j$, and consider whether guest $j$ gets the hat of guest $1$.')}[unit]
        D = [1, 0]
        while len(D) < 40:
            D.append((len(D)-1)*(D[-1]+D[-2]))
        q.stem = aim('how many ways there are to put everything in the wrong place') + T(f'<p>Suppose that $n$ {thing}. Let $D_n$ be the number of ways in which {wh}, for $n\\in\\mathbb{{Z}}^+$.</p>')
        ask(q, T('<p>Write down $D_1$, $D_2$ and $D_3$.</p>'), 2, 'i', ('tuple', (0, 1, 2), 'D_1=0,\\;D_2=1,\\;D_3=2', dict(names=('D₁', 'D₂', 'D₃'))), [('$D_1=0,\\;D_2=1,\\;D_3=2$', 'A2')], 'List the orders of 1, 2 and 3 objects in which no object is in its own place.')
        show(q, T('<p>Explain why $D_n=(n-1)\\left(D_{n-1}+D_{n-2}\\right)$ for $n\\geq3$. {hint}</p>'.replace('{hint}', hint)), 4, 'ii', [('number $1$ can take any of the other $n-1$ places; suppose that it takes place $j$', 'A1'), ('if number $j$ takes place $1$, the other $n-2$ can be misplaced in $D_{n-2}$ ways', 'R1'), ('if number $j$ does not take place $1$, then $n-1$ of them each have exactly one forbidden place, which gives $D_{n-1}$ ways', 'R1'), ('the two cases are separate, so the numbers are added, and there are $n-1$ choices for $j$', 'R1')], 'Follow the first object, and split into two cases.')
        N = r.int(6, 9)
        ask(q, T('<p>Find $D_{§}$.</p>', q.g('N', N)), 2, 'iii', V(one_(D[N])), [('attempt to use the rule repeatedly: $D_4=9$, $D_5=44$, $\\ldots$', 'M1'), (f'${D[N]}$', 'A1')], ('Use the rule from the part before, one step at a time.', 'Sequences → recurrent term of order 2.'))
        show(q, T('<p>Use mathematical induction to prove that $D_n=nD_{n-1}+(-1)^n$ for all $n\\geq2$.</p>'), 6, 'i', [('$n=2$: $D_2=1$ and $2\\times0+\\left(-1\\right)^2=1$', 'A1'), ('assume that $D_k=kD_{k-1}+\\left(-1\\right)^k$', 'M1'), ('$D_{k+1}=kD_k+kD_{k-1}$', 'M1'), ('$=kD_k+D_k-\\left(-1\\right)^k$', 'A1'), ('$=\\left(k+1\\right)D_k+\\left(-1\\right)^{k+1}$', 'A1'), ('true for $n=2$, and if true for $n=k$ then true for $n=k+1$, so true for all $n\\geq2$', 'R1')], 'Use the rule from part (a) for the next term. The assumption then replaces the last product.')
        show(q, T(r'<p>Let $q_n=\dfrac{D_n}{n!}$. Show that $q_n=q_{n-1}+\dfrac{(-1)^n}{n!}$, and hence that $q_n=1-\dfrac{1}{1!}+\dfrac{1}{2!}-\dfrac{1}{3!}+\ldots+\dfrac{(-1)^n}{n!}$.</p>'), 4, 'ii', [(r'$\frac{D_n}{n!}=\frac{nD_{n-1}}{n!}+\frac{\left(-1\right)^n}{n!}$', 'M1'), (r'$\frac{nD_{n-1}}{n!}=\frac{D_{n-1}}{\left(n-1\right)!}=q_{n-1}$', 'A1'), (r'$q_1=0=1-\frac{1}{1!}$', 'A1'), ('each step adds one more term of the sum', 'R1'), AG], 'Divide the result of the part before by n!. Then start at the first term and add one term at a time.')
        ask(q, r'<p>By considering the Maclaurin series of $\mathrm{e}^x$, find the exact value of $\displaystyle\lim_{n\to\infty}q_n$.</p>', 2, 'iii', V(sp.exp(-1), r'\frac{1}{\mathrm{e}}'), [('uses $x=-1$ in the series', 'M1'), (r'$\frac{1}{\mathrm{e}}$', 'A1')], 'The terms are the terms of the exponential series for one value of x.')
        m = r.int(5, 20)
        K = r.int(4, 12)
        P1 = R(D[m], math.factorial(m))
        kk = r.int(1, 3)
        v = btail(K, F_(P1), kk+1)
        need(.1 < v < .97)
        ask(q, T(f'<p>This is done with $§$ {unit}s on each of $§$ days, independently. Find the probability that on more than $§$ of these days {wh}.</p>', q.g('m', m), q.g('K', K), q.g('kk', kk)), 3, 'i', W(v), [(f'probability for one day: ${dots(F_(P1))}$', 'A1'), (f'recognises a binomial distribution with $n={K}$', 'M1'), (f'${approx(v)}$', 'A1')], ('Use the sum from part (b) to find the probability for one day.', 'Distributions → Binomial → right tail.'))
        ask(q, T(f'<p>For $n$ {unit}s, let $X$ be the number of them that {ok}. By writing $X$ as a sum of $n$ variables that are $0$ or $1$, find $\\mathrm{{E}}(X)$. You may use the fact that the expected value of a sum is the sum of the expected values.</p>'), 3, 'ii', V(one_(1)), [(r'each object is in the right place with probability $\frac{1}{n}$', 'A1'), (r'$\mathrm{E}(X)=n\times\frac{1}{n}$', 'M1'), ('$1$', 'A1')], 'Use one variable for each object. Its expected value is the probability that this object is in its place.')
    elif route == 'common_factors':
        pr_ = [2, 3, 5, 7, 11, 13]
        p, s = sorted(r.sample(pr_, 2))
        M = r.int(5, 40)*p*s
        al, be = r.int(1, 4), r.int(1, 3)
        N0 = p**al*s**be
        q.stem = aim('how many positive integers up to a given number have no common factor with it') + T(r'<p>For $n\in\mathbb{Z}^+$, $n>1$, let $\phi(n)$ be the number of integers from $1$ to $n$ that have no common factor with $n$ greater than $1$. For example, $\phi(6)=2$, because only $1$ and $5$ have this property.</p>')
        both = M//p+M//s-M//(p*s)
        ask(q, T('<p>Find how many of the integers from $1$ to $§$ are divisible by $§$ or by $§$.</p>', q.g('M', M), q.g('p', p), q.g('s', s)), 3, 'i', V(one_(both)), [(f'${M//p}$ are divisible by ${p}$ and ${M//s}$ are divisible by ${s}$', 'A1'), (f'attempt to subtract the ${M//(p*s)}$ that are divisible by both', 'M1'), (f'${M//p}+{M//s}-{M//(p*s)}={both}$', 'A1')], 'Numbers that are divisible by both are counted twice.')
        ask(q, T('<p>Find $\\phi(§)$.</p>', q.g('w', 12 if (p, s) != (2, 3) else 15)), 1, 'ii', V(one_(4 if (p, s) != (2, 3) else 8)), [(f'${4 if (p, s) != (2, 3) else 8}$', 'A1')], 'List the integers and cross out the ones with a common factor.')
        show(q, T(r'<p>Let $p$ be a prime number and $a\in\mathbb{Z}^+$. Show that $\phi\left(p^a\right)=p^a\left(1-\dfrac{1}{p}\right)$.</p>'), 3, 'i', [('an integer has a common factor with $p^a$ only if it is divisible by $p$', 'R1'), (r'there are $\frac{p^a}{p}$ multiples of $p$ from $1$ to $p^a$', 'A1'), (r'$p^a-\frac{p^a}{p}$', 'M1'), AG], 'Count the multiples of p and subtract them.')
        show(q, T(r'<p>Let $n=p^aq^b$, where $p$ and $q$ are different prime numbers and $a,\,b\in\mathbb{Z}^+$. Show that $\phi(n)=n\left(1-\dfrac{1}{p}\right)\left(1-\dfrac{1}{q}\right)$.</p>'), 4, 'ii', [(r'there are $\frac{n}{p}$ multiples of $p$, $\frac{n}{q}$ multiples of $q$ and $\frac{n}{pq}$ multiples of both', 'A1'), (r'$n-\frac{n}{p}-\frac{n}{q}+\frac{n}{pq}$', 'M1A1'), (r'$=n\left(1-\frac{1}{p}-\frac{1}{q}+\frac{1}{pq}\right)$', 'A1'), AG], 'Use the method of part (a)(i) and factorize.')
        ph = int(sp.totient(N0))
        need(20 < N0 < 40000)
        fx = lambda b, e: f'{b}^{{{e}}}' if e > 1 else f'{b}'
        ask(q, T('<p>Find $\\phi(§)$.</p>', q.g('N0', N0)), 3, 'iii', V(one_(ph)), [(rf'${N0}={fx(p, al)}\times{fx(s, be)}$', 'M1', (p**al*s**be, N0)), (rf'${N0}\times\frac{{{p-1}}}{{{p}}}\times\frac{{{s-1}}}{{{s}}}$', 'A1', (N0*R(p-1, p)*R(s-1, s), ph)), (f'${ph}$', 'A1')], 'Write the number as a product of powers of prime numbers first.')
        show(q, T(r'<p>Explain why $n-m$ has no common factor with $n$ if $m$ has no common factor with $n$, and hence show that for $n>2$ the sum of all the integers counted by $\phi(n)$ is $\dfrac{n\,\phi(n)}{2}$.</p>'), 4, None, [('a common factor of $n-m$ and $n$ also divides $n-\\left(n-m\\right)=m$', 'R1'), ('so the integers form pairs $m$ and $n-m$', 'M1'), ('each pair has the sum $n$', 'A1'), (r'there are $\frac{\phi(n)}{2}$ pairs', 'A1'), AG], 'Pair each integer with the one that completes it to n. The two numbers of a pair are different when n is greater than 2.')
        P1, P2 = sorted(r.sample([11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61], 2))
        nn, pp = P1*P2, (P1-1)*(P2-1)
        ask(q, T('<p>The number $§$ is the product of two prime numbers $p$ and $q$, and $\\phi(§)=§$. By finding $p+q$, find $p$ and $q$.</p>', q.g('nn', nn), q.g('nn', nn), q.g('pp', pp)), 5, None, ('set', [one_(P1), one_(P2)], f'{P1},\\;{P2}'), [(r'$\left(p-1\right)\left(q-1\right)=pq-\left(p+q\right)+1$', 'M1'), (f'$p+q={nn}+1-{pp}={P1+P2}$', 'A1', (nn+1-pp, P1+P2)), (f'$x^2-{P1+P2}x+{nn}=0$', 'M1A1', (P1*P1-(P1+P2)*P1+nn, 0)), (f'${P1},\\;{P2}$', 'A1')], ('Expand the formula for φ. The primes have a known sum and a known product.', 'Equations → polynomial of degree 2.'))
        L = r.choice([[2, 3, 5], [2, 3, 7], [3, 5, 7], [2, 5, 7]])
        v = sp.prod([1-R(1, e*e) for e in L])
        ask(q, T('<p>Two very large integers are chosen at random and independently. For a prime number $p$, the probability that an integer is divisible by $p$ is $\\dfrac{1}{p}$, and these events are independent for different prime numbers. Find the probability that $§$, $§$ and $§$ are not common factors of the two integers.</p>', *[q.g(f'l{i}', e) for i, e in enumerate(L)]), 3, 'i', W(F_(v), tx(v)), [(r'both integers are divisible by $p$ with probability $\frac{1}{p^2}$', 'M1'), (''.join([r'$', r'\times'.join(rf'\left(1-\frac{{1}}{{{e*e}}}\right)' for e in L), '$']), 'A1', (sp.prod([1-R(1, e*e) for e in L]), v)), (rf'${tx(v)}$', 'A1')], 'Find the probability that one prime number is not a common factor, and multiply.')
        lim = 6/mp.pi**2
        ask(q, T(r'<p>If all prime numbers are used, the probability that two large integers have no common factor greater than $1$ is $\dfrac{6}{\pi^2}$. Find the percentage error if the answer to part (e)(i) is used as an approximation of this value.</p>'), 2, 'ii', W((F_(v)-lim)/lim*100, band=(back(F_(v))-lim)/lim*100), [(rf'$\frac{{{dots(F_(v))}-{dots(lim)}}}{{{dots(lim)}}}\times100$', 'M1', ((F_(v)-lim)/lim, (F_(v)-lim)/lim)), (rf'${approx((F_(v)-lim)/lim*100)}$ percent', 'A1')], 'Divide the difference by the exact value.')
    else:
        q.stem = aim('choices in which no two chosen objects are next to each other') + T('<p>There are $n$ chairs in a row, and $k$ people sit down on $k$ different chairs. Only the set of chairs that are used matters. Let $g(n,\\,k)$ be the number of ways in which no two of the people are on neighbouring chairs.</p>')
        n1 = r.int(5, 8)
        ask(q, T('<p>Find $g(§,\\,2)$.</p>', q.g('n1', n1)), 2, 'i', V(one_(math.comb(n1, 2)-n1+1)), [(f'${math.comb(n1, 2)}$ pairs of chairs, and ${n1-1}$ of them are neighbours', 'M1'), (f'${math.comb(n1, 2)-n1+1}$', 'A1', (math.comb(n1, 2)-(n1-1), math.comb(n1, 2)-n1+1))], 'Count all pairs of chairs and subtract the neighbouring pairs.')
        show(q, T(rf'<p>Show that $g(n,\,k)={bn("n-k+1", "k")}$ for $2k\leq n+1$. You may start with the $n-k$ empty chairs.</p>'), 4, 'ii', [('puts the $n-k$ empty chairs in a row', 'M1'), ('there are $n-k+1$ gaps, counting both ends', 'A1'), ('two people are not neighbours exactly when they are in different gaps', 'R1'), (rf'the $k$ gaps can be chosen in ${bn("n-k+1", "k")}$ ways', 'A1'), AG], 'Place the empty chairs first. Then choose the gaps in which one chair with a person is put.')
        Nn, Kk = r.choice([(49, 6), (45, 6), (42, 6), (50, 5), (40, 6), (35, 5), (36, 5), (47, 6)])
        v = R(math.comb(Nn-Kk+1, Kk), math.comb(Nn, Kk))
        ask(q, T('<p>In a lottery, $§$ different numbers are chosen at random from the integers from $1$ to $§$. Find the probability that at least two of the chosen numbers are consecutive.</p>', q.g('Kk', Kk), q.g('Nn', Nn)), 3, 'iii', W(F_(1-v)), [(rf'$g({Nn},\,{Kk})={math.comb(Nn-Kk+1, Kk)}$', 'A1'), (rf'$1-\frac{{{math.comb(Nn-Kk+1, Kk)}}}{{{math.comb(Nn, Kk)}}}$', 'M1', (1-v, 1-v)), (f'${approx(F_(1-v))}$', 'A1')], ('Use the complement: no two numbers are consecutive.', 'Calculation → binomial(n, k).'))
        show(q, T('<p>Let $t_n$ be the total number of ways to choose any number of chairs from the row, including none, so that no two are neighbours. Show that $t_1=2$ and $t_2=3$, and explain why $t_{n+2}=t_{n+1}+t_n$.</p>'), 4, 'i', [('one chair: used or not used, so $t_1=2$; two chairs: none, the first or the second, so $t_2=3$', 'A1'), ('if the last of $n+2$ chairs is not used, there are $t_{n+1}$ ways for the others', 'R1'), ('if it is used, the chair before it must be empty, and there are $t_n$ ways for the others', 'R1'), ('the two cases are separate and include every choice, so the numbers are added', 'R1')], 'Look at the last chair: it is used or it is not used.')
        tt = [1, 2]
        while len(tt) < 60:
            tt.append(tt[-1]+tt[-2])
        m = r.int(8, 16)
        ask(q, T('<p>Find $t_{§}$.</p>', q.g('m', m)), 2, 'ii', V(one_(tt[m])), [(f'attempt to use the rule repeatedly: $t_3=5$, $t_4=8$', 'M1'), (f'${tt[m]}$', 'A1')], ('Add the last two numbers to get the next one.', 'Sequences → recurrent term of order 2.'))
        kd = [math.comb(m-j+1, j) for j in range((m+1)//2+1)]
        mj = max(range(len(kd)), key=lambda j: kd[j])
        need(kd.count(kd[mj]) == 1)
        ask(q, T('<p>One of these $t_{§}$ choices is made at random. Find the probability that exactly $§$ chairs are used.</p>', q.g('m', m), q.g('mj', mj)), 2, 'iii', W(F_(R(kd[mj], tt[m]))), [(rf'$\frac{{g({m},\,{mj})}}{{t_{{{m}}}}}=\frac{{{kd[mj]}}}{{{tt[m]}}}$', 'M1'), (f'${approx(F_(R(kd[mj], tt[m])))}$', 'A1')], 'Use part (a)(ii) for the numerator.')
        show(q, T(rf'<p>The $n$ chairs are now placed in a circle, so that the first and the last are also neighbours. By considering whether one particular chair is used, show that the number of ways to choose $k$ chairs with no two neighbours is ${bn("n-k", "k")}+{bn("n-k-1", "k-1")}$, for $1\leq k\leq\dfrac{{n}}{{2}}$ and $n\geq3$.</p>'), 4, 'i', [('if this chair is not used, the other $n-1$ chairs form a row', 'M1'), (rf'$g(n-1,\,k)={bn("n-k", "k")}$', 'A1'), ('if it is used, its two neighbours are empty, and $k-1$ chairs are chosen from a row of $n-3$', 'R1'), (rf'$g(n-3,\,k-1)={bn("n-k-1", "k-1")}$', 'A1'), AG], 'Without the chair, or without it and its two neighbours, the circle becomes a row.')
        c1 = r.int(9, 16)
        c2 = r.int(3, c1//2-1)
        w = math.comb(c1-c2, c2)+math.comb(c1-c2-1, c2-1)
        ask(q, T('<p>Find the probability that no two of $§$ people are neighbours if they choose their chairs at random from $§$ chairs in a circle.</p>', q.g('c2', c2), q.g('c1', c1)), 2, 'ii', W(F_(R(w, math.comb(c1, c2)))), [(rf'$\frac{{{w}}}{{{math.comb(c1, c2)}}}$', 'M1', (R(w, math.comb(c1, c2)), R(w, math.comb(c1, c2)))), (f'${approx(F_(R(w, math.comb(c1, c2))))}$', 'A1')], 'Divide by the number of all choices of chairs.')
        show(q, T(r'<p>A fair coin is tossed $n$ times. Explain why the probability that there are never two heads in a row is $h_n=\dfrac{t_n}{2^n}$.</p>'), 2, 'i', [('each toss is a chair, and a head means that the chair is used', 'R1'), ('there are $2^n$ equally likely results, and $t_n$ of them have no two neighbouring heads', 'R1')], 'Compare a toss with a chair that is used or not used.')
        show(q, T(r'<p>Show that $h_{n+2}=\dfrac{1}{2}h_{n+1}+\dfrac{1}{4}h_n$. Given that $h_{n+1}\leq h_n$, deduce that $h_{n+2}\leq\dfrac{3}{4}h_n$, and hence explain what happens to $h_n$ as $n\to\infty$.</p>'), 4, 'ii', [(r'$\frac{t_{n+2}}{2^{n+2}}=\frac{t_{n+1}}{2\times2^{n+1}}+\frac{t_n}{4\times2^n}$', 'M1A1'), (r'$h_{n+2}\leq\frac{1}{2}h_n+\frac{1}{4}h_n=\frac{3}{4}h_n$', 'A1'), (r'every two tosses multiply the probability by at most $\frac{3}{4}$, so $h_n\to0$', 'R1')], 'Divide the rule for t by a power of 2. Then compare with a geometric sequence.')


@family('p3.endless_sums', 'Endless sums', {'arctangents': ['AHL5.19', 'AHL3.9', 'SL1.8', 'AHL3.10'], 'logarithms': ['AHL5.19', 'SL1.7', 'SL2.6', 'SL1.6'], 'reciprocals': ['SL5.11', 'SL5.8', 'AHL5.12', 'SL1.7']}, (3,), '3', {'arctangents': 5, 'logarithms': 5, 'reciprocals': 5}, points='')
def endless_sums(q, r, route):
    if route == 'arctangents':
        q.stem = aim(r'how sums of simple fractions can be used to calculate $\pi$') + T(r'<p>For $x\geq0$ and $n\in\mathbb{N}$, let $s_n(x)=x-\dfrac{x^3}{3}+\dfrac{x^5}{5}-\ldots+(-1)^n\dfrac{x^{2n+1}}{2n+1}$.</p>')
        show(q, T(r'<p>Show that $1-t^2+t^4-\ldots+(-1)^nt^{2n}=\dfrac{1}{1+t^2}+(-1)^n\dfrac{t^{2n+2}}{1+t^2}$.</p>'), 3, 'i', [('recognises a geometric series with common ratio $-t^2$ and $n+1$ terms', 'M1'), (r'$\frac{1-\left(-t^2\right)^{n+1}}{1+t^2}$', 'A1'), (r'$-\left(-1\right)^{n+1}=\left(-1\right)^n$', 'A1'), AG], 'Use the formula for the sum of a geometric series and count the terms.')
        show(q, T(r'<p>By integrating from $0$ to $x$, show that $s_n(x)-\arctan x=(-1)^n\displaystyle\int_0^x\dfrac{t^{2n+2}}{1+t^2}\,\mathrm{d}t$.</p>'), 3, 'ii', [(r'the left side of part (a)(i) gives $s_n(x)$', 'M1A1'), (r'$\int_0^x\frac{1}{1+t^2}\,\mathrm{d}t=\arctan x$', 'A1'), AG], 'Integrate every term. One of the integrals is a standard result.')
        show(q, T(r'<p>Hence show that $\left|s_n(x)-\arctan x\right|\leq\dfrac{x^{2n+3}}{2n+3}$.</p>'), 3, 'iii', [(r'$\frac{t^{2n+2}}{1+t^2}\leq t^{2n+2}$', 'R1'), (r'$\int_0^xt^{2n+2}\,\mathrm{d}t$', 'M1'), (r'$=\frac{x^{2n+3}}{2n+3}$', 'A1'), AG], 'The denominator is at least 1, so leaving it out makes the integral greater.')
        e = r.choice(['0.01', '0.001', '0.002', '0.005', '0.004', '0.02', '0.0005'])
        ns = (4/mp.mpf(e)-3)/2
        N = int(mp.floor(ns))+1
        ask(q, T(r'<p>Since $\arctan 1=\dfrac{\pi}{4}$, $4s_n(1)$ is an approximation of $\pi$. Use part (a)(iii) to find the least value of $n$ for which it is certain that its error is less than $§$.</p>', q.g('e', e)), 3, 'i', V(one_(N), f'n={N}'), [(rf'$\frac{{4}}{{2n+3}}{LT}{e}$', 'M1A1'), (f'$n={N}$', 'A1')], 'The error is multiplied by 4 as well. Solve the inequality and take the first whole number.')
        show(q, T(r'<p>Show that $\arctan a+\arctan b=\arctan\left(\dfrac{a+b}{1-ab}\right)$ for $a,\,b>0$ with $ab<1$.</p>'), 4, 'ii', [(r'let $\alpha=\arctan a$ and $\beta=\arctan b$', 'M1'), (r'$\tan\left(\alpha+\beta\right)=\frac{\tan\alpha+\tan\beta}{1-\tan\alpha\tan\beta}=\frac{a+b}{1-ab}$', 'A1'), (r'$\frac{a+b}{1-ab}{GT}0$ and $0{LT}\alpha+\beta{LT}\pi$, so $\alpha+\beta{LT}\frac{\pi}{2}$'.replace('{GT}', GT).replace('{LT}', LT), 'R1'), (r'so $\alpha+\beta$ is the arctangent of this fraction', 'A1'), AG], 'Take the tangent of the left side. Then check that the angle is in the correct interval.')
        m = r.int(2, 9)
        b = R(m-1, m+1)
        ask(q, T(r'<p>Find the value of $b$ for which $\arctan\dfrac{1}{§}+\arctan b=\dfrac{\pi}{4}$.</p>', q.g('m', m)), 2, 'iii', V(b), [(rf'$\frac{{\frac{{1}}{{{m}}}+b}}{{1-\frac{{b}}{{{m}}}}}=1$', 'M1', ((R(1, m)+b)/(1-b/m), 1)), (f'$b={tx(b)}$', 'A1')], 'The tangent of π/4 is 1. Solve the equation for b.')
        j = r.int(2, 4)
        sn = lambda z, w: mp.fsum((-1)**i*mp.mpf(z)**(2*i+1)/(2*i+1) for i in range(w+1))
        ap = 4*(sn(mp.mpf(1)/2, j)+sn(mp.mpf(1)/3, j))
        er = abs(ap-mp.pi)
        ask(q, T(r'<p>It is given that $\arctan\dfrac{1}{2}+\arctan\dfrac{1}{3}=\dfrac{\pi}{4}$. Find the error in the approximation $\pi\approx4\left(s_{§}\left(\dfrac{1}{2}\right)+s_{§}\left(\dfrac{1}{3}\right)\right)$.</p>', q.g('j', j), q.g('j', j)), 3, 'iv', W(er, sci(er) if er < .001 else None), [(f'approximation ${dots(ap)}$', 'M1A1'), (rf'error ${sci(er) if er < .001 else approx(er)}$', 'A1')], ('Calculate both sums with their full values and compare with π.', 'Calculation → sum(expression, n, 0, last).'))
        show(q, T(r'<p>Let $\theta=\arctan\dfrac{1}{5}$. Show that $\tan 2\theta=\dfrac{5}{12}$ and $\tan 4\theta=\dfrac{120}{119}$.</p>'), 4, 'i', [(r'$\tan 2\theta=\frac{\frac{2}{5}}{1-\frac{1}{25}}$', 'M1A1', (R(2, 5)/(1-R(1, 25)), R(5, 12))), (r'$\tan 4\theta=\frac{\frac{10}{12}}{1-\frac{25}{144}}$', 'M1A1', (R(10, 12)/(1-R(25, 144)), R(120, 119))), AG], 'Use the double angle formula for the tangent twice.')
        show(q, T(r'<p>Hence show that $4\arctan\dfrac{1}{5}-\arctan\dfrac{1}{239}=\dfrac{\pi}{4}$.</p>'), 3, 'ii', [(r'$\tan\left(4\theta-\arctan\frac{1}{239}\right)=\frac{\frac{120}{119}-\frac{1}{239}}{1+\frac{120}{119}\times\frac{1}{239}}$', 'M1A1', ((R(120, 119)-R(1, 239))/(1+R(120, 119)*R(1, 239)), 1)), (r'this is $1$, and the angle is between $0$ and $\frac{\pi}{2}$', 'R1'), AG], 'Use the formula for the tangent of a difference.')
    elif route == 'logarithms':
        q.stem = aim('a fast way to calculate natural logarithms with fractions') + T(r'<p>For $-1<x<1$, let $f(x)=\ln\left(\dfrac{1+x}{1-x}\right)$.</p>')
        show(q, T(r"<p>Let $g(x)=\ln(1+x)$. Find $g'(0)$, $g''(0)$ and $g'''(0)$, and hence show that the Maclaurin series of $g(x)$ begins $x-\dfrac{x^2}{2}+\dfrac{x^3}{3}$.</p>"), 4, 'i', [(r"$g'(x)=\frac{1}{1+x}$, $\;g''(x)=-\frac{1}{\left(1+x\right)^2}$, $\;g'''(x)=\frac{2}{\left(1+x\right)^3}$", 'M1A1'), (r"$g'(0)=1$, $\;g''(0)=-1$, $\;g'''(0)=2$", 'A1'), (r'$0+x-\frac{x^2}{2!}+\frac{2x^3}{3!}$', 'A1'), AG], 'Differentiate three times and put the values at zero into the general Maclaurin series.')
        show(q, T(r'<p>The full series is $x-\dfrac{x^2}{2}+\dfrac{x^3}{3}-\dfrac{x^4}{4}+\ldots$ for $-1<x<1$. Hence show that $f(x)=2\left(x+\dfrac{x^3}{3}+\dfrac{x^5}{5}+\ldots\right)$.</p>'), 3, 'ii', [(r'$f(x)=\ln\left(1+x\right)-\ln\left(1-x\right)$', 'M1'), (r'$\ln\left(1-x\right)=-x-\frac{x^2}{2}-\frac{x^3}{3}-\frac{x^4}{4}-\ldots$', 'A1'), ('the even powers cancel and the odd powers are doubled', 'R1'), AG], 'Replace x with −x in the series and subtract.')
        M = r.choice([2, 3, 4, 5, 6, 7, 9, 10])
        X = R(M-1, M+1)
        ask(q, T(r'<p>Find the value of $x$ for which $f(x)=\ln §$.</p>', q.g('M', M)), 2, 'i', V(X, f'x={tx(X)}'), [(rf'$\frac{{1+x}}{{1-x}}={M}$', 'M1', ((1+X)/(1-X), M)), (f'$x={tx(X)}$', 'A1')], 'Put the fraction inside the logarithm equal to the number.')
        s3 = 2*mp.fsum(F_(X)**i/i for i in (1, 3, 5))
        pe = abs(s3-mp.log(M))/mp.log(M)*100
        ask(q, T(r'<p>The first three terms of the series in part (a)(ii) are used to approximate $\ln §$. Find the approximation and its percentage error.</p>', q.g('M', M)), 4, 'ii', [W(s3, names=('approximation',)), W(pe, sci(pe) if pe < .001 else None, names=('percentage error',))], [(rf'$2\left(x+\frac{{x^3}}{{3}}+\frac{{x^5}}{{5}}\right)$ with $x={tx(X)}$', 'M1'), (f'${approx(s3)}$', 'A1'), (rf'$\frac{{\left|{dots(s3)}-{dots(mp.log(M))}\right|}}{{{dots(mp.log(M))}}}\times100$', 'M1', (pe/100, pe/100)), (f'${sci(pe) if pe < .001 else approx(pe)}$ percent', 'A1')], 'Keep the full value of the approximation when you calculate the error.')
        show(q, T(r'<p>Show that the terms that are left out after $\dfrac{x^{2k-1}}{2k-1}$ have a sum that is less than $\dfrac{2x^{2k+1}}{(2k+1)\left(1-x^2\right)}$, for $0<x<1$.</p>'), 4, 'i', [(r'the terms left out are $2\left(\frac{x^{2k+1}}{2k+1}+\frac{x^{2k+3}}{2k+3}+\ldots\right)$', 'A1'), (r'each denominator is at least $2k+1$, so the sum is less than $\frac{2}{2k+1}\left(x^{2k+1}+x^{2k+3}+\ldots\right)$', 'R1'), (r'infinite geometric series with common ratio $x^2$', 'M1'), (r'$\frac{2}{2k+1}\times\frac{x^{2k+1}}{1-x^2}$', 'A1'), AG], 'Replace all denominators by the smallest one. A geometric series is left.')
        ex = r.int(4, 9)
        A = r.choice([2, 3])
        Xa = mp.mpf(A-1)/(A+1)
        bd = lambda j: 2*Xa**(2*j+1)/((2*j+1)*(1-Xa**2))
        j = 1
        while bd(j) >= mp.mpf(10)**-ex:
            j += 1
        need(bd(j) < .9*mp.mpf(10)**-ex)
        ask(q, T(r'<p>Find the least number of terms, $k$, for which this result guarantees that the error in the approximation of $\ln §$ is less than $10^{-§}$.</p>', q.g('A', A), q.g('ex', ex)), 3, 'ii', V(one_(j), f'k={j}'), [(rf'$\frac{{2\left(\frac{{1}}{{{A+1 if A == 2 else 2}}}\right)^{{2k+1}}}}{{\left(2k+1\right)\left(1-\frac{{1}}{{{9 if A == 2 else 4}}}\right)}}{LT}10^{{-{ex}}}$', 'M1'), (f'the values for ${j-1}$ and ${j}$ terms are ${sci(bd(j-1))}$ and ${sci(bd(j))}$', 'A1'), (f'$k={j}$', 'A1')], ('Put the value of x into the expression and make a table for k.', 'Functions → table.'))
        show(q, T(r'<p>Let $n\in\mathbb{Z}^+$. Show that $f\left(\dfrac{1}{2n+1}\right)=\ln\left(\dfrac{n+1}{n}\right)$.</p>'), 2, 'i', [(r'$\frac{1+\frac{1}{2n+1}}{1-\frac{1}{2n+1}}=\frac{2n+2}{2n}$', 'M1A1', ((1+1/(2*n+1))/(1-1/(2*n+1)), (2*n+2)/(2*n))), AG], 'Multiply the numerator and the denominator by 2n + 1.')
        n0 = r.int(2, 30)
        need(n0+1 != M)
        a1 = 2*(mp.mpf(1)/(2*n0+1)+mp.mpf(1)/(3*(2*n0+1)**3))
        ask(q, T(r'<p>Use the first two terms of the series to find an approximation of $\ln\dfrac{§}{§}$.</p>', q.g('n9', n0+1), q.g('n0', n0)), 2, 'ii', W(a1), [(rf'$2\left(\frac{{1}}{{{2*n0+1}}}+\frac{{1}}{{3\times{2*n0+1}^3}}\right)$', 'M1', (2*(R(1, 2*n0+1)+R(1, 3*(2*n0+1)**3)), a1)), (f'${approx(a1)}$', 'A1')], 'Use the value of x from the part before.')
        show(q, T(r'<p>Use the series to show that $\left(n+\dfrac{1}{2}\right)\ln\left(\dfrac{n+1}{n}\right)>1$ for all $n\in\mathbb{Z}^+$, and explain why this means that $\left(1+\dfrac{1}{n}\right)^{n+\frac{1}{2}}>\mathrm{e}$.</p>'), 3, 'iii', [(rf'all the terms are positive, so $\ln\left(\frac{{n+1}}{{n}}\right){GT}\frac{{2}}{{2n+1}}$', 'R1'), (r'multiplying by $n+\frac{1}{2}=\frac{2n+1}{2}$ gives the result', 'A1'), (r'the left side is the logarithm of $\left(1+\frac{1}{n}\right)^{n+\frac{1}{2}}$, and $\ln\mathrm{e}=1$', 'R1')], 'Keep only the first term of the series.')
    else:
        q.stem = aim('the sum of the reciprocals of the first positive integers') + T(r'<p>For $n\in\mathbb{Z}^+$, let $H_n=1+\dfrac{1}{2}+\dfrac{1}{3}+\ldots+\dfrac{1}{n}$.</p>')
        a = r.int(3, 6)
        Ha = sum(R(1, i) for i in range(1, a+1))
        ask(q, T('<p>Find $H_{§}$, giving your answer as a fraction.</p>', q.g('a', a)), 1, 'i', V(Ha), [(f'${tx(Ha)}$', 'A1')], 'Add the fractions with a common denominator.')
        show(q, T(r'<p>Show that $\dfrac{1}{k+1}<\displaystyle\int_k^{k+1}\dfrac{1}{x}\,\mathrm{d}x<\dfrac{1}{k}$ for $k\in\mathbb{Z}^+$.</p>'), 2, 'ii', [(rf'$\frac{{1}}{{k+1}}{LT}\frac{{1}}{{x}}{LT}\frac{{1}}{{k}}$ for $k{LT}x{LT}k+1$', 'R1'), ('the interval has length $1$, so the same inequalities are true for the integral', 'R1'), AG], 'Compare the area under the curve with two rectangles of width 1.')
        show(q, T(r'<p>Hence show that $\ln(n+1)<H_n$, and that $H_n<1+\ln n$ for $n>1$.</p>'), 5, 'iii', [(r'adding the right inequality for $k=1,\,\ldots,\,n$ gives $\int_1^{n+1}\frac{1}{x}\,\mathrm{d}x$ on the left', 'M1'), (rf'$\ln\left(n+1\right){LT}H_n$', 'A1'), (r'adding the left inequality for $k=1,\,\ldots,\,n-1$', 'M1'), (rf'$H_n-1{LT}\int_1^n\frac{{1}}{{x}}\,\mathrm{{d}}x$', 'A1'), (rf'$H_n{LT}1+\ln n$', 'A1'), AG], 'Add the inequalities for many values of k. The integrals join together to one integral.')
        show(q, T(r'<p>Explain what happens to $H_n$ as $n\to\infty$.</p>'), 1, 'iv', [(r'$\ln\left(n+1\right)\to\infty$, so $H_n$ also increases without limit', 'R1')], 'Look at the lower limit that you have found.')
        M = r.int(6, 25)
        v = mp.exp(M)-1
        ask(q, T('<p>Use the result $\\ln(n+1)<H_n$ to find the least positive integer $m$ for which this result guarantees that $H_n>§$ when $n=10^m$.</p>', q.g('M', M)), 3, 'v', V(one_(int(mp.ceil(mp.log10(v))))), [(rf'$\ln\left(n+1\right)\geq{M}$', 'M1'), (rf'$n\geq{sci(v)}$', 'A1'), (f'$m={int(mp.ceil(mp.log10(v)))}$', 'A1')], 'Make the lower limit at least as great as the number. Then round up to the next power of 10.')
        need(abs(mp.log10(v)-mp.nint(mp.log10(v))) > .02)
        show(q, T(r'<p>Let $d_n=H_n-\ln n$. Use part (a)(ii) to show that $d_{n+1}<d_n$.</p>'), 3, 'i', [(r'$d_{n+1}-d_n=\frac{1}{n+1}-\ln\left(n+1\right)+\ln n$', 'M1A1'), (rf'$=\frac{{1}}{{n+1}}-\int_n^{{n+1}}\frac{{1}}{{x}}\,\mathrm{{d}}x{LT}0$', 'R1'), AG], 'Subtract the two terms. The difference of the logarithms is an integral.')
        show(q, T('<p>Explain why $d_n$ approaches a limit between $0$ and $1$. You may use the fact that a decreasing sequence with a lower limit converges.</p>'), 2, 'ii', [(rf'$d_n{GT}\ln\left(n+1\right)-\ln n{GT}0$, so the sequence decreases and stays positive', 'R1'), ('it starts at $d_1=1$ and decreases, so the limit is less than $1$', 'R1')], 'Use the lower limit for H from part (a).')
        w = r.choice([50, 60, 80, 100, 120, 150, 200, 250, 300])
        dw = mp.harmonic(w)-mp.log(w)
        ask(q, T('<p>Find $d_{§}$.</p>', q.g('w', w)), 2, 'iii', W(dw), [(rf'$\sum_{{r=1}}^{{{w}}}\frac{{1}}{{r}}={dots(mp.harmonic(w))}$', 'M1'), (f'${approx(dw)}$', 'A1')], ('Calculate the sum with technology and subtract the logarithm.', 'Calculation → sum(1/n, n, 1, last).'))
        g = r.int(5, 12)
        big = dw+g*mp.log(10)
        ask(q, T('<p>Use this value as an approximation of the limit to estimate $H_n$ for $n=10^{§}$.</p>', q.g('g', g)), 2, 'iv', W(big, band=back(dw)+g*mp.log(10)), [(rf'$\ln\left(10^{{{g}}}\right)+{dots(dw)}$', 'M1', (g*mp.log(10)+dw, big)), (f'${approx(big)}$', 'A1')], 'For large n, H is almost equal to the logarithm plus the limit.')
        show(q, T(r'<p>Let $a_n=1-\dfrac{1}{2}+\dfrac{1}{3}-\dfrac{1}{4}+\ldots-\dfrac{1}{2n}$. Show that $a_n=H_{2n}-H_n$.</p>'), 3, 'i', [(r'adds and subtracts the terms with even denominators', 'M1'), (r'$a_n=H_{2n}-2\left(\frac{1}{2}+\frac{1}{4}+\ldots+\frac{1}{2n}\right)$', 'A1'), (r'the last bracket is $\frac{1}{2}H_n$', 'A1'), AG], 'Start with the sum of all the reciprocals. How much must you subtract to change the signs of the even terms?')
        ask(q, r'<p>Hence find the exact value of $\displaystyle\lim_{n\to\infty}a_n$.</p>', 4, 'ii', V(sp.log(2), r'\ln 2'), [(r'$a_n=d_{2n}+\ln\left(2n\right)-d_n-\ln n$', 'M1A1'), (r'$d_{2n}$ and $d_n$ have the same limit, so their difference approaches $0$', 'R1'), (r'$\ln 2$', 'A1')], 'Write both sums with d. The two limits cancel.')


@family('p3.touching_curves', 'Curves that touch', {'sliding_ladder': ['AHL5.14', 'SL3.8', 'SL5.8', 'AHL5.16'], 'closest_circle': ['AHL5.14', 'SL5.8', 'SL5.4', 'SL2.1'], 'hanging_cable': ['SL5.11', 'SL5.6', 'SL2.9', 'AHL5.17']}, (3,), '3', {'sliding_ladder': 5, 'closest_circle': 5, 'hanging_cable': 5}, points='ABPQO')
def touching_curves(q, r, route):
    if route == 'sliding_ladder':
        q.stem = aim('the curve that a sliding ladder touches in all of its positions') + T(r'<p>A ladder $[AB]$ of length $L$ slides so that $A$ is always on the positive $x$-axis and $B$ is always on the positive $y$-axis. Let $\theta$ be the acute angle between the ladder and the $x$-axis, where $0<\theta<\dfrac{\pi}{2}$.</p>')
        f = Plane(200, 180).seg((0, 0), (4.4, 0)).seg((0, 0), (0, 4.4))
        for d in (18, 34, 50, 66, 80):
            a = math.radians(d)
            f.seg((4*math.cos(a), 0), (0, 4*math.sin(a)))
        q.figure = f.text((0, 0), 'O', -8, 8).svg()
        q.stem += '{FIG}'
        show(q, T(r'<p>Show that the line through $A$ and $B$ has equation $y=L\sin\theta-x\tan\theta$.</p>'), 3, 'i', [(r'$A(L\cos\theta,\,0)$ and $B(0,\,L\sin\theta)$', 'A1'), (r'the gradient is $-\frac{L\sin\theta}{L\cos\theta}=-\tan\theta$', 'M1A1'), AG], 'Use the right-angled triangle to find the coordinates of the two ends.')
        show(q, T(r'<p>For a fixed value of $x$, where $0<x<L$, the height of the ladder above the point $(x,\,0)$ depends on $\theta$. Show that this height has its greatest value when $\cos^3\theta=\dfrac{x}{L}$. You may assume that the stationary value is a maximum.</p>'), 4, 'ii', [(r'$\frac{\mathrm{d}y}{\mathrm{d}\theta}=L\cos\theta-\frac{x}{\cos^2\theta}$', 'M1A1'), (r'$L\cos\theta-\frac{x}{\cos^2\theta}=0$', 'M1'), (r'$L\cos^3\theta=x$', 'A1'), AG], 'Here x is a constant and θ is the variable. Differentiate with respect to θ.')
        show(q, T(r'<p>Show that this greatest height is $y=L\sin^3\theta$.</p>'), 3, 'iii', [(r'$y=L\sin\theta-L\cos^3\theta\tan\theta$', 'M1'), (r'$=L\sin\theta\left(1-\cos^2\theta\right)$', 'A1'), (r'$1-\cos^2\theta=\sin^2\theta$', 'A1'), AG], 'Replace x in the equation of the line. Then use a trigonometric identity.')
        show(q, T(r'<p>The curve $C$ consists of all the points $\left(L\cos^3\theta,\,L\sin^3\theta\right)$. Show that $x^{\frac{2}{3}}+y^{\frac{2}{3}}=L^{\frac{2}{3}}$ for every point of $C$.</p>'), 2, 'i', [(r'$x^{\frac{2}{3}}=L^{\frac{2}{3}}\cos^2\theta$ and $y^{\frac{2}{3}}=L^{\frac{2}{3}}\sin^2\theta$', 'M1'), (r'adding gives $L^{\frac{2}{3}}\left(\cos^2\theta+\sin^2\theta\right)=L^{\frac{2}{3}}$', 'A1'), AG], 'Find the cube root of each coordinate and square it.')
        show(q, T(r'<p>Use implicit differentiation to show that the gradient of $C$ at the point with angle $\theta$ is $-\tan\theta$, and explain what this means for the ladder.</p>'), 4, 'ii', [(r'$\frac{2}{3}x^{-\frac{1}{3}}+\frac{2}{3}y^{-\frac{1}{3}}\frac{\mathrm{d}y}{\mathrm{d}x}=0$', 'M1'), (r'$\frac{\mathrm{d}y}{\mathrm{d}x}=-\left(\frac{y}{x}\right)^{\frac{1}{3}}$', 'A1'), (r'$=-\frac{\sin\theta}{\cos\theta}=-\tan\theta$', 'A1'), ('the ladder passes through this point with the same gradient, so it is a tangent to $C$', 'R1')], 'Differentiate the equation of the curve and put in the coordinates. Compare with the gradient of the ladder.')
        L = r.int(3, 12)
        d = r.choice([v for v in ('0.5', '1', '1.5', '2', '2.5', '3', '4') if mp.mpf(v) < L*mp.mpf('.8')])
        hh = (mp.cbrt(L)**2-mp.cbrt(mp.mpf(d))**2)**mp.mpf(1.5)
        ask(q, T('<p>A ladder of length $§$ metres slides down a vertical wall. Find the greatest height that it reaches above the point on the ground that is $§$ metres from the wall.</p>', q.g('L', L), q.g('d', d)), 2, 'iii', W(hh), [(rf'$y^{{\frac{{2}}{{3}}}}={L}^{{\frac{{2}}{{3}}}}-{d}^{{\frac{{2}}{{3}}}}$', 'M1', (hh**(mp.mpf(2)/3), mp.mpf(L)**(mp.mpf(2)/3)-mp.mpf(d)**(mp.mpf(2)/3))), (f'${approx(hh)}$ metres', 'A1')], 'Use the equation of the curve with this value of x.')
        u, v = r.sample(['1.2', '1.4', '1.5', '1.6', '1.8', '2', '2.1', '2.4', '2.5', '3'], 2)
        LL = (mp.cbrt(mp.mpf(u))**2+mp.cbrt(mp.mpf(v))**2)**mp.mpf(1.5)
        ask(q, T('<p>Two corridors of widths $§$ metres and $§$ metres meet at a right angle. A thin ladder is carried horizontally around the corner. Find the length of the longest ladder for which this is possible.</p>', q.g('u', u), q.g('v', v)), 3, None, W(LL), [('recognises that the inner corner must not be below the curve $C$', 'M1'), (rf'$L^{{\frac{{2}}{{3}}}}={u}^{{\frac{{2}}{{3}}}}+{v}^{{\frac{{2}}{{3}}}}$', 'A1', (LL**(mp.mpf(2)/3), mp.mpf(u)**(mp.mpf(2)/3)+mp.mpf(v)**(mp.mpf(2)/3))), (f'${approx(LL)}$ metres', 'A1')], 'Take the outer walls as the axes. The inner corner is then the point with these two distances as coordinates.')
        show(q, T(r'<p>Use the substitution $x=L\cos^3\theta$ to show that the area of the region enclosed by $C$ and the axes is $3L^2\displaystyle\int_0^{\frac{\pi}{2}}\sin^4\theta\cos^2\theta\,\mathrm{d}\theta$.</p>'), 4, 'i', [(r'$\mathrm{d}x=-3L\cos^2\theta\sin\theta\,\mathrm{d}\theta$', 'A1'), (r'$x=0$ gives $\theta=\frac{\pi}{2}$, and $x=L$ gives $\theta=0$', 'A1'), (r'$\int_{\frac{\pi}{2}}^0L\sin^3\theta\left(-3L\cos^2\theta\sin\theta\right)\,\mathrm{d}\theta$', 'M1'), ('exchanging the limits changes the sign', 'A1'), AG], 'Change y, dx and both limits.')
        L2 = r.int(2, 9)
        ar = 3*mp.pi*L2**2/32
        ask(q, T('<p>Find this area for a ladder of length $§$ metres.</p>', q.g('L2', L2)), 2, 'ii', W(ar), [(rf'$3\times{L2}^2\times{dots(mp.pi/32)}$', 'M1', (ar, ar)), (f'${approx(ar)}$ square metres', 'A1')], ('Calculate the integral with technology.', 'Calculation → int(function, x, 0, π/2), in radians.'))
    elif route == 'closest_circle':
        q.stem = aim('the circle that fits a curve best at a given point') + T("<p>The <b>closest circle</b> to a curve $y=f(x)$ at a point $P$ of the curve is the circle through $P$ that has the same values of $\\dfrac{\\mathrm{d}y}{\\mathrm{d}x}$ and $\\dfrac{\\mathrm{d}^2y}{\\mathrm{d}x^2}$ at $P$ as the curve. Its radius shows how sharply the curve bends.</p>")
        a = r.int(2, 9)
        show(q, T(r'<p>The lower half of the circle $x^2+(y-\rho)^2=\rho^2$ has equation $y=\rho-\sqrt{\rho^2-x^2}$. Show that $\dfrac{\mathrm{d}y}{\mathrm{d}x}=0$ and $\dfrac{\mathrm{d}^2y}{\mathrm{d}x^2}=\dfrac{1}{\rho}$ when $x=0$.</p>'), 4, 'i', [(r'$\frac{\mathrm{d}y}{\mathrm{d}x}=\frac{x}{\sqrt{\rho^2-x^2}}$, which is $0$ when $x=0$', 'M1A1'), (r'$\frac{\mathrm{d}^2y}{\mathrm{d}x^2}=\frac{\sqrt{\rho^2-x^2}+\frac{x^2}{\sqrt{\rho^2-x^2}}}{\rho^2-x^2}$', 'A1'), (r'when $x=0$ this is $\frac{\rho}{\rho^2}=\frac{1}{\rho}$', 'A1'), AG], 'Use the chain rule and then the quotient rule.')
        ask(q, T('<p>Hence find the radius of the closest circle to the curve $y=§$ at the origin.</p>', q.g('f0', a*x**2, f'{a}x^2')), 2, 'ii', V(R(1, 2*a), rf'\rho={tx(R(1, 2*a))}'), [(rf'$\frac{{1}}{{\rho}}={2*a}$', 'M1'), (rf'$\rho={tx(R(1, 2*a))}$', 'A1')], 'The second derivatives of the circle and of the curve must be equal.')
        dy, d2 = r'\frac{\mathrm{d}y}{\mathrm{d}x}', r'\frac{\mathrm{d}^2y}{\mathrm{d}x^2}'
        show(q, T(r"<p>Let $(x-h)^2+(y-k)^2=\rho^2$ be the closest circle at a point where $\dfrac{\mathrm{d}y}{\mathrm{d}x}=m$ and $\dfrac{\mathrm{d}^2y}{\mathrm{d}x^2}=s$, with $s\neq0$. By differentiating this equation twice, show that $y-k=-\dfrac{1+m^2}{s}$ and $x-h=\dfrac{m\left(1+m^2\right)}{s}$.</p>"), 5, 'i', [(rf'$2\left(x-h\right)+2\left(y-k\right){dy}=0$', 'M1A1'), (rf'$1+\left({dy}\right)^2+\left(y-k\right){d2}=0$', 'M1A1'), (r'$y-k=-\frac{1+m^2}{s}$, and $x-h=-\left(y-k\right)m$', 'A1'), AG], 'Use implicit differentiation. The second equation gives y − k, and the first one then gives x − h.')
        show(q, T(r'<p>Hence show that $\rho=\dfrac{\left(1+m^2\right)^{\frac{3}{2}}}{|s|}$.</p>'), 3, 'ii', [(r'$\rho^2=\frac{m^2\left(1+m^2\right)^2}{s^2}+\frac{\left(1+m^2\right)^2}{s^2}$', 'M1'), (r'$=\frac{\left(1+m^2\right)^3}{s^2}$', 'A1'), ('takes the positive square root', 'A1'), AG], 'Put both differences into the equation of the circle and factorize.')
        c = r.choice([2, 3, 4, 5, 6])
        x0 = r.int(1, 6)
        need(x0 != c)
        rad = lambda z: (1+(c/z)**2)**mp.mpf(1.5)*z*z/c
        ask(q, T(r'<p>Find the radius of the closest circle to the curve $y=§$ at the point where $x=§$.</p>', q.g('fl', c*sp.log(x), rf'{c}\ln x'), q.g('x0', x0)), 3, 'i', W(rad(mp.mpf(x0))), [(rf'$m=\frac{{{c}}}{{x}}$ and $s=-\frac{{{c}}}{{x^2}}$', 'A1'), (rf'$\frac{{\left(1+{br(tx(R(c, x0)))}^2\right)^{{\frac{{3}}{{2}}}}}}{{{tx(R(c, x0*x0))}}}$', 'M1', ((1+mp.mpf(c)**2/x0**2)**mp.mpf(1.5)*x0*x0/c, rad(mp.mpf(x0)))), (f'${approx(rad(mp.mpf(x0)))}$', 'A1')], 'Find both derivatives at the point and use the formula. The radius is positive.')
        xm = c/mp.sqrt(2)
        ask(q, T(r'<p>Find the value of $x$ at which this curve bends most sharply, and the radius of the closest circle there.</p>'), 4, 'ii', [W(xm, f'x={sf3(xm)}', names=('x',)), W(rad(xm), names=('radius',))], [(rf'$\rho=\frac{{\left(x^2+{c*c}\right)^{{\frac{{3}}{{2}}}}}}{{{c}x}}$', 'A1'), ('attempt to find the minimum of this function', 'M1'), (f'$x={approx(xm)}$', 'A1'), (rf'$\rho={approx(rad(xm))}$', 'A1')], ('The curve bends most sharply where the radius is smallest.', 'Functions → graph → Calculate → Minimum.'))
        W_, h = r.int(20, 60), r.choice([4, 5, 6, 8, 10])
        A_ = mp.mpf(h)/W_**2
        rr = 1/(2*A_)
        g = mp.mpf('9.8')
        vm = mp.sqrt(g*rr)
        ask(q, T(r'<p>The top of a hill on a road has the shape of the curve $y=§-\dfrac{§x^2}{§}$, where $x$ and $y$ are in metres. A car stays on the road at the top if its speed $v$, in metres per second, satisfies $\dfrac{v^2}{\rho}\leq 9.8$, where $\rho$ is the radius of the closest circle. Find the greatest speed at which the car stays on the road.</p>', q.g('h', h), q.g('h', h), q.g('W2', W_**2)), 3, None, W(vm), [(rf'$\rho=\frac{{{W_**2}}}{{{2*h}}}={dots(rr) if rr != int(rr) else int(rr)}$', 'M1A1', (rr, R(W_**2, 2*h))), (f'$v={approx(vm)}$', 'A1')], 'The top is at x = 0, where the first derivative is zero.')
        show(q, T(r'<p>Show that the centre of the closest circle to the curve $y=x^2$ at the point $\left(t,\,t^2\right)$ is $\left(-4t^3,\,3t^2+\dfrac{1}{2}\right)$.</p>'), 3, 'i', [('$m=2t$ and $s=2$', 'A1'), (r'$h=t-\frac{2t\left(1+4t^2\right)}{2}=-4t^3$', 'M1', (t-2*t*(1+4*t**2)/2, -4*t**3)), (r'$k=t^2+\frac{1+4t^2}{2}=3t^2+\frac{1}{2}$', 'A1', (t**2+(1+4*t**2)/2, 3*t**2+R(1, 2))), AG], 'Use part (b)(i) with the two derivatives of this curve.')
        ask(q, T('<p>Find a Cartesian equation of the curve on which all of these centres lie, in the form $x^2=c\\left(y-\\dfrac{1}{2}\\right)^3$, where $c\\in\\mathbb{Q}$. State the value of $c$.</p>'), 2, 'ii', V(R(16, 27), rf'c={tx(R(16, 27))}'), [(r'$t^2=\frac{1}{3}\left(y-\frac{1}{2}\right)$ and $x^2=16t^6$', 'M1'), (r'$c=\frac{16}{27}$', 'A1')], 'Write t² in terms of y. The square of x contains t⁶, which is the cube of t².')
    else:
        q.stem = aim('the length and the shape of a hanging cable') + T(r'<p>The length of the graph of $y=f(x)$ from $x=a$ to $x=b$ is $\displaystyle\int_a^b\sqrt{1+\left(\dfrac{\mathrm{d}y}{\mathrm{d}x}\right)^2}\,\mathrm{d}x$. All distances are in metres.</p>')
        show(q, T(r'<p>Show that this formula gives the correct length of the line segment from $(0,\,0)$ to $(b,\,mb)$, where $b>0$.</p>'), 3, 'i', [(r'$\int_0^b\sqrt{1+m^2}\,\mathrm{d}x=b\sqrt{1+m^2}$', 'M1A1'), (r'the distance between the points is $\sqrt{b^2+m^2b^2}=b\sqrt{1+m^2}$', 'A1'), AG], 'The gradient is constant. Compare the integral with the distance formula.')
        a, b = r.choice(['0.02', '0.03', '0.04', '0.05', '0.1', '0.2']), r.int(4, 15)
        A_ = mp.mpf(a)
        le = mp.quad(lambda s: mp.sqrt(1+4*A_*A_*s*s), [0, b])
        need(le > b*1.01)
        ask(q, T('<p>Find the length of the curve $y=§$ from $x=0$ to $x=§$.</p>', q.g('fp', R(a)*x**2, f'{a}x^2'), q.g('b', b)), 2, 'ii', W(le), [(rf'$\int_0^{{{b}}}\sqrt{{1+\left({dstr_(2*A_)}x\right)^2}}\,\mathrm{{d}}x$', 'M1'), (f'${approx(le)}$', 'A1')], ('Differentiate and use the formula.', 'Calculation → int(function, x, lower, upper).'))
        ch = r'\frac{c}{2}\left(\mathrm{e}^{\frac{x}{c}}+\mathrm{e}^{-\frac{x}{c}}\right)'
        show(q, T(r'<p>A hanging cable has the shape of the curve $y=\dfrac{c}{2}\left(\mathrm{e}^{\frac{x}{c}}+\mathrm{e}^{-\frac{x}{c}}\right)$, where $c>0$. Show that $1+\left(\dfrac{\mathrm{d}y}{\mathrm{d}x}\right)^2=\dfrac{y^2}{c^2}$.</p>'), 5, 'i', [(r'$\frac{\mathrm{d}y}{\mathrm{d}x}=\frac{1}{2}\left(\mathrm{e}^{\frac{x}{c}}-\mathrm{e}^{-\frac{x}{c}}\right)$', 'M1A1'), (r'$\left(\frac{\mathrm{d}y}{\mathrm{d}x}\right)^2=\frac{1}{4}\left(\mathrm{e}^{\frac{2x}{c}}-2+\mathrm{e}^{-\frac{2x}{c}}\right)$', 'A1'), (r'$1+\left(\frac{\mathrm{d}y}{\mathrm{d}x}\right)^2=\frac{1}{4}\left(\mathrm{e}^{\frac{2x}{c}}+2+\mathrm{e}^{-\frac{2x}{c}}\right)$', 'M1'), (r'$=\frac{1}{4}\left(\mathrm{e}^{\frac{x}{c}}+\mathrm{e}^{-\frac{x}{c}}\right)^2$', 'A1'), AG], 'Differentiate, square and add 1. The result is again a perfect square.')
        show(q, T(r'<p>Hence show that the length of the cable from $x=0$ to $x=b$ is $\dfrac{c}{2}\left(\mathrm{e}^{\frac{b}{c}}-\mathrm{e}^{-\frac{b}{c}}\right)$.</p>'), 4, 'ii', [(r'$\int_0^b\frac{y}{c}\,\mathrm{d}x$', 'M1'), (r'$=\frac{1}{2}\int_0^b\left(\mathrm{e}^{\frac{x}{c}}+\mathrm{e}^{-\frac{x}{c}}\right)\,\mathrm{d}x$', 'A1'), (r'$=\frac{1}{2}\left[c\mathrm{e}^{\frac{x}{c}}-c\mathrm{e}^{-\frac{x}{c}}\right]_0^b$', 'A1'), ('the value at $0$ is $0$', 'A1'), AG], 'The square root is y divided by c. Integrate the two exponentials.')
        show(q, T('<p>Show that the area between the cable and the $x$-axis from $x=0$ to $x=b$ is $c$ times the length of this part of the cable.</p>'), 2, 'iii', [(r'the area is $\int_0^by\,\mathrm{d}x$', 'M1'), (r'the length is $\int_0^b\frac{y}{c}\,\mathrm{d}x=\frac{1}{c}\int_0^by\,\mathrm{d}x$', 'A1'), AG], 'Compare the two integrals.')
        w = r.int(10, 50)*2
        s = r.int(max(2, w//12), w//3)
        hb = mp.mpf(w)/2
        c = root(lambda z: z*(mp.cosh(hb/z)-1)-s, mp.mpf(hb)/6, mp.mpf(hb)*60)
        need(5 < c)
        ask(q, T(r'<p>A cable of this shape hangs between two poles of equal height that are $§$ metres apart. Its lowest point, at $x=0$, is $§$ metres lower than its ends. Find the value of $c$.</p>', q.g('w', w), q.g('s', s)), 3, 'i', W(c, f'c={sf3(c)}'), [(rf'$\frac{{c}}{{2}}\left(\mathrm{{e}}^{{\frac{{{w//2}}}{{c}}}}+\mathrm{{e}}^{{-\frac{{{w//2}}}{{c}}}}\right)-c={s}$', 'M1A1', (c*(mp.cosh(hb/c)-1), s)), (f'$c={approx(c)}$', 'A1')], ('The height at the lowest point is c. Find the difference of the heights at the end and in the middle.', 'Equations → solver, or graph both sides.'))
        lc = 2*c*mp.sinh(hb/c)
        cb = back(c)
        ask(q, '<p>Find the length of this cable.</p>', 2, 'ii', W(lc, band=2*cb*mp.sinh(hb/cb)), [(rf'$2\times\frac{{c}}{{2}}\left(\mathrm{{e}}^{{\frac{{{w//2}}}{{c}}}}-\mathrm{{e}}^{{-\frac{{{w//2}}}{{c}}}}\right)$ with $c={dots(c)}$', 'M1'), (f'${approx(lc)}$ metres', 'A1')], 'Use the formula for one half of the cable and double it.')
        ap = mp.mpf(s)/hb**2
        lp = 2*mp.quad(lambda z: mp.sqrt(1+4*ap*ap*z*z), [0, hb])
        ask(q, T(r'<p>An engineer uses a curve of the form $y=px^2+d$ with the same ends and the same lowest point instead. Find the length of this curve.</p>'), 4, 'iii', W(lp), [(rf'$p=\frac{{{s}}}{{{w//2}^2}}={dots(ap)}$', 'M1A1', (R(s, (w//2)**2), ap)), (rf'$2\int_0^{{{w//2}}}\sqrt{{1+\left(2px\right)^2}}\,\mathrm{{d}}x$', 'M1'), (f'${approx(lp)}$ metres', 'A1')], ('Find p from the position of the end. The number d does not change the length.', 'Calculation → int(function, x, 0, half of the width).'))
        pd = abs(lp-lc)/lc*100
        need(pd > .004)
        ask(q, '<p>Find the percentage error if the length of this curve is used as an approximation of the length of the cable. Use the unrounded lengths.</p>', 2, 'iv', W(pd), [(rf'$\frac{{\left|{dots(lp)}-{dots(lc)}\right|}}{{{dots(lc)}}}\times100$', 'M1', (pd/100, pd/100)), (f'${approx(pd)}$ percent', 'A1')], 'Use the unrounded lengths, because they are almost equal.')
