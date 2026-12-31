import mpmath as mp
import sympy as sp
from ..core import family, need, S, sf3, approx, dots, root
from ..tex import tx, signed, lin

R = sp.Rational
a, b, x, t, u, h, n, c, k = sp.symbols('a b x t u h n c k', positive=True)
ln, sq = sp.log, sp.sqrt
F_ = lambda v: mp.mpf(str(sp.N(v, 30)))


@family('p3.chord_mean', 'Means from chords',
        {'logarithmic': ['SL5.1', 'SL5.6', 'AHL5.13', 'AHL1.15', 'SL5.8'], 'exponential': ['SL5.6', 'AHL5.19', 'SL2.9', 'AHL1.15'],
         'power_functions': ['SL5.3', 'SL5.6', 'AHL1.15', 'SL1.6', 'SL2.8']}, (3,), '3', {'logarithmic': 4, 'exponential': 5, 'power_functions': 4})
def chord_mean(q, r, route):
    what = {'logarithmic': 'the logarithmic mean of two numbers and compare it with other means', 'exponential': 'a mean defined using the exponential function and compare it with the arithmetic mean',
            'power_functions': 'a family of means that arises from power functions'}[route]
    q.stem = (f'<p class="aim"><b>This question asks you to investigate {what}.</b></p>'
              f"<p>Let $f$ be a differentiable function, defined for $x>{S('0')}$, for which $f'$ is one-to-one. Let $a$ and $b$ be real numbers such that ${S('0')}<a<b$.</p><p>The <b>chord mean</b> of $a$ and $b$ with respect to $f$ is the number $m$, where $a<m<b$, such that</p>"
              r"<p class='eq'>$f'(m)=\dfrac{f(b)-f(a)}{b-a}$.</p>".replace("'eq'", '"eq"')
              + '<p>Geometrically, this means that the tangent to the graph of $f$ at $x=m$ is parallel to the chord joining the points where $x=a$ and $x=b$.</p>')
    ln_ = r'\ln '
    if route == 'logarithmic':
        p, w = r.choice([(2, 8), (3, 12), (1, 9), (4, 9), (2, 18), (4, 25), (1, 16), (5, 20)])
        A = q.part(f'<p>Consider $f(x)={q.g("f1", x**2)}$.</p><p>Find the chord mean of ${q.g("p", p)}$ and ${q.g("w", w)}$ with respect to $f$.</p>', 2, sub='i').ans('value', R(p+w, 2))
        A.step(rf"$2m=\frac{{{w*w}-{p*p}}}{{{w}-{p}}}$", '(M1)').step(f'$m={tx(R(p+w, 2))}$', 'A1')
        A.note('Early parts of Paper 3 teach you the definition. Do the numerical case slowly, because later parts repeat it with letters.')
        A = q.part(f'<p>Show that the chord mean of $a$ and $b$ with respect to $f$ is ${q.g("m1", (a+b)/2, chr(92)+"frac{a+b}{2}")}$.</p>', 2, sub='ii').proof()
        A.step(r'$2m=\frac{b^2-a^2}{b-a}=\frac{(b-a)(b+a)}{b-a}$', 'M1A1', ((b**2-a**2)/(b-a), a+b)).step(r'$m=\frac{a+b}{2}$', 'AG')
        j = r.int(1, 5)
        B = q.part(rf'<p>Show that the chord mean of $a$ and $b$ with respect to $g(x)={q.g("f2", j/x, rf"{chr(92)}frac{{{j}}}{{x}}")}$ is ${q.g("m2", sq(a*b), chr(92)+"sqrt{ab}")}$.</p>', 4).proof()
        cf = '' if j == 1 else j
        B.step(rf"$g'(x)=-\frac{{{j}}}{{x^2}}$", 'A1', (sp.diff(j/x, x), -j/x**2)).step(rf'$-\frac{{{j}}}{{m^2}}=\frac{{\frac{{{j}}}{{b}}-\frac{{{j}}}{{a}}}}{{b-a}}$', 'M1')
        B.step(rf'$\frac{{{j}(a-b)}}{{ab(b-a)}}=-\frac{{{j}}}{{ab}}$', 'A1', ((j/b-j/a)/(b-a), -j/(a*b))).step(r'$m^2=ab$, and $m>0$', 'R1').step(r'$m=\sqrt{ab}$', 'AG')
        B.note('State why you take the positive root. That short reason is a mark.')
        L = (b-a)/(ln(b)-ln(a))
        Lt = r'\frac{b-a}{\ln b-\ln a}'
        q._n += 0
        C = q.part(rf'<p>The <b>logarithmic mean</b>, $L(a,\,b)$, is the chord mean of $a$ and $b$ with respect to the function ${q.g("f3", ln(x))}$.</p><p>Show that $L(a,\,b)={q.g("L", L, Lt)}$.</p>', 2, sub='i').proof()
        C.step(r'$\frac{1}{m}=\frac{\ln b-\ln a}{b-a}$', 'M1A1', (1/L, (ln(b)-ln(a))/(b-a))).step(rf'$L(a,\,b)={Lt}$', 'AG')
        p2, w2 = r.choice([(2, 7), (3, 10), (1, 6), (4, 11), (5, 13), (2, 15)])
        Lv = F_(L.subs({a: p2, b: w2}))
        C = q.part(rf'<p>Find $L({q.g("p2", p2)},\,{q.g("w2", w2)})$. By also calculating the geometric mean $\sqrt{{ab}}$ and the arithmetic mean $\frac{{a+b}}{{{S("2")}}}$ of these numbers, suggest an inequality which connects $\sqrt{{ab}}$, $L(a,\,b)$ and $\frac{{a+b}}{{{S("2")}}}$.</p>', 3, sub='ii').ans('value', Lv, sf=True)
        C.step(f'$L={approx(Lv)}$', 'A1').step(rf'$\sqrt{{ab}}={sf3(mp.sqrt(p2*w2))}$ and $\frac{{a+b}}{{2}}={tx(R(p2+w2, 2))}$', 'A1').step(r'suggests $\sqrt{ab}<L(a,\,b)<\frac{a+b}{2}$', 'A1', lambda: mp.sqrt(p2*w2) < Lv < mp.mpf(p2+w2)/2)
        H = u - 1/u - 2*ln(u)
        Ht = r'u-\frac{1}{u}-2\ln u'
        D = q.part(rf"<p>Let $h(u)={q.g('H', H, Ht)}$, for $u\geq {S('1')}$.</p><p>Show that $h'(u)={q.g('Hp', (u-1)**2/u**2, chr(92)+'frac{(u-1)^2}{u^2}')}$.</p>", 2, sub='i').proof()
        D.step(r"$h'(u)=1+\frac{1}{u^2}-\frac{2}{u}$", 'M1A1', (sp.diff(H, u), 1+1/u**2-2/u)).step(r'$=\frac{u^2-2u+1}{u^2}$', '', (1+1/u**2-2/u, (u**2-2*u+1)/u**2)).step(r'$=\frac{(u-1)^2}{u^2}$', 'AG')
        D = q.part(f'<p>Hence show that $h(u)>{S("0")}$ for $u>{S("1")}$.</p>', 3, sub='ii').proof()
        D.step(r"$h'(u)>0$ for $u>1$, so $h$ is increasing", 'R1').step(r'$h(1)=1-1-0=0$', 'A1', (H.subs(u, 1), 0)).step(r'since $h$ is increasing and starts from $h(1)=0$, all later values are greater than zero', 'R1').step('$h(u)>0$ for $u>1$', 'AG')
        D.note('To prove h > 0: show it starts at zero and only increases. You need both facts, stated.')
        E = q.part(rf'<p>Hence, by using the substitution $u=\sqrt{{\frac{{b}}{{a}}}}$, prove that $\sqrt{{ab}}<L(a,\,b)$ for all ${S("0")}<a<b$.</p>', 4).proof()
        E.step(r'$\sqrt{\frac{b}{a}}-\sqrt{\frac{a}{b}}>2\ln\sqrt{\frac{b}{a}}$, where $u>1$ because $b>a$', 'M1').step(r'$2\ln\sqrt{\frac{b}{a}}=\ln b-\ln a$', 'A1', (2*ln(sq(b/a)), ln(b)-ln(a)))
        E.step(r'$\sqrt{\frac{b}{a}}-\sqrt{\frac{a}{b}}=\frac{b-a}{\sqrt{ab}}$', 'A1', (sq(b/a)-sq(a/b), (b-a)/sq(a*b))).step(r'$\ln b-\ln a>0$, so $\frac{b-a}{\ln b-\ln a}>\sqrt{ab}$', 'R1').step(r'$\sqrt{ab}<L(a,\,b)$', 'AG')
        E.note('When you divide an inequality, say that the quantity you divide by is positive. Examiners look for that sentence.')
        G = q.part(rf"<p>Use l'Hôpital's rule to find $\displaystyle\lim_{{b\to a^+}}L(a,\,b)$, where $a$ is a constant. State what this result tells you about the logarithmic mean of two numbers that are almost equal.</p>", 4).ans('expr', a, 'a')
        G.step(r'recognises the indeterminate form $\frac{0}{0}$ as $b\to a^+$', 'R1').step(r'differentiates numerator and denominator with respect to $b$: $\lim_{b\to a^+}\frac{1}{\frac{1}{b}}$', 'M1', (sp.diff(b-a, b)/sp.diff(ln(b)-ln(a), b), b)).step('$=a$', 'A1')
        G.step('the logarithmic mean of two numbers that are almost equal is close to those numbers', 'R1').note('Differentiate with respect to b only. Here a is a constant.')

    elif route == 'exponential':
        m1, m2 = r.nz(-5, 5), r.int(1, 7)
        fq = x**2 + m1*x + m2
        A = q.part(f'<p>Consider $f(x)={q.g("f1", fq)}$.</p><p>Show that the chord mean of $a$ and $b$ with respect to $f$ is ${q.g("m1", (a+b)/2, chr(92)+"frac{a+b}{2}")}$.</p>', 3).proof()
        A.step(f"$f'(m)=2m{signed(m1)}$", 'A1').step(rf'$\frac{{b^2-a^2{signed(m1)[0]}{"" if abs(m1) == 1 else abs(m1)}(b-a)}}{{b-a}}$', 'M1', ((fq.subs(x, b)-fq.subs(x, a))/(b-a), (b**2-a**2+m1*(b-a))/(b-a)))
        A.step(f'$=a+b{signed(m1)}$', 'A1', ((fq.subs(x, b)-fq.subs(x, a))/(b-a), a+b+m1)).step(f'$2m{signed(m1)}=a+b{signed(m1)}$', '').step(r'$m=\frac{a+b}{2}$', 'AG')
        E_ = ln((sp.exp(b)-sp.exp(a))/(b-a))
        Et = r'\ln\left(\frac{\mathrm{e}^b-\mathrm{e}^a}{b-a}\right)'
        B = q.part(rf'<p>Let $E(a,\,b)$ be the chord mean of $a$ and $b$ with respect to the function ${q.g("f2", sp.exp(x))}$.</p><p>Show that $E(a,\,b)={q.g("E", E_, Et)}$.</p>', 2, sub='i').proof()
        B.step(r'$\mathrm{e}^m=\frac{\mathrm{e}^b-\mathrm{e}^a}{b-a}$', 'M1A1', (sp.exp(E_), (sp.exp(b)-sp.exp(a))/(b-a))).step(rf'$E(a,\,b)={Et}$', 'AG')
        p, w = r.int(1, 3), r.int(4, 7)
        Ev = F_(E_.subs({a: p, b: w}))
        s = r.int(2, 5)
        B = q.part(rf'<p>Find $E({q.g("p", p)},\,{q.g("w", w)})$ and $E({q.g("ps", p+s)},\,{q.g("ws", w+s)})$.</p>', 2, sub='ii').ans('value', Ev, sf=True).ans('value', Ev+s, sf=True)
        B.step(f'$E({p},\\,{w})={approx(Ev)}$', 'A1').step(f'$E({p+s},\\,{w+s})={approx(Ev+s)}$', 'A1')
        B.note('Write down both values to several figures. You are about to look for a pattern in them.')
        C = q.part(rf'<p>Suggest an expression for $E(a+k,\,b+k)$ in terms of $E(a,\,b)$ and $k$, where $k>{S("0")}$.</p>', 1, sub='i').proof()
        C.step(r'$E(a+k,\,b+k)=E(a,\,b)+k$', 'A1')
        C.note(f'Adding {s} to both numbers added {s} to the mean. State the general rule, then prove it in the next part.')
        C = q.part('<p>Prove your suggestion.</p>', 3, sub='ii').proof()
        C.step(r'$\frac{\mathrm{e}^{b+k}-\mathrm{e}^{a+k}}{(b+k)-(a+k)}=\mathrm{e}^k\,\frac{\mathrm{e}^b-\mathrm{e}^a}{b-a}$', 'M1A1', ((sp.exp(b+k)-sp.exp(a+k))/(b-a), sp.exp(k)*(sp.exp(b)-sp.exp(a))/(b-a)))
        C.step(r'$\ln\left(\mathrm{e}^k\,\frac{\mathrm{e}^b-\mathrm{e}^a}{b-a}\right)=k+\ln\left(\frac{\mathrm{e}^b-\mathrm{e}^a}{b-a}\right)$, so $E(a+k,\,b+k)=E(a,\,b)+k$', 'A1')
        C.note('For a shift, substitute, factor out the shift, and use a law of logarithms.')
        d = ln((sp.exp(h/2)-sp.exp(-h/2))/h)
        dt = r'\ln\left(\frac{\mathrm{e}^{\frac{h}{2}}-\mathrm{e}^{-\frac{h}{2}}}{h}\right)'
        D = q.part(rf'<p>Let $b=a+h$, where $h>{S("0")}$. Let $d=E(a,\,b)-\frac{{a+b}}{{{S("2")}}}$.</p><p>Show that $d$ depends only on $h$, and is given by $d(h)={q.g("d", d, dt)}$.</p>', 3).proof()
        D.step(r'$d=\ln\left(\frac{\mathrm{e}^{a+h}-\mathrm{e}^a}{h}\right)-\left(a+\frac{h}{2}\right)$', 'M1', (E_.subs(b, a+h)-(2*a+h)/2, ln((sp.exp(a+h)-sp.exp(a))/h)-a-h/2))
        D.step(r'$=\ln\left(\frac{\mathrm{e}^h-1}{h}\right)-\frac{h}{2}$', 'A1', (ln((sp.exp(a+h)-sp.exp(a))/h)-a-h/2, ln((sp.exp(h)-1)/h)-h/2)).step(r'$=\ln\left(\frac{\mathrm{e}^h-1}{h}\right)+\ln\mathrm{e}^{-\frac{h}{2}}$', 'A1', (ln((sp.exp(h)-1)/h)-h/2, d)).step(f'$d(h)={dt}$', 'AG')
        G = q.part(rf'<p>Use the Maclaurin series for $\mathrm{{e}}^x$ to show that $\dfrac{{\mathrm{{e}}^{{\frac{{h}}{{{S("2")}}}}}-\mathrm{{e}}^{{-\frac{{h}}{{{S("2")}}}}}}}{{h}}={q.g("ser", 1+h**2/24+h**4/1920, "1+"+chr(92)+"frac{h^2}{24}+"+chr(92)+"frac{h^4}{1920}")}+\ldots$</p>', 4, sub='i').proof()
        G.step(r'$\mathrm{e}^{\frac{h}{2}}=1+\frac{h}{2}+\frac{h^2}{8}+\frac{h^3}{48}+\frac{h^4}{384}+\frac{h^5}{3840}+\ldots$', 'M1A1', (sp.Rational(1, 2)**5/120, R(1, 3840)), (sp.Rational(1, 2)**3/6, R(1, 48)))
        G.step(r'$\mathrm{e}^{\frac{h}{2}}-\mathrm{e}^{-\frac{h}{2}}=2\left(\frac{h}{2}+\frac{h^3}{48}+\frac{h^5}{3840}+\ldots\right)$', 'A1').step(r'divides each term by $h$', 'A1', (2*R(1, 48), R(1, 24)), (2*R(1, 3840), R(1, 1920))).step('given result', 'AG')
        G.note('Even powers cancel when you subtract the series with −x. Write enough terms to show the pattern.')
        G = q.part(rf'<p>Hence deduce that $E(a,\,b)>\frac{{a+b}}{{{S("2")}}}$ for all ${S("0")}<a<b$.</p>', 3, sub='ii').proof()
        G.step('every term after the 1 is positive for $h>0$, so the series is greater than 1', 'R1').step(r'$d(h)=\ln(\text{a number greater than }1)>0$', 'M1A1', lambda: F_(d.subs(h, 1)) > 0 and F_(d.subs(h, R(1, 100))) > 0).step(r'$E(a,\,b)>\frac{a+b}{2}$', 'AG')
        dl = r.choice([R(1, 10), R(3, 20), R(1, 5), R(1, 4), R(3, 10)])
        dls = str(float(dl))
        he, hx = mp.sqrt(24*F_(dl)), root(lambda s_: mp.log((mp.exp(s_/2) - mp.exp(-s_/2))/s_) - F_(dl), 1, 4)
        K = q.part(rf'<p>For small values of $x$, $\ln({S("1")}+x)\approx x$. Use this, and the result from part (e)(i), to write down an approximation for $d(h)$ in the form $\dfrac{{h^{S("2")}}}{{N}}$, where $N\in\mathbb{{Z}}^+$, when $h$ is small.</p>', 1, sub='i').ans('expr', h**2/24, r'\frac{h^2}{24}')
        K.step(r'$d(h)\approx\frac{h^2}{24}$', 'A1')
        K = q.part(rf'<p>Hence estimate the value of $h$ for which $E(a,\,b)$ is ${q.g("dl", dls)}$ greater than the arithmetic mean of $a$ and $b$.</p>', 2, sub='ii').ans('value', he, sf=True)
        K.step(rf'$\frac{{h^2}}{{24}}={dls}$', '(M1)', (he**2/24, F_(dl))).step(f'$h={approx(he)}$', 'A1')
        K = q.part('<p>Use the expression for $d(h)$ in part (d) to find, correct to three significant figures, the value of $h$ for which $E(a,\\,b)$ is $' + f'{S(dls)}' + '$ greater than the arithmetic mean of $a$ and $b$.</p>', 2, sub='iii').ans('value', hx, sf=True)
        K.step(f'attempt to solve ${dt}={dls}$', '(M1)', (F_(d.subs(h, sp.Float(str(hx), 30))), F_(dl))).step(f'$h={approx(hx)}$', 'A1')
        K.slip(he, 'That is the estimate from part (f)(ii). Here you need to solve the exact equation.')
        K.note('The estimate is slightly too large, because the terms left out of the series are positive.', 'Grapher: plot d(x) and the constant, then Calculate → Intersection.')

    else:
        p, w = r.choice([(1, 7), (2, 5), (1, 4), (3, 8), (2, 9), (4, 10), (1, 10), (3, 6)])
        gen = lambda e: ((b**e-a**e)/(e*(b-a)))**(1/(e-1))
        A = q.part(rf'<p>For $n\in\mathbb{{R}}$, $n\neq {S("0")}$, $n\neq {S("1")}$, let $M_n(a,\,b)$ be the chord mean of $a$ and $b$ with respect to $f(x)=x^n$.</p><p>Show that $M_{S("2")}(a,\,b)={q.g("m1", (a+b)/2, chr(92)+"frac{a+b}{2}")}$.</p>', 2).proof()
        A.step(r'$2m=\frac{b^2-a^2}{b-a}=\frac{(b-a)(b+a)}{b-a}$', 'M1A1', ((b**2-a**2)/(b-a), a+b)).step(r'$m=\frac{a+b}{2}$', 'AG')
        m3 = sq((a**2+a*b+b**2)/3)
        B = q.part(rf'<p>Show that $M_{S("3")}(a,\,b)={q.g("m3", m3, chr(92)+"sqrt{"+chr(92)+"frac{a^2+ab+b^2}{3}}")}$.</p>', 3, sub='i').proof()
        B.step(r'$3m^2=\frac{b^3-a^3}{b-a}$', 'M1').step(r'$b^3-a^3=(b-a)\left(b^2+ab+a^2\right)$', 'A1', (sp.expand((b-a)*(b**2+a*b+a**2)), b**3-a**3)).step(r'$m^2=\frac{a^2+ab+b^2}{3}$, and $m>0$', 'A1').step('given result', 'AG')
        v3 = F_(m3.subs({a: p, b: w}))
        B = q.part(rf'<p>Find $M_{S("3")}({q.g("p", p)},\,{q.g("w", w)})$.</p>', 1, sub='ii').ans('value', v3, sf=True)
        B.step(f'${approx(v3)}$', 'A1')
        C = q.part(rf'<p>By considering $\left(M_{S("3")}(a,\,b)\right)^{S("2")}-\left(M_{S("2")}(a,\,b)\right)^{S("2")}$, prove that $M_{S("3")}(a,\,b)>M_{S("2")}(a,\,b)$ for all ${S("0")}<a<b$.</p>', 4).proof()
        C.step(r'$\frac{a^2+ab+b^2}{3}-\frac{a^2+2ab+b^2}{4}$', 'M1').step(r'$=\frac{a^2-2ab+b^2}{12}=\frac{(b-a)^2}{12}$', 'A1', ((a**2+a*b+b**2)/3-(a+b)**2/4, (b-a)**2/12))
        C.step(r'this is positive because $a\neq b$', 'R1').step('both means are positive, so the inequality between the squares gives the same inequality between the means', 'R1').step('given result', 'AG')
        C.note('Comparing squares only works for positive numbers. Say so, because it is one of the reasoning marks.')
        mh = ((sq(a)+sq(b))/2)**2
        D = q.part(rf'<p>Show that $M_{{\frac{{{S("1")}}}{{{S("2")}}}}}(a,\,b)={q.g("mh", mh, chr(92)+"left("+chr(92)+"frac{"+chr(92)+"sqrt{a}+"+chr(92)+"sqrt{b}}{2}"+chr(92)+"right)^2")}$.</p>', 4, sub='i').proof()
        D.step(r'$\frac{1}{2\sqrt{m}}=\frac{\sqrt{b}-\sqrt{a}}{b-a}$', 'M1A1').step(r'$b-a=\left(\sqrt{b}-\sqrt{a}\right)\left(\sqrt{b}+\sqrt{a}\right)$', 'M1', (sp.expand((sq(b)-sq(a))*(sq(b)+sq(a))), b-a)).step(r'$\sqrt{m}=\frac{\sqrt{a}+\sqrt{b}}{2}$', 'A1', ((b-a)/(2*(sq(b)-sq(a))), (sq(a)+sq(b))/2)).step('given result', 'AG')
        D.note('Treat b − a as a difference of two squares in √a and √b.')
        D = q.part(rf'<p>Find an expression for $M_{{-{S("1")}}}(a,\,b)$, giving your answer in its simplest form.</p>', 3, sub='ii').ans('expr', sq(a*b), r'\sqrt{ab}')
        D.step(r'$-\frac{1}{m^2}=\frac{\frac{1}{b}-\frac{1}{a}}{b-a}$', 'M1').step(r'$=-\frac{1}{ab}$', 'A1', ((1/b-1/a)/(b-a), -1/(a*b))).step(r'$m=\sqrt{ab}$', 'A1')
        D.slip(a*b, 'You stopped at m². Take the positive square root.')
        j = r.int(2, 5)
        E = q.part(rf'<p>Show that $M_n(ka,\,kb)=k\,M_n(a,\,b)$, where $k>{S("0")}$.</p>', 4).proof()
        E.step(r'$n\,m^{n-1}=\frac{k^nb^n-k^na^n}{kb-ka}$', 'M1').step(r'$=k^{n-1}\,\frac{b^n-a^n}{b-a}$', 'A1', ((k**5*b**5-k**5*a**5)/(k*b-k*a), k**4*(b**5-a**5)/(b-a)))
        E.step(r'$=k^{n-1}\,n\left(M_n(a,\,b)\right)^{n-1}$, so $m^{n-1}=\left(k\,M_n(a,\,b)\right)^{n-1}$', 'A1').step(r"since $m>0$ and $f'$ is one-to-one, $m=k\,M_n(a,\,b)$", 'R1').step('given result', 'AG')
        N5 = r.choice([4, 5, 6])
        v5 = F_(gen(sp.Integer(N5)).subs({a: p, b: w}))
        vals = [mp.sqrt(p*w), F_(mh.subs({a: p, b: w})), mp.mpf(p+w)/2, v3, v5]
        need(all(vals[i] < vals[i+1] for i in range(4)) and v5 < w)
        G = q.part(rf'<p>Find $M_{{-{S("1")}}}({S(p)},\,{S(w)})$, $M_{S("2")}({S(p)},\,{S(w)})$ and $M_{q.g("N", N5)}({S(p)},\,{S(w)})$.</p>', 3, sub='i')
        G.ans('value', vals[0], sf=True).ans('value', R(p+w, 2)).ans('value', v5, sf=True)
        G.step(rf'$M_{{-1}}={approx(vals[0])}$ and $M_2={tx(R(p+w, 2))}$', 'A1')
        G.step(rf'${N5}m^{N5-1}=\frac{{{w}^{N5}-{p}^{N5}}}{{{w}-{p}}}$', '(M1)', (N5*v5**(N5-1), (mp.mpf(w)**N5-mp.mpf(p)**N5)/(w-p))).step(f'$M_{N5}={approx(v5)}$', 'A1')
        G = q.part(rf'<p>Use your answers to parts (b)(ii) and (f)(i) to suggest how $M_n(a,\,b)$ changes as $n$ increases.</p>', 1, sub='ii').proof()
        G.step(rf'${sf3(vals[0])}<{tx(R(p+w, 2))}<{sf3(vals[3])}<{sf3(vals[4])}$, so $M_n(a,\,b)$ increases as $n$ increases', 'A1', lambda: vals[0] < vals[2] < vals[3] < vals[4])
        G.note('A conjecture needs evidence: list the values in order of n, then state the pattern in one clear sentence.')
        H = q.part(rf'<p>$M_{S("1")}(a,\,b)$ is not defined, since the derivative of $x$ is constant. Consider instead the function $g(x)={q.g("gx", x*ln(x), "x"+chr(92)+"ln x")}$.</p><p>Find the chord mean of ${S(p)}$ and ${S(w)}$ with respect to $g$.</p>', 3, sub='i').ans('value', mp.exp((w*mp.log(w)-p*mp.log(p))/(w-p)-1), sf=True)
        vI = H.answers[0].value
        need(vals[1] < vI < vals[2])
        H.step(r"$g'(x)=\ln x+1$", 'A1', (sp.diff(x*ln(x), x), ln(x)+1)).step(rf'$\ln m+1=\frac{{{w}\ln {w}-{p}\ln {p}}}{{{w-p}}}$', '(M1)', (mp.log(vI)+1, (w*mp.log(w)-p*mp.log(p))/(w-p))).step(f'$m={approx(vI)}$', 'A1')
        H.slip(mp.exp((w*mp.log(w)-p*mp.log(p))/(w-p)), 'You missed the +1 in the derivative of x ln x.')
        H = q.part(rf'<p>By referring to your answer to part (f)(ii), state with a reason whether your answer to part (g)(i) would be a suitable value for $M_{S("1")}({S(p)},\,{S(w)})$.</p>', 1, sub='ii').proof()
        H.step(rf'it is suitable, because ${sf3(vals[0])}<{sf3(vI)}<{tx(R(p+w, 2))}$, so it lies between $M_{{-1}}$ and $M_2$ and fits the pattern in part (f)(ii)', 'R1', lambda: vals[0] < vI < vals[2])
        H.note('The value of M fills the gap at n = 1. Linking a late answer back to the pattern is what the last marks of Paper 3 ask for.')
