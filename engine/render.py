import re
from .core import TAG, html_safe, band_text

INFO = {1: ('Paper 1', '2 hours', 'No calculator', 110), 2: ('Paper 2', '2 hours', 'Graphic display calculator required', 110),
        3: ('Paper 3', '1 hour 15 minutes', 'Graphic display calculator required', 55)}


def untag(s):
    while '⟦' in s:
        s, n = TAG.subn(r'\2', s)
        if not n:
            break
    return s


def _math(m):
    t = m.group()[1:-1].replace(r'\left(', r'\mathopen{}\left(')
    b1 = r'\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}'
    t = re.sub(rf'\\int_(?:{b1}|\w)(?:\^{b1})?', lambda i: i.group().replace(r'\frac', r'\tfrac'), t)
    k = re.fullmatch(r'(\d+(?:\.\d+)?)(?:\\text\{ ([a-z ]+)\})?', t)
    if k:
        return k[1] + ('&nbsp;' + k[2] if k[2] else '')
    big = re.search(r'\\(frac|int|sum|lim|prod)(?![a-z])', t)
    return f'${chr(92)}displaystyle {t}$' if big and 'displaystyle' not in t else f'${t}$'


def clean(s, points=''):
    s = untag(s)
    if points:
        pt = re.compile(rf"(?<![A-Za-z\\_])(?<!\\sin )(?<!rm{{)(?<!bb{{)([{points}]+)(?![A-Za-z]|\([a-z]\)|\\left\([a-z]\\right\))")
        s = re.sub(r'\$[^$]*\$', lambda m: pt.sub(r'\\mathrm{\1}', m.group()), s)
    s = re.sub(r'\$[^$]*\$', _math, html_safe(s))
    s = re.sub(r'(\$[^$]*\$)((?:-[a-z]+|(?: |&nbsp;)(?:m|cm|km|mm|kg|g|s|ml|°C)(?![\w-]))?[.,;:?!]*)', lambda m: f'<span class="nb">{m[0]}</span>' if m[2] else m[0], s)
    return ''.join(x if x[:1] in '$<' else x.replace("'", '’') for x in re.split(r'(\$[^$]*\$|<[^>]*>)', s) if x)


def label(p, prev):
    m = re.fullmatch(r'([a-k])(?:\((\w+)\))?', p.label)
    a, sub = m.groups()
    show = not (sub and prev and prev.startswith(a + '('))
    return (f'({a})' if show else ''), (f'({sub})' if sub else '')


def fig(text, svg):
    return text.replace('{FIG}', f'<div class="center">{svg}</div>')


def question(q, n, lines=False, new_page=False):
    single = len(q.parts) == 1
    out = [f'<div class="qhead" data-keep="1"{" data-new=1" if new_page else ""}><b>{n}.</b><span>[Maximum mark: {q.marks}]</span></div>']
    if q.stem:
        out.append(f'<div class="stem" data-keep="1">{fig(clean(q.stem, q.points), q.figure)}</div>')
    prev = None
    for p in q.parts:
        t = fig(clean(p.text, q.points), p.figure)
        if single:
            out.append(f'<div class="stem" data-part="{p.label}">{t}</div>')
            break
        a, s = label(p, prev)
        prev = p.label
        paras = re.findall(r'<p.*?</p>|<div.*?</div>\s*(?=<p|$)', t, re.S)
        intro, body = (paras[:-1], paras[-1]) if len(paras) > 1 and '<svg' not in t else ([], t)
        if '<svg' in t:
            cut = t.rindex('<p>')
            intro, body = [t[:cut]], t[cut:]
        if intro:
            out.append(f'<div class="stem" data-keep="1">{"".join(intro)}</div>')
        out.append(f'<div class="part{" sub" if s else ""}" data-part="{p.label}"><span class="pl">{a}</span>' + (f'<span class="ps">{s}</span>' if s else '')
                   + f'<div class="pt">{body}</div><span class="pm">[{p.marks}]</span></div>')
    if lines:
        out.append('<div class="lines" data-fill="1"></div>')
    return [b.replace('<div ', f'<div data-q="{n}" ', 1) for b in out]


def markscheme(q, n):
    out = [f'<div class="qhead ms" data-keep="1"><b>{n}.</b></div>']
    single, prev = len(q.parts) == 1, None
    for p in q.parts:
        a, s = ('', '') if single else label(p, prev)
        prev = p.label
        lab = f'<span class="pl">{a}</span><span class="ps">{s}</span>'
        multi = len(p.methods) > 1
        for i, (name, steps) in enumerate(p.methods):
            if multi:
                out.append(f'<div class="row" data-keep="1">{lab if i == 0 else "<span class=pl></span><span class=ps></span>"}<div class="tx"><b>METHOD {i+1}</b>{" (" + name + ")" if name else ""}</div><span class="mk"></span></div>')
            for j, st in enumerate(steps):
                first = lab if (j == 0 and not multi) else '<span class="pl"></span><span class="ps"></span>'
                t = clean(st.text, q.points)
                if '{FIG}' in t:
                    t = t.replace('{FIG}', f'<div class="center">{p.figure}</div>')
                mk = re.sub(r'(?<=[\d)])(?=[MAR(])', ' ', st.marks)
                fg = ' fig' if '<svg' in t else ''
                out.append(f'<div class="row{fg}"{" data-keep=1" if j == 0 or j >= len(steps)-2 else ""}>{first}<div class="tx">{t}</div><span class="mk">{mk}</span></div>')
        for a_ in p.answers:
            if band_text(a_):
                out.append(f'<div class="row" data-keep="1"><span class="pl"></span><span class="ps"></span><div class="tx"><i>Accept {band_text(a_).replace(chr(92) + ",", "&nbsp;").replace("-", "−")} from the use of an earlier answer rounded to three significant figures.</i></div><span class="mk"></span></div>')
        if not single:
            out.append(f'<div class="tot"{" data-keep=1" if p is q.parts[-1] else ""}>[{p.marks} mark{"s" if p.marks > 1 else ""}]</div>')
    out.append(f'<div class="tot big">Total [{q.marks} marks]</div>')
    return out


def cover(title, sub, facts, notes):
    li = ''.join(f'<li>{x}</li>' for x in notes)
    fx = ''.join(f'<div>{x}</div>' for x in facts)
    return (f'<div class="cover" data-page="1"><div class="kick">Mathematics: analysis and approaches</div><div class="lev">Higher level</div>'
            f'<h1>{title}</h1><div class="subt">{sub}</div><div class="facts">{fx}</div><h2>Instructions</h2><ul>{li}</ul>'
            '<div class="disc">Original practice material generated by HL Papers. Not produced, endorsed or checked by the International Baccalaureate.</div></div>')


MS_NOTES = ['<b>M</b> marks are for a correct method. They can be given even if the arithmetic is wrong.',
            '<b>A</b> marks are for accuracy. An <b>A</b> mark normally depends on the <b>M</b> mark before it.',
            '<b>R</b> marks are for clear reasoning.', '<b>AG</b> means the answer is given in the question, so it earns no marks.',
            'Marks in brackets, such as <b>(M1)</b>, can be implied by correct later work.',
            'Follow through: if an earlier answer is wrong but is used correctly later, later marks can still be given.',
            'Calculator answers are accepted if exact or correct to three significant figures.']
