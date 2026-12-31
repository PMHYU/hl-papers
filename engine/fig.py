import math

INK = '#111'


def _t(x, y, s, anchor='middle', it=True, size=15, halo=False):
    s = s.replace('-', '−')
    st = 'italic' if it else 'normal'
    return (f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-family="Times New Roman,serif" '
            f'font-size="{size}" font-style="{st}" fill="{INK}"' + (' paint-order="stroke" stroke="#fff" stroke-width="4" stroke-linejoin="round"' if halo else '') + f'>{s}</text>')


class Axes:
    def __init__(self, x0, x1, y0, y1, w=360, h=260, xl='x', yl='y', equal=False):
        self.x0, self.x1, self.y0, self.y1, self.w, self.h, self.o = x0, x1, y0, y1, w, h, []
        self.m = 22
        self.xl, self.yl = xl, yl
        self.under = []

    def X(self, x):
        return self.m + (x - self.x0) / (self.x1 - self.x0) * (self.w - 2 * self.m)

    def Y(self, y):
        return self.h - self.m - (y - self.y0) / (self.y1 - self.y0) * (self.h - 2 * self.m)

    def _runs(self, f, a, b, n=500):
        run, out = [], []
        pad = (self.y1 - self.y0) * .02
        for i in range(n + 1):
            x = a + (b - a) * i / n
            try:
                y = float(f(x))
                ok = self.y0 - pad <= y <= self.y1 + pad
            except (ValueError, ZeroDivisionError, OverflowError, TypeError):
                ok = False
            if ok:
                run.append((self.X(x), self.Y(y)))
            elif run:
                out.append(run)
                run = []
        return out + ([run] if run else [])

    def plot(self, f, a=None, b=None, dash=False, width=1.6):
        for run in self._runs(f, self.x0 if a is None else a, self.x1 if b is None else b):
            if len(run) > 1:
                d = 'M' + 'L'.join(f'{x:.1f} {y:.1f}' for x, y in run)
                self.o.append(f'<path d="{d}" fill="none" stroke="{INK}" stroke-width="{width}"'
                              + (' stroke-dasharray="5 4"' if dash else '') + '/>')
        return self

    def shade(self, f, a, b, g=lambda x: 0, n=120):
        pts = [(a + (b - a) * i / n) for i in range(n + 1)]
        d = [(self.X(x), self.Y(f(x))) for x in pts] + [(self.X(x), self.Y(g(x))) for x in reversed(pts)]
        self.under.append('<path d="M' + 'L'.join(f'{x:.1f} {y:.1f}' for x, y in d) + 'Z" fill="#cfcfcf"/>')
        return self

    def line(self, x0, y0, x1, y1, dash=True):
        self.o.append(f'<line x1="{self.X(x0):.1f}" y1="{self.Y(y0):.1f}" x2="{self.X(x1):.1f}" y2="{self.Y(y1):.1f}" '
                      f'stroke="{INK}" stroke-width="1"' + (' stroke-dasharray="5 4"' if dash else '') + '/>')
        return self

    def vline(self, x, label=None):
        self.line(x, self.y0, x, self.y1)
        if label:
            self.o.append(_t(self.X(x), self.Y(self.y0) + 15, label, size=13, halo=True))
        return self

    def hline(self, y, label=None):
        self.line(self.x0, y, self.x1, y)
        if label:
            self.o.append(_t(self.X(self.x1), self.Y(y) - 5, label, 'end', size=13))
        return self

    def dot(self, x, y, label=None, dx=6, dy=-7, anchor='start', it=False):
        self.o.append(f'<circle cx="{self.X(x):.1f}" cy="{self.Y(y):.1f}" r="2.6" fill="{INK}"/>')
        if label:
            self.o.append(_t(self.X(x) + dx, self.Y(y) + dy, label, anchor, it, 13, True))
        return self

    def label(self, x, y, s, dx=0, dy=0, anchor='middle', it=True):
        self.o.append(_t(self.X(x) + dx, self.Y(y) + dy, s, anchor, it, 14))
        return self

    def xtick(self, x, s, dx=0):
        X, Y = self.X(x), self.Y(min(max(0, self.y0), self.y1))
        self.o.append(f'<line x1="{X:.1f}" y1="{Y-3:.1f}" x2="{X:.1f}" y2="{Y+3:.1f}" stroke="{INK}"/>' + _t(X + dx, Y + 17, s, it=False, size=13))
        return self

    def ytick(self, y, s):
        X, Y = self.X(min(max(0, self.x0), self.x1)), self.Y(y)
        self.o.append(f'<line x1="{X-3:.1f}" y1="{Y:.1f}" x2="{X+3:.1f}" y2="{Y:.1f}" stroke="{INK}"/>' + _t(X - 7, Y + 4, s, 'end', False, 13))
        return self

    def svg(self):
        ax = ''
        yy, xx = self.Y(min(max(0, self.y0), self.y1)), self.X(min(max(0, self.x0), self.x1))
        arrow = lambda x, y, a: f'<path d="M0 0L-8 -3.2L-8 3.2Z" fill="{INK}" transform="translate({x:.1f} {y:.1f}) rotate({a})"/>'
        L, R, T, B = self.m - 8, self.w - self.m + 10, self.m - 10, self.h - self.m + 8
        if self.y0 <= 0 <= self.y1:
            ax += f'<line x1="{L}" y1="{yy:.1f}" x2="{R-4}" y2="{yy:.1f}" stroke="{INK}"/>' + arrow(R, yy, 0) + _t(R + 4, yy + 5, self.xl, 'start')
        if self.x0 <= 0 <= self.x1:
            ax += f'<line x1="{xx:.1f}" y1="{B}" x2="{xx:.1f}" y2="{T+4}" stroke="{INK}"/>' + arrow(xx, T, -90) + _t(xx, T - 5, self.yl)
            if self.y0 <= 0 <= self.y1 and self.x0 < 0:
                ax += _t(xx - 5, yy + 15, 'O', 'end', size=13)
        return (f'<svg class="fig" viewBox="-6 -8 {self.w+24} {self.h+20}" width="{self.w+24}">' + ''.join(self.under) + ax + ''.join(self.o) + '</svg>')


class Plane:

    def __init__(self, w=300, h=230, note=True):
        self.w, self.h, self.pts, self.cmd, self.note = w, h, [], [], note

    def _see(self, *ps):
        self.pts += ps

    def seg(self, a, b, dash=False):
        self._see(a, b)
        self.cmd.append(('seg', a, b, dash))
        return self

    def circle(self, c, r):
        self._see((c[0] - r, c[1] - r), (c[0] + r, c[1] + r))
        self.cmd.append(('circ', c, r))
        return self

    def arc(self, c, r, a0, a1, width=1.6):
        self._see(*[(c[0] + r * math.cos(a0 + (a1 - a0) * i / 12), c[1] + r * math.sin(a0 + (a1 - a0) * i / 12)) for i in range(13)])
        self.cmd.append(('arc', c, r, a0, a1, width, None))
        return self

    def region(self, c, r, a0, a1):
        self.cmd.insert(0, ('arc', c, r, a0, a1, 0, '#cfcfcf'))
        return self

    def angle(self, v, p, q, label='', px=20, lab=1.75):
        self.cmd.append(('ang', v, p, q, label, px, lab))
        return self

    def dot(self, p):
        self._see(p)
        self.cmd.append(('dot', p))
        return self

    def text(self, p, s, dx=0, dy=0, it=False):
        self.cmd.append(('txt', p, s, dx, dy, it))
        return self

    def mid(self, a, b, s, off=13):
        self.cmd.append(('mid', a, b, s, off))
        return self

    def svg(self):
        xs, ys, m = [p[0] for p in self.pts], [p[1] for p in self.pts], 28
        k = min((self.w - 2 * m) / (max(xs) - min(xs) or 1), (self.h - 2 * m) / (max(ys) - min(ys) or 1))
        W, H = (max(xs) - min(xs)) * k + 2 * m, (max(ys) - min(ys)) * k + 2 * m
        X = lambda p: m + (p[0] - min(xs)) * k
        Y = lambda p: H - m - (p[1] - min(ys)) * k
        cx, cy, o = W / 2, H / 2, []
        for c in self.cmd:
            if c[0] == 'seg':
                o.append(f'<line x1="{X(c[1]):.1f}" y1="{Y(c[1]):.1f}" x2="{X(c[2]):.1f}" y2="{Y(c[2]):.1f}" stroke="{INK}" stroke-width="1.5"'
                         + (' stroke-dasharray="5 4"' if c[3] else '') + '/>')
            elif c[0] == 'circ':
                o.append(f'<circle cx="{X(c[1]):.1f}" cy="{Y(c[1]):.1f}" r="{c[2]*k:.1f}" fill="none" stroke="{INK}" stroke-width="1.5"/>')
            elif c[0] == 'arc':
                _, v, r, a0, a1, wd, fill = c
                p = (v[0] + r * math.cos(a0), v[1] + r * math.sin(a0))
                q = (v[0] + r * math.cos(a1), v[1] + r * math.sin(a1))
                big = int(abs(a1 - a0) > math.pi)
                o.append(f'<path d="M{X(p):.1f} {Y(p):.1f}A{r*k:.1f} {r*k:.1f} 0 {big} 0 {X(q):.1f} {Y(q):.1f}{"Z" if fill else ""}" '
                         f'fill="{fill or "none"}" stroke="{INK if wd else "none"}" stroke-width="{wd}"/>')
            elif c[0] == 'ang':
                _, v, p, q, lab, px, f = c
                a, b = math.atan2(p[1] - v[1], p[0] - v[0]), math.atan2(q[1] - v[1], q[0] - v[0])
                if (b - a) % (2 * math.pi) > math.pi:
                    a, b = b, a
                b = a + (b - a) % (2 * math.pi)
                x, y = X(v), Y(v)
                o.append(f'<path d="M{x+px*math.cos(a):.1f} {y-px*math.sin(a):.1f}A{px} {px} 0 0 0 {x+px*math.cos(b):.1f} {y-px*math.sin(b):.1f}" fill="none" stroke="{INK}"/>')
                if lab:
                    md = (a + b) / 2
                    o.append(_t(x + px * f * math.cos(md), y - px * f * math.sin(md) + 5, lab, size=14, it=lab in 'θαβφ'))
            elif c[0] == 'dot':
                o.append(f'<circle cx="{X(c[1]):.1f}" cy="{Y(c[1]):.1f}" r="2.6" fill="{INK}"/>')
            elif c[0] == 'txt':
                o.append(_t(X(c[1]) + c[3], Y(c[1]) + c[4] + 5, c[2], it=c[5]))
            elif c[0] == 'mid':
                x, y = (X(c[1]) + X(c[2])) / 2, (Y(c[1]) + Y(c[2])) / 2
                dx, dy = X(c[2]) - X(c[1]), Y(c[2]) - Y(c[1])
                n = math.hypot(dx, dy)
                nx, ny = -dy / n, dx / n
                if nx * (x - cx) + ny * (y - cy) < 0:
                    nx, ny = -nx, -ny
                off = c[4] + abs(nx) * 3.2 * len(c[3])
                o.append(_t(x + nx * off, y + ny * off + 5, c[3], it=len(c[3]) == 1 and c[3].isalpha(), size=14))
        cap = '<div class="nts">diagram not to scale</div>' if self.note else ''
        return f'<div class="figwrap"><svg class="fig" viewBox="0 0 {W:.0f} {H:.0f}" width="{W:.0f}">' + ''.join(o) + f'</svg>{cap}</div>'
