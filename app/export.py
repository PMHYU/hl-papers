import os
from .host.webview import App, Window

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))


class Printer:

    def __init__(self, app):
        self.app, self.jobs, self.busy, self.ready = app, [], None, False
        self.win = Window(app, 'HL Papers print', os.path.join(ROOT, 'app', 'ui'), 'print.html', self._msg, (900, 1200), visible=False)

    def add(self, blocks, running, path, done):
        self.jobs.append((blocks, running, path, done))
        self._next()

    def _next(self):
        if self.ready and not self.busy and self.jobs:
            self.busy = self.jobs.pop(0)
            self.win.post({'id': 1, 'blocks': self.busy[0], 'running': self.busy[1]})

    def _msg(self, m):
        if 'ready' in m:
            self.ready = True
            return self._next()
        blocks, running, path, done = self.busy

        def printed(ok):
            self.busy = None
            done(ok and not m.get('error'), m)
            self.app.on_ui(self._next)
        if m.get('error'):
            return printed(False)
        self.win.pdf(path, printed)


def export_now(jobs, data_dir):
    app, out = App('HLPapers.Print', os.path.join(ROOT, 'vendor', 'webview2', 'WebView2Loader.dll'), data_dir), []

    def go():
        pr = Printer(app)
        app.main = pr.win

        def fin(path):
            def f(ok, m):
                out.append((path, ok, m))
                if len(out) == len(jobs):
                    app.on_ui(pr.win.close)
            return f
        for blocks, running, path in jobs:
            pr.add(blocks, running, path, fin(path))
    app.start(go)
    app.run()
    return out
