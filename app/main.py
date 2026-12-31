import ctypes as C, json, os, queue, sys, threading, traceback, uuid
from ctypes import wintypes as W

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path[:0] = [p for p in (ROOT, os.path.join(ROOT, 'vendor', 'site')) if p not in sys.path]
from app.export import Printer
from app.host.webview import App, Window, user32

NAME = 'HL Papers'
METHODS = {'exam_new', 'exam_make', 'exam_go', 'exam_tick', 'exam_write', 'exam_pause', 'exam_end', 'exam_view', 'home', 'count', 'start', 'open', 'prefetch', 'preview', 'save', 'check', 'mark', 'summary', 'report', 'hidden', 'unhide',
           'weak', 'start_weak', 'start_checkup', 'progress', 'set_ia', 'proof'}


def known_folder(guid):
    out = C.c_wchar_p()
    C.windll.shell32.SHGetKnownFolderPath(uuid.UUID(guid).bytes_le, 0, None, C.byref(out))
    path = out.value
    C.windll.ole32.CoTaskMemFree(out)
    return path


def data_folder():
    if os.environ.get('HLP_DATA'):
        return os.environ['HLP_DATA']
    if os.path.exists(os.path.join(ROOT, 'installed')):
        return os.path.join(known_folder('F1B32785-6FBA-4FCF-9D55-7B8E7F157091'), NAME)
    return os.path.join(ROOT, 'userdata')


def pdf_folder():
    return os.environ.get('HLP_PDF') or os.path.join(known_folder('FDD39AD0-238F-46AF-ADB4-6C85480369C7'), NAME)


class Main:
    def __init__(self, folder):
        self.folder, self.jobs = folder, queue.Queue()
        self.app = App('HLPapers.App', os.path.join(ROOT, 'vendor', 'webview2', 'WebView2Loader.dll'), os.path.join(folder, 'window'), os.path.join(ROOT, 'app', 'icon.ico'))
        self.printer = None

    def run(self):
        threading.Thread(target=self.work, daemon=True).start()
        self.app.start(self.open)
        self.app.run()
        self.jobs.put(None)
        self.thread_done.wait(5)

    thread_done = threading.Event()

    def open(self):
        self.win = Window(self.app, NAME, os.path.join(ROOT, 'app', 'ui'), 'index.html', self.jobs.put, (1240, 900), min_size=(760, 560), dev=bool(os.environ.get('HLP_DEV')), on_close=self.closing)

    leaving = False

    def closing(self):
        if self.leaving or not self.win.view:
            return True
        self.leaving = True
        self.win.post({'closing': 1})
        threading.Timer(1.5, lambda: self.app.on_ui(self.win.close)).start()
        return False

    def work(self):
        svc = start_error = None
        try:
            from app.service import Service
            svc = Service(self.folder)
        except Exception:
            start_error = self.note()
        while (m := self.jobs.get()) is not None:
            try:
                if start_error:
                    raise RuntimeError
                name, args = m['method'], m.get('args', [])
                if name == 'quit':
                    self.app.on_ui(self.win.close)
                    continue
                if name == 'export':
                    self.export(svc, m['id'], *args)
                    continue
                if name == 'show':
                    self.show(*args)
                    out = {}
                elif name in METHODS:
                    out = getattr(svc, name)(*args)
                    self.awake(bool(svc.running))
                else:
                    raise ValueError(name)
                self.reply(m['id'], out)
            except Exception as e:
                if type(e).__name__ == 'Problem':
                    self.reply(m.get('id'), error=str(e))
                else:
                    self.note()
                    self.reply(m.get('id'), error='The app could not start properly. Install it again; your progress is kept.' if start_error else
                               'Something went wrong inside the app. What you typed is saved. Go back to the start and open this practice again.')
        if svc:
            if svc.running:
                svc.exam_pause(svc.running[0])
            svc.store.db.close()
        self.thread_done.set()

    kept = False

    def awake(self, on):
        if on != self.kept:
            self.kept = on
            C.windll.kernel32.SetThreadExecutionState(C.c_uint(0x80000003 if on else 0x80000000))

    def reply(self, i, out=None, error=None):
        self.app.on_ui(lambda: self.win.post({'id': i, 'out': out, 'error': error}))

    def note(self):
        with open(os.path.join(self.folder, 'errors.log'), 'a', encoding='utf-8') as f:
            f.write(traceback.format_exc() + '\n')
        return True

    def export(self, svc, i, sid, what):
        job = svc.pdf_job(sid, what)
        folder = pdf_folder()
        os.makedirs(folder, exist_ok=True)
        path, k = os.path.join(folder, job['name'] + '.pdf'), 2
        while os.path.exists(path):
            path, k = os.path.join(folder, f'{job["name"]} ({k}).pdf'), k + 1

        def done(ok, info):
            if ok:
                self.reply(i, dict(name=os.path.basename(path), pages=info.get('pages'), warnings=info.get('warnings')))
            else:
                self.reply(i, error='The PDF could not be saved. Check that there is space in your Documents folder and try again.')

        def go():
            if not self.printer:
                self.printer = Printer(self.app)
            self.printer.add(job['blocks'], job['running'], path, done)
        self.app.on_ui(go)

    def show(self, name=''):
        path = os.path.join(pdf_folder(), os.path.basename(name))
        if os.path.exists(path) and (not name or path.lower().endswith('.pdf')):
            os.startfile(path)


def only_one(folder):
    k = C.WinDLL('kernel32', use_last_error=True)
    k.CreateMutexW.restype = W.HANDLE
    k.CreateMutexW.argtypes = [W.LPVOID, W.BOOL, W.LPCWSTR]
    only_one.handle = k.CreateMutexW(None, False, 'HLPapers.' + folder.replace(os.sep, '|'))
    if C.get_last_error() != 183:
        return True
    user32.FindWindowW.restype = W.HWND
    h = user32.FindWindowW('HLPapersWindow', NAME)
    if h:
        user32.ShowWindow(W.HWND(h), 9)
        user32.SetForegroundWindow(W.HWND(h))
    return False


if __name__ == '__main__':
    folder = data_folder()
    os.makedirs(folder, exist_ok=True)
    if sys.stderr is None:
        sys.stdout = sys.stderr = open(os.path.join(folder, 'errors.log'), 'a', encoding='utf-8', buffering=1)
    if only_one(folder):
        try:
            Main(folder).run()
        except OSError as e:
            traceback.print_exc()
            user32.MessageBoxW(None, f'HL Papers could not open its window.\n\nIt needs Microsoft Edge WebView2, which is part of Windows 11.\n\n{e}', NAME, 0x10)
