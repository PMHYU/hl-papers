import ctypes as C, json, os, queue, uuid
from ctypes import wintypes as W

user32, kernel32, ole32 = C.windll.user32, C.windll.kernel32, C.windll.ole32
LRESULT = C.c_ssize_t
WNDPROC = C.WINFUNCTYPE(LRESULT, W.HWND, W.UINT, W.WPARAM, W.LPARAM)
user32.DefWindowProcW.argtypes = [W.HWND, W.UINT, W.WPARAM, W.LPARAM]
user32.DefWindowProcW.restype = LRESULT
user32.CreateWindowExW.restype = W.HWND
user32.CreateWindowExW.argtypes = [W.DWORD, W.LPCWSTR, W.LPCWSTR, W.DWORD, C.c_int, C.c_int, C.c_int, C.c_int,
                                   W.HWND, W.HMENU, W.HINSTANCE, W.LPVOID]
user32.LoadImageW.restype = W.HANDLE
user32.LoadImageW.argtypes = [W.HINSTANCE, W.LPCWSTR, W.UINT, C.c_int, C.c_int, W.UINT]
user32.PostMessageW.argtypes = [W.HWND, W.UINT, W.WPARAM, W.LPARAM]
user32.SendMessageW.argtypes = [W.HWND, W.UINT, W.WPARAM, W.LPARAM]
user32.LoadCursorW.restype = W.HANDLE
user32.LoadCursorW.argtypes = [W.HINSTANCE, W.LPVOID]
kernel32.GetModuleHandleW.restype = W.HMODULE
ole32.CoTaskMemFree.argtypes = [C.c_void_p]

WM_DESTROY, WM_SIZE, WM_CLOSE, WM_MOVE, WM_SETICON, WM_GETMINMAXINFO, WM_CALL = 2, 5, 16, 3, 0x80, 0x24, 0x8001

IID = {
    'env_done': '4e8a3389-c9d8-4bd2-b6b5-124fee6cc14d', 'ctl_done': '6c4819f3-c9b7-4260-8127-c9f5bde7f68c',
    'pdf_done': 'ccf1ef04-fd8e-4d5f-b2de-0983e41b8c36', 'message': '57213f19-00e6-49fa-8e07-898ea01ecbd2',
    'nav': '9adbe429-f36d-432b-9ddc-f8881fbd76e3', 'newwin': 'd4c185fe-c81c-4989-97af-2d3fa7ab5651',
    'view3': 'A0D6DF20-3B92-416D-AA0C-437A9C727857', 'view7': '79c24d83-09a3-45ae-9418-487f32a58740',
    'env6': 'e59ee362-acbd-4857-9a8e-d3644d9459a9',
}
IID = {k: uuid.UUID(v).bytes_le for k, v in IID.items()}
IUNKNOWN = uuid.UUID('00000000-0000-0000-c000-000000000046').bytes_le


class WNDCLASS(C.Structure):
    _fields_ = [('style', W.UINT), ('lpfnWndProc', WNDPROC), ('cbClsExtra', C.c_int), ('cbWndExtra', C.c_int),
                ('hInstance', W.HINSTANCE), ('hIcon', W.HANDLE), ('hCursor', W.HANDLE), ('hbrBackground', W.HANDLE),
                ('lpszMenuName', W.LPCWSTR), ('lpszClassName', W.LPCWSTR)]


class MINMAXINFO(C.Structure):
    _fields_ = [('r', W.POINT), ('maxs', W.POINT), ('maxp', W.POINT), ('mint', W.POINT), ('maxt', W.POINT)]


def call(ptr, slot, *args, types=(), check=True):
    vt = C.cast(ptr, C.POINTER(C.POINTER(C.c_void_p))).contents
    fn = C.WINFUNCTYPE(C.c_long, C.c_void_p, *types)(vt[slot])
    hr = fn(ptr, *args)
    if check and hr < 0:
        raise OSError(f'WebView2 call {slot} failed: 0x{hr & 0xffffffff:08x}')
    return hr


def query(ptr, name):
    out = C.c_void_p()
    call(ptr, 0, IID[name], C.byref(out), types=(C.c_char_p, C.c_void_p))
    return out


def get_ptr(ptr, slot):
    out = C.c_void_p()
    call(ptr, slot, C.byref(out), types=(C.c_void_p,))
    return out


def get_str(ptr, slot):
    out = get_ptr(ptr, slot)
    s = C.wstring_at(out.value) if out.value else ''
    ole32.CoTaskMemFree(out)
    return s


class Handler:
    _alive = []
    QI = C.WINFUNCTYPE(C.c_long, C.c_void_p, C.c_void_p, C.POINTER(C.c_void_p))
    RC = C.WINFUNCTYPE(C.c_ulong, C.c_void_p)
    INV = C.WINFUNCTYPE(C.c_long, C.c_void_p, C.c_void_p, C.c_void_p)

    def __init__(self, name, fn):
        iid = IID[name]

        def qi(this, riid, out):
            if C.string_at(riid, 16) in (iid, IUNKNOWN):
                out[0] = this
                return 0
            out[0] = None
            return -2147467262

        def invoke(this, a, b):
            try:
                fn(a or 0, b or 0)
            except Exception:
                import traceback
                traceback.print_exc()
            return 0
        self.f = [self.QI(qi), self.RC(lambda t: 2), self.RC(lambda t: 1), self.INV(invoke)]
        self.vt = (C.c_void_p * 4)(*[C.cast(f, C.c_void_p).value for f in self.f])
        self.obj = (C.c_void_p * 1)(C.addressof(self.vt))
        self.ptr = C.c_void_p(C.addressof(self.obj))
        Handler._alive.append(self)


class App:

    def __init__(self, app_id, loader, data_dir, icon=None):
        try:
            user32.SetProcessDpiAwarenessContext(C.c_void_p(-4))
        except Exception:
            pass
        C.windll.shell32.SetCurrentProcessExplicitAppUserModelID(app_id)
        ole32.CoInitializeEx(None, 2)
        self.loader, self.data_dir, self.icon = C.WinDLL(loader), data_dir, icon
        self.q, self.windows, self.env = queue.Queue(), {}, None
        self.proc = WNDPROC(self._proc)
        self.cls = 'HLPapersWindow'
        wc = WNDCLASS(lpfnWndProc=self.proc, hInstance=kernel32.GetModuleHandleW(None), lpszClassName=self.cls,
                      hCursor=user32.LoadCursorW(None, C.c_void_p(32512)), hbrBackground=6)
        user32.RegisterClassW(C.byref(wc))
        self.main = None

    def _proc(self, hwnd, msg, wp, lp):
        win = self.windows.get(hwnd)
        if msg == WM_CALL:
            self.pump()
            return 0
        if win:
            if msg in (WM_SIZE, WM_MOVE):
                win.resize()
            elif msg == WM_GETMINMAXINFO and win.min_size:
                C.cast(lp, C.POINTER(MINMAXINFO)).contents.mint = W.POINT(*win.min_size)
                return 0
            elif msg == WM_CLOSE and win.on_close and not win.on_close():
                return 0
            elif msg == WM_DESTROY and win is self.main:
                user32.PostQuitMessage(0)
        return user32.DefWindowProcW(hwnd, msg, wp, lp)

    def pump(self):
        while True:
            try:
                fn = self.q.get_nowait()
            except queue.Empty:
                return
            fn()

    def on_ui(self, fn):
        self.q.put(fn)
        if self.main:
            user32.PostMessageW(self.main.hwnd, WM_CALL, 0, 0)

    def start(self, ready):
        def done(hr, env):
            if not env:
                raise OSError(f'WebView2 could not start (0x{hr & 0xffffffff:08x})')
            self.env = C.c_void_p(env)
            call(self.env, 1)
            ready()
        fn = self.loader.CreateCoreWebView2EnvironmentWithOptions
        fn.argtypes = [W.LPCWSTR, W.LPCWSTR, C.c_void_p, C.c_void_p]
        fn.restype = C.c_long
        hr = fn(None, self.data_dir, None, Handler('env_done', done).ptr)
        if hr < 0:
            raise OSError(f'WebView2 is unavailable (0x{hr & 0xffffffff:08x})')

    def run(self):
        msg = W.MSG()
        while user32.GetMessageW(C.byref(msg), None, 0, 0) > 0:
            user32.TranslateMessage(C.byref(msg))
            user32.DispatchMessageW(C.byref(msg))


class Window:
    def __init__(self, app, title, folder, page, on_message, size=(1280, 860), visible=True, min_size=None,
                 dev=False, on_close=None):
        self.app, self.on_message, self.ctl, self.view = app, on_message, None, None
        self.min_size, self.on_close, self.queue = min_size, on_close, []
        dpi = user32.GetDpiForSystem()
        w, h = [int(s * dpi / 96) for s in size]
        w = min(w, user32.GetSystemMetrics(0) - 20)
        h = min(h, user32.GetSystemMetrics(1) - 60)
        self.hwnd = user32.CreateWindowExW(0, app.cls, title, 0x02CF0000, -2147483648, -2147483648, w, h, None, None,
                                           kernel32.GetModuleHandleW(None), None)
        app.windows[self.hwnd] = self
        if visible and app.main is None:
            app.main = self
        if app.icon:
            for kind, px in ((0, 16), (1, 32)):
                ic = user32.LoadImageW(None, app.icon, 1, px * dpi // 96, px * dpi // 96, 0x10)
                user32.SendMessageW(self.hwnd, WM_SETICON, kind, ic)
        if visible:
            user32.ShowWindow(self.hwnd, 1)

        def ready(hr, ctl):
            if not ctl:
                raise OSError(f'Window content could not start (0x{hr & 0xffffffff:08x})')
            self.ctl = C.c_void_p(ctl)
            call(self.ctl, 1)
            self.view = get_ptr(self.ctl, 25)
            st = get_ptr(self.view, 3)
            for slot, val in ((10, 0), (12, int(dev)), (14, int(dev)), (16, 0)):
                call(st, slot, val, types=(C.c_int,))
            call(query(self.view, 'view3'), 71, 'hlpapers.app', folder, 1, types=(W.LPCWSTR, W.LPCWSTR, C.c_int))
            tok = C.c_int64()
            tk = (C.c_void_p, C.c_void_p)
            call(self.view, 34, Handler('message', self._msg).ptr, C.byref(tok), types=tk)
            call(self.view, 7, Handler('nav', self._nav).ptr, C.byref(tok), types=tk)
            call(self.view, 44, Handler('newwin', lambda s, a: call(C.c_void_p(a), 6, 1, types=(C.c_int,))).ptr,
                 C.byref(tok), types=tk)
            self.resize()
            call(self.view, 5, 'https://hlpapers.app/' + page, types=(W.LPCWSTR,))
        call(app.env, 3, self.hwnd, Handler('ctl_done', ready).ptr, types=(W.HWND, C.c_void_p))

    def _nav(self, sender, args):
        a = C.c_void_p(args)
        if not get_str(a, 3).startswith('https://hlpapers.app/'):
            call(a, 8, 1, types=(C.c_int,))

    def _msg(self, sender, args):
        self.on_message(json.loads(get_str(C.c_void_p(args), 4)))

    def resize(self):
        if self.ctl:
            r = W.RECT()
            user32.GetClientRect(self.hwnd, C.byref(r))
            call(self.ctl, 6, r, types=(W.RECT,))
            call(self.ctl, 23)

    def post(self, obj):
        call(self.view, 32, json.dumps(obj), types=(W.LPCWSTR,))

    def pdf(self, path, done):
        ps = get_ptr(query(self.app.env, 'env6'), 14)
        for slot, val in ((8, 8.2677), (10, 11.6929), (12, 0), (14, 0), (16, 0), (18, 0)):
            call(ps, slot, val, types=(C.c_double,))
        call(ps, 20, 1, types=(C.c_int,))
        call(ps, 24, 0, types=(C.c_int,))
        call(query(self.view, 'view7'), 80, os.path.abspath(path), ps,
             Handler('pdf_done', lambda hr, ok: done(bool(ok & 0xffffffff) and not hr & 0x80000000)).ptr,
             types=(W.LPCWSTR, C.c_void_p, C.c_void_p))

    def close(self):
        if self.app.windows.pop(self.hwnd, None):
            if self is self.app.main:
                user32.PostQuitMessage(0)
            user32.DestroyWindow(self.hwnd)
