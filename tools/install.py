import compileall, ctypes as C, os, shutil, sys, time, uuid, winreg
from ctypes import wintypes as W

VERSION='1.0'
SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
NAME, APP_ID, MARK = 'HL Papers', 'HLPapers.App', 'installed'
REG = r'Software\Microsoft\Windows\CurrentVersion\Uninstall\HLPapers'
ole32, shell32, user32 = C.windll.ole32, C.windll.shell32, C.windll.user32
LOCAL, PROGRAMS, DESKTOP = 'F1B32785-6FBA-4FCF-9D55-7B8E7F157091', 'A77F5D77-2E2B-44C3-A6A2-ABA601054A51', 'B4BFCC3A-DB2C-424C-B029-7FE99A87C641'


def folder(guid):
    out = C.c_wchar_p()
    if shell32.SHGetKnownFolderPath(uuid.UUID(guid).bytes_le, 0, None, C.byref(out)):
        raise OSError('Windows did not say where this folder is: ' + guid)
    p = out.value
    ole32.CoTaskMemFree(out)
    return p


def target():
    return os.path.join(folder(LOCAL), 'Programs', NAME)


def shortcuts():
    return [os.path.join(folder(g), NAME + '.lnk') for g in (PROGRAMS, DESKTOP)]


def com(p, slot, *args, types=()):
    vt = C.cast(p, C.POINTER(C.POINTER(C.c_void_p))).contents
    hr = C.WINFUNCTYPE(C.c_long, C.c_void_p, *types)(vt[slot])(p, *args)
    if hr < 0:
        raise OSError(f'Shortcut step {slot} failed: 0x{hr & 0xffffffff:08x}')


class PROPERTYKEY(C.Structure):
    _fields_ = [('fmtid', C.c_char * 16), ('pid', W.DWORD)]


class PROPVARIANT(C.Structure):
    _fields_ = [('vt', W.USHORT), ('r', W.USHORT * 3), ('s', C.c_wchar_p), ('x', C.c_void_p)]


def shortcut(path, exe, args, cwd, icon, note):
    g = lambda s: uuid.UUID(s).bytes_le
    link, store, file = C.c_void_p(), C.c_void_p(), C.c_void_p()
    hr = ole32.CoCreateInstance(g('00021401-0000-0000-C000-000000000046'), None, 1, g('000214F9-0000-0000-C000-000000000046'), C.byref(link))
    if hr < 0:
        raise OSError(f'Shortcuts are unavailable: 0x{hr & 0xffffffff:08x}')
    s = (W.LPCWSTR,)
    com(link, 20, exe, types=s)
    com(link, 11, args, types=s)
    com(link, 9, cwd, types=s)
    com(link, 7, note, types=s)
    com(link, 17, icon, 0, types=(W.LPCWSTR, C.c_int))
    com(link, 0, g('886d8eeb-8cf2-4446-8d02-cdba1dbdcf99'), C.byref(store), types=(C.c_char_p, C.c_void_p))
    key, val = PROPERTYKEY(g('9F4C2855-9F79-4B39-A8D0-E1D42DE1D5F3'), 5), PROPVARIANT(31)
    val.s = APP_ID
    com(store, 6, C.byref(key), C.byref(val), types=(C.c_void_p, C.c_void_p))
    com(store, 7)
    com(link, 0, g('0000010b-0000-0000-C000-000000000046'), C.byref(file), types=(C.c_char_p, C.c_void_p))
    com(file, 6, path, 1, types=(W.LPCWSTR, C.c_int))
    for p in (file, store, link):
        com(p, 2)


def is_open():
    user32.FindWindowW.restype = W.HWND
    return bool(user32.FindWindowW('HLPapersWindow', NAME))


def main():
    quiet = '--quiet' in sys.argv
    dst = target()
    if os.path.exists(dst) and not os.path.exists(os.path.join(dst, MARK)):
        sys.exit(f'The folder {dst} exists but was not made by this installer. Nothing was changed.')
    if is_open():
        sys.exit('HL Papers is open. Close it, then run Install again.')
    new = dst + '.new'
    if os.path.exists(new):
        shutil.rmtree(new)
    print('Copying the app')
    skip = shutil.ignore_patterns('__pycache__', '*.pyc', '*.log', '_dl')
    for d in ('app', 'engine', 'data', 'vendor'):
        shutil.copytree(os.path.join(SRC, d), os.path.join(new, d), ignore=skip)
    os.makedirs(os.path.join(new, 'tools'))
    for f in ('install.py', 'uninstall.py'):
        shutil.copy2(os.path.join(SRC, 'tools', f), os.path.join(new, 'tools', f))
    with open(os.path.join(new, MARK), 'w') as f:
        f.write(VERSION)
    print('Preparing it for a quick start')
    compileall.compile_dir(new, quiet=2, workers=1, stripdir=new, prependdir=dst)
    old = dst + '.old'
    if os.path.exists(old):
        shutil.rmtree(old)
    if os.path.exists(dst):
        os.rename(dst, old)
    try:
        os.rename(new, dst)
    except OSError:
        if os.path.exists(old):
            os.rename(old, dst)
        raise
    shutil.rmtree(old, ignore_errors=True)
    exe, ico = os.path.join(dst, 'vendor', 'python', 'pythonw.exe'), os.path.join(dst, 'app', 'icon.ico')
    ole32.CoInitializeEx(None, 2)
    for p in shortcuts():
        shortcut(p, exe, f'"{os.path.join(dst, "app", "main.py")}"', dst, ico, 'Practice questions for IB Maths AA HL')
    size = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(dst) for f in fs)
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, REG) as k:
        for n, v in (('DisplayName', NAME), ('DisplayVersion', VERSION), ('Publisher', NAME), ('DisplayIcon', ico), ('InstallLocation', dst),
                     ('InstallDate', time.strftime('%Y%m%d')), ('UninstallString', f'"{exe}" "{os.path.join(dst, "tools", "uninstall.py")}"')):
            winreg.SetValueEx(k, n, 0, winreg.REG_SZ, v)
        for n, v in (('NoModify', 1), ('NoRepair', 1), ('EstimatedSize', size // 1024)):
            winreg.SetValueEx(k, n, 0, winreg.REG_DWORD, v)
    print(f'\nHL Papers is installed ({size / 1e6:.0f} MB).\nOpen it from the Start menu or the desktop icon.')
    if not quiet:
        os.startfile(shortcuts()[0])


if __name__ == '__main__':
    main()
