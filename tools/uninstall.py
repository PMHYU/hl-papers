import os, shutil, subprocess, sys, tempfile, winreg
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from install import LOCAL, MARK, NAME, REG, folder, is_open, shortcuts, target, user32

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
OURS = ('progress.db', 'progress.db-wal', 'progress.db-shm', 'progress.db-journal', 'checks.log', 'errors.log')


def say(text, kind):
    return user32.MessageBoxW(None, text, 'Remove HL Papers', kind | 0x40000)


def main():
    quiet, wipe = '--quiet' in sys.argv, '--delete-progress' in sys.argv
    dst, data = target(), os.path.join(folder(LOCAL), NAME)
    if os.path.normcase(HERE) != os.path.normcase(dst) or not os.path.exists(os.path.join(dst, MARK)):
        return quiet or say('This is not an installed copy, so nothing was removed.', 0x30)
    if is_open():
        return quiet or say('HL Papers is open. Close it and try again.', 0x30)
    if not quiet:
        if say('Remove HL Papers from this computer?', 0x21) != 1:
            return
        wipe = os.path.exists(os.path.join(data, 'progress.db')) and say(
            'Keep your saved practice and marks, in case you install the app again?\n\nYes keeps them. No deletes them for good. PDFs you saved in Documents always stay.', 0x24) == 7
    for p in shortcuts():
        if os.path.exists(p):
            os.remove(p)
    try:
        winreg.DeleteKey(winreg.HKEY_CURRENT_USER, REG)
    except FileNotFoundError:
        pass
    if wipe:
        for f in OURS:
            if os.path.exists(os.path.join(data, f)):
                os.remove(os.path.join(data, f))
    shutil.rmtree(os.path.join(data, 'window'), ignore_errors=True)
    if wipe and os.path.isdir(data) and not os.listdir(data):
        os.rmdir(data)
    subprocess.Popen(f'cmd /d /c ping -n 4 127.0.0.1 >nul & rmdir /s /q "{dst}"', cwd=tempfile.gettempdir(), creationflags=0x08000000)
    if not quiet:
        say('HL Papers has been removed.', 0x40)


if __name__ == '__main__':
    main()
