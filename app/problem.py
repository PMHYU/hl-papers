import datetime


class Problem(Exception):
    pass


def when(t):
    d = datetime.datetime.fromtimestamp(t)
    return f'{d.day} {d:%B %Y}'
