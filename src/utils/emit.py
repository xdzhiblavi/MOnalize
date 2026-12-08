"""
    stores functions for switching between terminal/run.log logging

"""

import os
import sys

_LOG_FILE = None
_ROOT_DIR = None


def configure(log_file, root_dir=None):
    global _LOG_FILE, _ROOT_DIR
    _LOG_FILE = log_file
    _ROOT_DIR = root_dir


def reset():
    global _LOG_FILE, _ROOT_DIR
    _LOG_FILE = None
    _ROOT_DIR = None


def _write_log(msg, end="\n"):
    if _LOG_FILE is None:
        return
    try:
        _LOG_FILE.write(msg + end)
        _LOG_FILE.flush()
    except Exception as e:
        print(f"[emit] could not write to log: {e}")


def terminal(msg, end="\n", flush=False):
    print(msg, end=end, flush=flush, file=sys.stdout)


def log(msg, end="\n"):
    _write_log(msg, end=end)


def both(msg, end="\n", flush=False):
    print(msg, end=end, flush=flush, file=sys.stdout)
    _write_log(msg, end=end)


def short(path):
    if _ROOT_DIR is None or path is None:
        return path
    try:
        return os.path.relpath(path, _ROOT_DIR)
    except Exception:
        return path
