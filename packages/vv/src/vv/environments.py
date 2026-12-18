"""One cached Python environment per code version, so two builds can run side by side.

An environment is a virtual environment under ``$XDG_CACHE_HOME/vv/envs/<key>``
(default ``~/.cache``), made with the Python running ``vv``. It is marked ready
only after its packages are installed and its check passes, so a half-built
one is built again rather than used.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Callable, Optional, Sequence

ROOT = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "vv" / "envs"
_READY = "ready.json"


def folder(key: str) -> Path:
    return ROOT / key


def python(key: str) -> Path:
    bin_dir = "Scripts" if os.name == "nt" else "bin"
    return folder(key) / bin_dir / ("python.exe" if os.name == "nt" else "python")


def is_ready(key: str) -> bool:
    return (folder(key) / _READY).is_file()


def ready_info(key: str) -> Optional[dict]:
    """What the check recorded when the environment was built, or ``None`` if it is not ready."""
    path = folder(key) / _READY
    return json.loads(path.read_text()) if path.is_file() else None


def ensure(key: str, requirements: Sequence[str], pip_args: Sequence[str] = (),
           check: Optional[Callable[[Path], dict]] = None) -> Path:
    """The interpreter of environment ``key``, built with ``requirements`` first if it is not ready.

    ``check(python)`` raises if the environment does not hold what was asked
    for, and returns what to record about it (see :func:`ready_info`).
    """
    if is_ready(key):
        return python(key)
    shutil.rmtree(folder(key), ignore_errors=True)
    folder(key).parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-m", "venv", str(folder(key))], check=True)
    subprocess.run([str(python(key)), "-m", "pip", "install", "--quiet", "--upgrade", "pip"], check=True)
    subprocess.run([str(python(key)), "-m", "pip", "install", "--quiet", *pip_args, *requirements], check=True)
    info = check(python(key)) if check else {}
    (folder(key) / _READY).write_text(json.dumps(info))
    return python(key)
