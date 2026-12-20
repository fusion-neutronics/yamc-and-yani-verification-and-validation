"""What solving a problem used: its wall time and peak memory, and the machine it ran on.

A record's ``run`` holds them (see :mod:`vv.records`), so each result's speed
and memory are kept beside its grade from release to release::

    with usage.Usage() as used:
        results = runner.simulate(problem, code)
    used.seconds, used.peak_memory_bytes

The peak is the process's largest resident set size while the block ran, the
interpreter and every library it has loaded included: what the code needed to
solve that problem in that process. Only Linux can reset the high-water mark
between problems (``/proc/self/clear_refs``). Elsewhere the process's peak
would be the largest of every problem it has solved, so none is taken
(``None``).
"""

from __future__ import annotations

import functools
import os
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Optional

_CLEAR_REFS = Path("/proc/self/clear_refs")
_STATUS = Path("/proc/self/status")


@functools.lru_cache(maxsize=None)
def machine() -> dict:
    """The CPU this process runs on, and how many of its hardware threads the process may use."""
    threads = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    return {"cpu": _cpu(), "threads": threads}


def _cpu() -> Optional[str]:
    """The CPU's model name, as the operating system reports it."""
    if sys.platform == "darwin":
        out = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True)
        return out.stdout.strip() or None
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine() or None


def can_take_peak() -> bool:
    """Whether this process can reset its peak memory between problems: on Linux, through ``/proc``."""
    return os.access(_CLEAR_REFS, os.W_OK)


class Usage:
    """Times the block it wraps and, on Linux, takes the process's peak resident memory over it."""

    seconds: Optional[float] = None
    peak_memory_bytes: Optional[int] = None

    def __enter__(self) -> Usage:
        self._peak = can_take_peak()
        if self._peak:
            _CLEAR_REFS.write_text("5")  # the high-water mark, VmHWM, back to the current resident set
        self._start = time.perf_counter()
        return self

    def __exit__(self, *exc) -> None:
        self.seconds = time.perf_counter() - self._start
        if self._peak:
            self.peak_memory_bytes = _high_water_mark()


def _high_water_mark() -> int:
    """The process's peak resident set size since the mark was last reset, in bytes."""
    for line in _STATUS.read_text().splitlines():
        if line.startswith("VmHWM:"):
            return int(line.split()[1]) * 1024
    raise RuntimeError(f"{_STATUS} has no VmHWM line, so the peak memory cannot be read")
