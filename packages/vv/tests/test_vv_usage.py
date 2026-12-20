"""What solving a problem used: wall time, peak memory and the machine."""
import time

import pytest
from vv import usage

LINUX_PEAK = usage.can_take_peak()


def _touch(mib):
    """``mib`` MiB that the process really holds: every page written."""
    block = bytearray(mib << 20)
    block[::4096] = b"\1" * len(range(0, len(block), 4096))
    return block


def test_the_block_is_timed():
    with usage.Usage() as used:
        time.sleep(0.05)
    assert 0.05 <= used.seconds < 5


@pytest.mark.skipif(not LINUX_PEAK, reason="only Linux can reset the peak between problems")
def test_the_peak_is_the_blocks_own():
    _touch(400)  # freed at once: an earlier problem's peak, which the next one's must not report
    with usage.Usage() as used:
        held = _touch(100)
    assert 100 << 20 <= used.peak_memory_bytes < 400 << 20, used.peak_memory_bytes
    del held


@pytest.mark.skipif(LINUX_PEAK, reason="Linux can reset the peak")
def test_no_peak_where_it_cannot_be_reset():
    with usage.Usage() as used:
        pass
    assert used.peak_memory_bytes is None


def test_the_machine():
    m = usage.machine()
    assert m["threads"] >= 1 and (m["cpu"] is None or m["cpu"].strip() == m["cpu"] != "")
