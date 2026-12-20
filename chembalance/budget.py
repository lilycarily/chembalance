"""Wall-clock guard so that no input can make the program hang.

The work limits in :mod:`chembalance.limits` already bound every step, but a
second line of defence is cheap.  :func:`time_limit` records a deadline and
the expensive loops call :func:`check_deadline` regularly (a cooperative
deadline that works on every platform, including Windows).  Where ``SIGALRM``
exists (Linux, macOS) a timer is armed as well, so code that does not reach a
check is still stopped.  Both raise :class:`TimeLimitError`.
"""

from __future__ import annotations

import signal
import threading
import time
from collections.abc import Iterator
from contextlib import contextmanager

from .errors import ChemBalanceError

#: Seconds allowed for one balance or stoichiometry request.
DEFAULT_TIME_LIMIT = 10.0

#: ``time.perf_counter()`` value at which the current request must stop, or None.
_deadline: float | None = None
#: Number of cooperative checks since the deadline was set (keeps checks cheap).
_counter = 0
#: Run the clock check once every this many calls.
CHECK_EVERY = 64


class TimeLimitError(ChemBalanceError):
    """The computation exceeded its time budget."""

    code = "timeout"
    label = "Time limit exceeded"


def _supported() -> bool:
    return (
        hasattr(signal, "SIGALRM")
        and hasattr(signal, "setitimer")
        and threading.current_thread() is threading.main_thread()
    )


def check_deadline() -> None:
    """Raise :class:`TimeLimitError` if the current request is past its deadline.

    Does nothing outside :func:`time_limit`.  The clock is read only every
    ``CHECK_EVERY`` calls, so the overhead inside tight loops is negligible.
    """
    global _counter
    deadline = _deadline
    if deadline is None:
        return
    _counter += 1
    if _counter % CHECK_EVERY != 1:
        return
    if time.perf_counter() > deadline:
        raise TimeLimitError(
            f"computation took longer than {_limit_seconds:g} seconds and was stopped"
        )


_limit_seconds = DEFAULT_TIME_LIMIT


@contextmanager
def time_limit(seconds: float | None = None) -> Iterator[None]:
    """Raise :class:`TimeLimitError` if the enclosed block runs longer than *seconds*."""
    global _deadline, _counter, _limit_seconds
    if seconds is None:
        seconds = DEFAULT_TIME_LIMIT
    if seconds <= 0:
        yield
        return
    previous_state = (_deadline, _counter, _limit_seconds)
    _deadline = time.perf_counter() + seconds
    _counter = 0
    _limit_seconds = seconds
    use_alarm = _supported()
    if use_alarm:

        def handler(signum: int, frame: object) -> None:
            raise TimeLimitError(f"computation took longer than {seconds:g} seconds and was stopped")

        previous = signal.signal(signal.SIGALRM, handler)
        signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        if use_alarm:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)
        _deadline, _counter, _limit_seconds = previous_state
