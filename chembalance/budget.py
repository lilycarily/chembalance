"""Wall-clock guard so that no input can make the program hang.

The work limits in :mod:`chembalance.limits` already bound every step, but a
second line of defence is cheap: :func:`time_limit` arms a timer on platforms
that support ``SIGALRM`` (Linux, macOS) and raises :class:`TimeLimitError`
when the budget is used up.  On other platforms it does nothing.
"""

from __future__ import annotations

import signal
import threading
from collections.abc import Iterator
from contextlib import contextmanager

from .errors import ChemBalanceError

#: Seconds allowed for one balance or stoichiometry request.
DEFAULT_TIME_LIMIT = 10.0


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


@contextmanager
def time_limit(seconds: float = DEFAULT_TIME_LIMIT) -> Iterator[None]:
    """Raise :class:`TimeLimitError` if the enclosed block runs longer than *seconds*."""
    if not _supported() or seconds <= 0:
        yield
        return

    def handler(signum: int, frame: object) -> None:
        raise TimeLimitError(f"computation took longer than {seconds:g} seconds and was stopped")

    previous = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
