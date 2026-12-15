from __future__ import annotations

import warnings
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from multiprocessing import get_context

import numpy as np

_context = None


def _init_worker(context, errstate, filters):
    global _context
    _context = context
    np.seterr(**errstate)
    warnings.filters[:] = filters


def _call(worker, task):
    return worker(_context, task)


def ordered_map(worker, tasks, context, n_workers: int = 1):
    if n_workers <= 1:
        for task in tasks:
            yield worker(context, task)
        return

    tasks = iter(tasks)
    with ProcessPoolExecutor(
        n_workers,
        mp_context=get_context("spawn"),
        initializer=_init_worker,
        initargs=(context, np.geterr(), warnings.filters[:]),
    ) as pool:
        pending = deque(
            pool.submit(_call, worker, task)
            for task in islice(tasks, 2 * n_workers)
        )
        while pending:
            result = pending.popleft().result()
            for task in islice(tasks, 1):
                pending.append(pool.submit(_call, worker, task))
            yield result


def extend_dict(target: dict, new: dict) -> None:
    """Append the lists of a (nested) dictionary of lists to another one."""
    for key, value in new.items():
        if isinstance(value, dict):
            extend_dict(target[key], value)
        elif isinstance(value, list):
            target[key].extend(value)
        else:
            raise TypeError(
                f"'{key}' is {type(value)}, expected list or dict."
            )
