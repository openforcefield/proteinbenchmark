from collections.abc import Iterable
from typing import TypeVar

_T = TypeVar("_T")


def unwrap(it: Iterable[_T]) -> _T:
    iterable = iter(it)
    try:
        result = next(iterable)
    except StopIteration:
        raise ValueError("_unwrap() on empty iterable")

    try:
        next(iterable)
    except StopIteration:
        return result

    raise ValueError("_unwrap() on iterable with more than one element")
