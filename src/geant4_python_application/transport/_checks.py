"""Checks of numbers given by the user."""

from __future__ import annotations

import math
from typing import Sequence


def number(value, what: str) -> float:
    value = float(value)
    if not math.isfinite(value):
        msg = f"the {what} must be finite"
        raise ValueError(msg)
    return value


def positive(value, what: str) -> float:
    if not number(value, what) > 0:
        msg = f"the {what} must be positive"
        raise ValueError(msg)
    return float(value)


def not_negative(value, what: str) -> float:
    if not number(value, what) >= 0:
        msg = f"the {what} must not be negative"
        raise ValueError(msg)
    return float(value)


def count(value, what: str, least: int = 1) -> int:
    if value != int(value) or value < least:
        msg = f"{what} must be a whole number of at least {least}"
        raise ValueError(msg)
    return int(value)


def vector(value: Sequence[float], what: str) -> tuple[float, ...]:
    value = tuple(number(x, what) for x in value)
    if len(value) != 3:
        msg = f"the {what} needs three components"
        raise ValueError(msg)
    return value


def direction(value: Sequence[float], what: str) -> tuple[float, ...]:
    value = vector(value, what)
    if not any(value):
        msg = f"the {what} must not be zero"
        raise ValueError(msg)
    return value


def corners(lower, upper) -> tuple[tuple[float, ...], tuple[float, ...]]:
    lower, upper = vector(lower, "lower corner"), vector(upper, "upper corner")
    if not all(a < b for a, b in zip(lower, upper)):
        msg = "the lower corner must be below the upper corner"
        raise ValueError(msg)
    return lower, upper


def ascending(values, what: str, least: int = 2) -> list[float]:
    values = [number(x, what) for x in values]
    if len(values) < least or any(b <= a for a, b in zip(values, values[1:])):
        msg = f"the {what} must be at least {least} ascending numbers"
        raise ValueError(msg)
    return values
