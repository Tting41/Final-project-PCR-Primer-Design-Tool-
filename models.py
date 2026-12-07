"""Validated models; R1 motivates the length and Tm penalty weights."""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class DesignConfig:
    """Immutable design settings; values are educational defaults."""
    min_length: int = 18
    max_length: int = 20
    optimal_length: int = 20
    min_gc: float = 35.0
    max_gc: float = 65.0
    min_tm: float = 50.0
    max_tm: float = 64.0
    optimal_tm: float = 60.0
    max_tm_difference: float = 4.0
    min_product: int = 80
    max_product: int = 300
    search_window: int = 60
    top_n: int = 5
    length_weight: float = 1.0
    tm_weight: float = 1.0

    def __post_init__(self):
        """Reject invalid or excessive settings after construction."""
        integer_fields = (
            "min_length", "max_length", "optimal_length",
            "min_product", "max_product", "search_window", "top_n",
        )
        for field_name in integer_fields:
            value = getattr(self, field_name)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"{field_name} must be an integer.")
        numeric_fields = (
            "min_gc", "max_gc", "min_tm", "max_tm", "optimal_tm",
            "max_tm_difference", "length_weight", "tm_weight",
        )
        for field_name in numeric_fields:
            value = getattr(self, field_name)
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not isfinite(value)
            ):
                raise ValueError(f"{field_name} must be a finite number.")
        if not (
            14 <= self.min_length
            <= self.optimal_length
            <= self.max_length <= 20
        ):
            raise ValueError("Require 14 <= min_length <= optimal_length <= max_length <= 20.")
        if not 0 <= self.min_gc <= self.max_gc <= 100:
            raise ValueError("GC limits must satisfy 0 <= min <= max <= 100.")
        if not self.min_tm <= self.optimal_tm <= self.max_tm:
            raise ValueError("optimal_tm must be within the Tm limits.")
        if self.max_tm_difference < 0:
            raise ValueError("max_tm_difference cannot be negative.")
        if not 1 <= self.min_product <= self.max_product:
            raise ValueError("Invalid product-length limits.")
        if not self.max_length <= self.search_window <= 100:
            raise ValueError("search_window must be between max_length and 100.")
        if not 1 <= self.top_n <= 100:
            raise ValueError("top_n must be between 1 and 100.")
        if self.length_weight < 0 or self.tm_weight < 0:
            raise ValueError("Penalty weights cannot be negative.")


@dataclass(frozen=True)
class Primer:
    """Primer with zero-based, half-open binding interval [start, end)."""
    sequence: str
    start: int
    end: int
    strand: str
    gc: float
    tm: float
    penalty: float
