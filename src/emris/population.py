# SPDX-License-Identifier: GPL-3.0-only
from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class MassPair:
    primary_solar_masses: float
    secondary_solar_masses: float

    def __post_init__(self) -> None:
        primary = self.primary_solar_masses
        secondary = self.secondary_solar_masses
        if not all(isfinite(m) and m > 0 for m in (primary, secondary)):
            raise ValueError("masses must be positive and finite")
        if secondary >= primary:
            raise ValueError("secondary mass must be smaller than primary mass")

    @property
    def mass_ratio(self) -> float:
        return self.secondary_solar_masses / self.primary_solar_masses
