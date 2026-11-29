"""All model and trial parameters."""

from dataclasses import dataclass

VACCINES = ("aon", "leaky")


@dataclass(frozen=True)
class Config:
    # epidemic
    population: int = 100_000
    initial_infectious: int = 10
    r0: float = 1.46
    sigma: float = 0.666
    gamma: float = 0.33
    asymptomatic_share: float = 0.5
    asymptomatic_infectivity: float = 0.5
    # vaccine and trial
    nominal_ve: float = 0.6
    n_total: int = 4000
    recruitment_days: int = 28
    immunity_delay_days: int = 14
    followups: tuple[int, ...] = (14, 28, 56, 84)
    start_offsets_pct: tuple[int, ...] = (-30, -20, -10, 0, 10, 20, 30)
    waning_rates: tuple[float, ...] = (0.0, 0.0056)
    # simulation
    scale: int = 1000
    dt: float = 0.025
    seed: int = 20261129
    base_days: int = 250
    start_date: str = "2024-01-01"

    @property
    def beta(self) -> float:
        """Symptomatic transmission rate that gives r0."""
        p, q = self.asymptomatic_share, self.asymptomatic_infectivity
        return self.r0 * self.gamma / ((1 - p) + p * q)

    @property
    def beta_a(self) -> float:
        return self.beta * self.asymptomatic_infectivity
