"""The team's base, AoN and leaky epydemix models, repaired.

Suffixes: p = placebo arm, v = vaccine arm, vf = vaccine failure (AoN).
"""

from typing import NamedTuple

import numpy as np
from epydemix import EpiModel

from csci5897_finalproject.config import Config

SYMPTOMATIC = {"base": ["I"], "aon": ["I", "Ip", "Ivf", "Iv"], "leaky": ["I", "Ip", "Iv"]}
ASYMPTOMATIC = {"base": ["A"], "aon": ["A", "Ap", "Avf", "Av"], "leaky": ["A", "Ap", "Av"]}
# susceptible, exposed, suffix on beta
INFECTION = {
    "base": [("S", "E", "")],
    "aon": [("S", "E", ""), ("Sp", "Ep", ""), ("Svf", "Evf", ""), ("Sv", "Ev", "")],
    "leaky": [("S", "E", ""), ("Sp", "Ep", ""), ("Sv", "Ev", ""), ("V", "Ev", "*(1-VE)")],
}
# exposed, symptomatic, symptomatic recovered, asymptomatic, asymptomatic recovered
COURSE = {
    "base": [("E", "I", "R", "A", "R")],
    "aon": [("E", "I", "R", "A", "R"), ("Ep", "Ip", "PI", "Ap", "PA"),
            ("Evf", "Ivf", "VI", "Avf", "VA"), ("Ev", "Iv", "VI", "Av", "VA")],
    "leaky": [("E", "I", "R", "A", "R"), ("Ep", "Ip", "PI", "Ap", "PA"), ("Ev", "Iv", "VI", "Av", "VA")],
}
COMPARTMENTS = {
    "base": ["S", "E", "I", "A", "R"],
    "aon": ["S", "E", "I", "A", "R", "Sp", "Ep", "Ip", "PI", "Ap", "PA",
            "Svf", "Evf", "Ivf", "Avf", "V", "Sv", "Ev", "Iv", "Av", "VI", "VA"],
    "leaky": ["S", "E", "I", "A", "R", "Sp", "Ep", "Ip", "PI", "Ap", "PA",
              "V", "Sv", "Ev", "Iv", "Av", "VI", "VA"],
}


class ArmSpec(NamedTuple):
    entry: tuple[str, ...]
    infections: tuple[str, ...]
    uninfected: tuple[str, ...]
    compartments: tuple[str, ...]


_PLACEBO = ArmSpec(
    entry=("S_to_Sp",),
    infections=("Sp_to_Ep",),
    uninfected=("Sp",),
    compartments=("Sp", "Ep", "Ip", "Ap", "PI", "PA"),
)
ARMS = {
    "aon": {
        "placebo": _PLACEBO,
        "vaccine": ArmSpec(
            entry=("S_to_Svf", "S_to_V"),
            infections=("Svf_to_Evf", "Sv_to_Ev"),
            uninfected=("Svf", "V", "Sv"),
            compartments=("Svf", "Evf", "Ivf", "Avf", "V", "Sv", "Ev", "Iv", "Av", "VI", "VA"),
        ),
    },
    "leaky": {
        "placebo": _PLACEBO,
        "vaccine": ArmSpec(
            entry=("S_to_V",),
            infections=("V_to_Ev", "Sv_to_Ev"),
            uninfected=("V", "Sv"),
            compartments=("V", "Sv", "Ev", "Iv", "Av", "VI", "VA"),
        ),
    },
}


def build_model(kind: str, config: Config, waning: float = 0.0) -> EpiModel:
    """kind is "base", "aon" or "leaky"; the population is scaled by config.scale."""
    model = EpiModel(
        name=f"{kind} model",
        compartments=COMPARTMENTS[kind],
        parameters={
            "beta": config.beta,
            "beta_a": config.beta_a,
            "gamma": config.gamma,
            "sigma": config.sigma,
            "p_asym": config.asymptomatic_share,
            "VE": config.nominal_ve,
            "w": waning,
        },
    )
    model.population.Nk = np.array([config.population * config.scale])

    for susceptible, exposed, suffix in INFECTION[kind]:
        for beta, agents in (("beta", SYMPTOMATIC[kind]), ("beta_a", ASYMPTOMATIC[kind])):
            for agent in agents:
                model.add_transition(susceptible, exposed, "mediated", (beta + suffix, agent))
    for exposed, symp, symp_rec, asymp, asymp_rec in COURSE[kind]:
        model.add_transition(exposed, symp, "spontaneous", "(1-p_asym)*sigma")
        model.add_transition(exposed, asymp, "spontaneous", "p_asym*sigma")
        model.add_transition(symp, symp_rec, "spontaneous", "gamma")
        model.add_transition(asymp, asymp_rec, "spontaneous", "gamma")
    if kind != "base":
        model.add_transition("V", "Sv", "spontaneous", "w")
    return model


def add_cohort(model: EpiModel, kind: str, people_per_day: np.ndarray) -> None:
    """Recruit from S into the "aon" or "leaky" arms, split 1:1.

    people_per_day has one entry per time step and counts both arms together.
    Call once per freshly built model: a second call adds duplicate transitions.
    """
    shares = {"Sp": 0.5}
    if kind == "aon":
        ve = model.parameters["VE"]
        shares |= {"Svf": 0.5 * (1 - ve), "V": 0.5 * ve}
    else:
        shares["V"] = 0.5
    for target, share in shares.items():
        model.add_transition("S", target, "scheduled", (share * people_per_day,))
