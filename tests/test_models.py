import numpy as np
import pytest

from csci5897_finalproject.config import Config
from csci5897_finalproject.models import ARMS, add_cohort, build_model


def test_beta_gives_r0_146():
    c = Config()
    assert c.beta == pytest.approx(0.6424, abs=1e-4)
    assert c.beta_a == pytest.approx(c.beta / 2)


@pytest.mark.parametrize("kind", ["aon", "leaky"])
def test_every_susceptible_group_is_infected_by_every_infectious_compartment(kind):
    m = build_model(kind, Config())
    infectious = {c for c in m.compartments if c.startswith(("I", "A"))}
    susceptible = {"S", "Sp", "Sv"} | ({"Svf"} if kind == "aon" else {"V"})
    got = {(t.source, t.params[1]) for t in m.transitions_list if t.kind == "mediated"}
    assert got == {(s, i) for s in susceptible for i in infectious}


@pytest.mark.parametrize("kind", ["base", "aon", "leaky"])
def test_latent_exits_split_sigma(kind):
    m = build_model(kind, Config())
    exits = {}
    for t in m.transitions_list:
        if t.source.startswith("E"):
            exits.setdefault(t.source, []).append(t.params)
    assert exits
    for params in exits.values():
        assert sorted(params) == ["(1-p_asym)*sigma", "p_asym*sigma"]


def test_infected_trial_participants_stay_in_their_arm():
    for kind, arms in ARMS.items():
        m = build_model(kind, Config())
        add_cohort(m, kind, np.zeros(1))
        for arm in arms.values():
            for t in m.transitions_list:
                if t.source in arm.compartments:
                    assert t.target in arm.compartments, (kind, t.source, t.target)
