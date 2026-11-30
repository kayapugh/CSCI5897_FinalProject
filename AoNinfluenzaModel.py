#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 24 12:11:39 2026

The way I programmed this is probably horrifying to someone in comp sci. Please
dont' judge too hard, I am but a lowly applied mathematician who messes around
with the code haphazardly until it works. Computational efficiency is none of 
my business.

Install from conda: conda install -c conda-forge epydemix

@author: mckayapugh
"""

from datetime import datetime, timedelta

from epydemix import EpiModel
from epydemix.visualization import plot_quantiles

from epydemix import load_predefined_model
from epydemix.utils import convert_to_2Darray, compute_simulation_dates
from epydemix.population import load_epydemix_population

import numpy as np
from scipy.stats import norm
import matplotlib.pyplot as plt
from seed import SEED


#### Paper's parameters 
"""
R = 1.46
Incubation period = 1.5 days (1/sigma)
Infectious period = 5 days mild, 3 days severe/asymptomatic (1/gamma)
Asx prop: 50% [35%, 65%]
Asx reduction ratio: 50% [35%, 65%]

VE = 60%
Immunity waning rate = 0.56% per day   
   --> average immunity duration 6mo 
N = 4,000 (2,000 per group)

Trial:
4k participants recruited over 4 weeks (3-4 per day)
"""

gamma_val = 1 / 3
beta_val = (1.46 * gamma_val) / 0.75

model = EpiModel(
    name="RCT AoN Model",
    compartments=["S", "E", "I", "A", "R", # general population
                  "Sp","Ep", "Ip", "PI", "Ap", "PA",# Placebo arm
                  "Svf", "Evf", "Ivf", "VI",  # Vaccine arm: failure 
                  "V", "Sv", "Ev", "Iv", "Av", "VA"  # Vaccine arm: success
                  ],
    parameters={"beta": beta_val,
                "beta_a": beta_val*0.5,
                "gamma": gamma_val,
                "sigma": 0.666,
                "w": 0.0056,
                "VE": 0.6
                }
)

### Initial conditions:
N = model.population.Nk[0]
s0 = 0.9999
i0 = 0.0001

## Set up recruitment rate parameter: recruit 0.08% of the population over 4 weeks
# Simulation start/end dates
start = "2024-01-01"
end = "2024-09-01"

# Initialize recruitment_rate to 0 for the baseline peak-finding pass
all_dates = compute_simulation_dates(start_date=start, end_date=end)
model.add_parameter(parameter_name="recruitment_rate", value=[0] * len(all_dates))

### Add transitions: 

# -- General population
# Trial recruitment
model.add_transition(source="S", target="Sp", params="1/2*recruitment_rate", kind="spontaneous")
model.add_transition(source="S", target="Svf", params="1/2*(1-VE)*recruitment_rate", kind="spontaneous")
model.add_transition(source="S", target="V", params="1/2*VE*recruitment_rate", kind="spontaneous")
# Transmissions: Infectious compartments
model.add_transition(source="S", target="E", params=("beta", "I"), kind="mediated") 
model.add_transition(source="S", target="E", params=("beta", "Ip"), kind="mediated") 
model.add_transition(source="S", target="E", params=("beta", "Ivf"), kind="mediated") 
model.add_transition(source="S", target="E", params=("beta", "Iv"), kind="mediated") 
# Transmissions: Asymptomatic compartment
model.add_transition(source="S", target="E", params=("beta_a", "A"), kind="mediated")
model.add_transition(source="S", target="E", params=("beta_a", "Ap"), kind="mediated")
model.add_transition(source="S", target="E", params=("beta_a", "Av"), kind="mediated")
# Latent transitions
model.add_transition(source="E", target="I", params="0.5*sigma", kind="spontaneous")
model.add_transition(source="E", target="A", params="0.5*sigma", kind="spontaneous")
# Recoveries
model.add_transition(source="I", target="R", params="gamma", kind="spontaneous") 
model.add_transition(source="A", target="R", params="gamma", kind="spontaneous")

  
# -- Placebo arm
# Transmissions: Infectious compartments
model.add_transition(source="Sp", target="Ep", params=("beta", "I"), kind="mediated") 
model.add_transition(source="Sp", target="Ep", params=("beta", "Ip"), kind="mediated") 
model.add_transition(source="Sp", target="Ep", params=("beta", "Ivf"), kind="mediated") 
model.add_transition(source="Sp", target="Ep", params=("beta", "Iv"), kind="mediated") 
# Transmissions: Asymptomatic compartments
model.add_transition(source="Sp", target="Ep", params=("beta_a", "A"), kind="mediated")
model.add_transition(source="Sp", target="Ep", params=("beta_a", "Ap"), kind="mediated")
model.add_transition(source="Sp", target="Ep", params=("beta_a", "Av"), kind="mediated")
# Latent transitions
model.add_transition(source="Ep", target="Ip", params="0.5*sigma", kind="spontaneous")
model.add_transition(source="Ep", target="Ap", params="0.5*sigma", kind="spontaneous")
# Recoveries
model.add_transition(source="Ip", target="PI", params="gamma", kind="spontaneous")
model.add_transition(source="Ap", target="PA", params="gamma", kind="spontaneous")

# -- Vaccine arm, failure
# Transmissions: Infectious compartments
model.add_transition(source="Svf", target="Evf", params=("beta", "I"), kind="mediated") 
model.add_transition(source="Svf", target="Evf", params=("beta", "Ip"), kind="mediated") 
model.add_transition(source="Svf", target="Evf", params=("beta", "Ivf"), kind="mediated") 
model.add_transition(source="Svf", target="Evf", params=("beta", "Iv"), kind="mediated") 
# Transmissions: Asymptomatic compartments
model.add_transition(source="Svf", target="Evf", params=("beta_a", "A"), kind="mediated")
model.add_transition(source="Svf", target="Evf", params=("beta_a", "Ap"), kind="mediated")
model.add_transition(source="Svf", target="Evf", params=("beta_a", "Av"), kind="mediated")
# Latent transitions
model.add_transition(source="Evf", target="Ivf", params="0.5*sigma", kind="spontaneous")
model.add_transition(source="Evf", target="Av", params="0.5*sigma", kind="spontaneous")
# Recoveries
model.add_transition(source="Ivf", target="VI", params="gamma", kind="spontaneous") 

# -- Vaccine arm, success
# Waning immunity
model.add_transition(source="V", target="Sv", params=("w"), kind="spontaneous") 
# Transmissions: Infectious compartments
model.add_transition(source="Sv", target="Ev", params=("beta", "I"), kind="mediated") 
model.add_transition(source="Sv", target="Ev", params=("beta", "Ip"), kind="mediated") 
model.add_transition(source="Sv", target="Ev", params=("beta", "Ivf"), kind="mediated") 
model.add_transition(source="Sv", target="Ev", params=("beta", "Iv"), kind="mediated") 
# Transmissions: Asymptomatic compartments
model.add_transition(source="Sv", target="Ev", params=("beta_a", "A"), kind="mediated")
model.add_transition(source="Sv", target="Ev", params=("beta_a", "Ap"), kind="mediated")
model.add_transition(source="Sv", target="Ev", params=("beta_a", "Av"), kind="mediated")
# Latent transitions
model.add_transition(source="Ev", target="Iv", params="0.5*sigma", kind="spontaneous")
model.add_transition(source="Ev", target="Av", params="0.5*sigma", kind="spontaneous")
# Recoveries
model.add_transition(source="Iv", target="VI", params="gamma", kind="spontaneous")
model.add_transition(source="Av", target="VA", params="gamma", kind="spontaneous")

## Run baseline pass (no recruitment) to find epidemic peak day
base_results = model.run_simulations(
    initial_conditions_dict={"S": s0*N, "I": i0*N},
    start_date=start,
    end_date=end,
    Nsim=50,
    rng=SEED,
)
base_med = base_results.get_quantiles_compartments()
base_med = base_med[base_med['quantile'] == 0.5].reset_index(drop=True)

daily_incidence = -base_med['S_total'].diff()
peak_day = int(daily_incidence.idxmax())
print(f"Epidemic peak (daily incidence) occurs on Day {peak_day}")

## Set trial timing relative to peak: -0.10 (-10%), 0.0 (Base/Peak), +0.10 (+10%)
timing_shift = 0  # Change this to the desired RCT shift
trial_start_day = round(peak_day * (1 + timing_shift))

start_dt = datetime.strptime(start, "%Y-%m-%d")
rec_period = 7 * 2   # 2 weeks (14 days)
follow_up_weeks = 4  # 2, 4, 8, or 12 weeks

rec_start_dt = start_dt + timedelta(days=trial_start_day)
rec_end_dt = rec_start_dt + timedelta(days=rec_period - 1)  # 14 days inclusive

rec_start = rec_start_dt.strftime("%Y-%m-%d")
rec_end = rec_end_dt.strftime("%Y-%m-%d")
print(f"Trial timing ({timing_shift:+.0%}): Day {trial_start_day} ({rec_start} to {rec_end})")

## Build shifted recruitment_rate scaled to remaining susceptibles at trial start
pre_rec = compute_simulation_dates(start_date=start, end_date=rec_start)
post_rec = compute_simulation_dates(start_date=rec_end, end_date=end)

S_at_start = base_med.loc[trial_start_day, 'S_total']
rec_rate = 4000 / S_at_start / rec_period
recruitment = [0]*(len(pre_rec)-1) + [rec_rate]*rec_period + [0]*(len(post_rec)-1)

model.add_parameter(parameter_name="recruitment_rate", value=recruitment)

## Run main simulations with RCT recruitment
results = model.run_simulations(
    initial_conditions_dict={"S": s0*N, "I": i0*N},
    start_date=start,
    end_date=end,
    Nsim=100,
    rng=SEED,
)

# Extract and plot quantiles of compartment counts
df_quantiles = results.get_quantiles_compartments()
plot_quantiles(df_quantiles, columns=[ "S_total", "E_total", "A_total","I_total","R_total"], ax=plt.subplots(figsize=(10, 4), dpi=100)[1], legend_loc="center left") # gen pop
plot_quantiles(df_quantiles, columns=["E_total", "A_total","I_total",], ax=plt.subplots(figsize=(10, 4), dpi=100)[1]) # Gen pop infections
plot_quantiles(df_quantiles, columns=[ "Sp_total", "Ep_total", "Ip_total","PI_total"], ax=plt.subplots(figsize=(10, 4), dpi=100)[1]) # placebo arm
plot_quantiles(df_quantiles, columns=["Sv_total", "Ev_total", "Iv_total","VI_total", "V_total",], ax=plt.subplots(figsize=(10, 4), dpi=100)[1]) # vaccine arm


## Compute VE estimate at the end of the follow-up window
eval_date = (datetime.strptime(rec_end, "%Y-%m-%d") + timedelta(weeks=follow_up_weeks)).strftime("%Y-%m-%d")
dfq = df_quantiles
finals = dfq[(dfq['date'] == eval_date + " 00:00:00") & (dfq['quantile'] == 0.5)] # Median compartment count at follow-up end

# Include active symptomatic infections (Ip, Iv, Ivf) and divide by each arm's total enrolled (pi_0, pi_1)
placebo_cases = finals['PI_total'] + finals['Ip_total']
placebo_total = (finals['Sp_total'] + finals['Ep_total'] + finals['Ip_total'] +
                 finals['PI_total'] + finals['Ap_total'] + finals['PA_total'])
pi_0 = placebo_cases / placebo_total

vaccine_cases = finals['VI_total'] + finals['Iv_total'] + finals['Ivf_total']
vaccine_total = (finals['V_total'] + finals['Sv_total'] + finals['Ev_total'] +
                 finals['Iv_total'] + finals['Svf_total'] + finals['Evf_total'] +
                 finals['Ivf_total'] + finals['VI_total'] + finals['Av_total'] + finals['VA_total'])
pi_1 = vaccine_cases / vaccine_total

VEhat = 1 - (pi_1 / pi_0) # 1 - (vaccine arm infection proportion)/(placebo arm infection proportion)

# Extract scalar values from the 1-row DataFrame slice
p0 = pi_0.iloc[0]
p1 = pi_1.iloc[0]
n0 = placebo_total.iloc[0]
n1 = vaccine_total.iloc[0]
ve_est = VEhat.iloc[0]

# Critical Z-values (alpha = 0.05 two-sided, target power = 90%)
z_alpha = norm.ppf(1 - 0.05 / 2)   # ~1.96
z_beta_target = norm.ppf(0.90)     # ~1.28

# Required sample size per arm (and total) for 90% power (Kim et al. formula)
n_req_per_arm = ((z_alpha + z_beta_target) ** 2) * (p0 * (1 - p0) + p1 * (1 - p1)) / ((p0 - p1) ** 2)
n_req_total = 2 * n_req_per_arm

print(f"VE estimate:                {ve_est * 100:.2f}%")
print(f"Enrolled (placebo/vaccine): {n0:.0f} / {n1:.0f} (total: {n0 + n1:.0f})")
print(f"Required sample size (90%): {n_req_per_arm:.0f} per arm (total: {n_req_total:.0f})")

plt.show()  # plot_quantiles never shows figures itself


''' Plots!
plot_quantiles(df_quantiles, columns=[ "Svf_total", "Evf_total", "Ivf_total","VI_total"]) # Plot just gen pop
plot_quantiles(df_quantiles, columns=[ "V_total","Sv_total", "Ev_total", "Iv_total","VI_total"]) # Plot just gen pop

plot_quantiles(df_quantiles, columns=["Ep_total", "Ip_total"]) # Plot just gen pop
plot_quantiles(df_quantiles, columns=["Evf_total", "Ivf_total"]) # Plot just gen pop
plot_quantiles(df_quantiles, columns=["Ev_total", "Iv_total"]) # Plot just gen pop



plot_quantiles(df_quantiles, columns=[ "Ip_total", "Ivf_total", "Iv_total"]) # Plot trial infection compartments
plot_quantiles(df_quantiles, columns=[ "PI_total", "VI_total"]) # Cumulative infections by arm
plot_quantiles(df_quantiles, columns=[ "Sp_total", "Svf_total", "V_total"]) # Plot trial infection compartments

plot_quantiles(df_quantiles, columns=[ "E_total", "A_total","I_total"]) # Plot just gen pop
'''

