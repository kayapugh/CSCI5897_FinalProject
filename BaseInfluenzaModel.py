
from epydemix import EpiModel
from epydemix.visualization import plot_quantiles

from epydemix import load_predefined_model
from epydemix.utils import convert_to_2Darray, compute_simulation_dates
from epydemix.population import load_epydemix_population
from epydemix.population import Population

import numpy as np
import matplotlib.pyplot as plt
from seed import SEED


#### Paper's parameters 
"""
R = 1.46
Incubation period = 1.5 days (1/sigma)
Infectious period = 3 days (1/gamma)
Asx prop: 50% [35%, 65%]
Asx reduction ratio: 50% [35%, 65%]

VE = 60%
Immunity waning rate = 0.56% per day   
   --> average immunity duration 6mo 
N = 4,000 (2,000 per group)

Trial:
4k participants recruited over 4 weeks (3-4 per day)
"""

model = EpiModel(
    name="Base Model",
    compartments=["S", "E", "I", "A", "R", # general population
                  ],
    parameters={"beta": 0.486, 
                "beta_a": 0.486*0.5,
                "gamma": 0.33,
                "sigma": 0.666
                })

# Timeframe
start = "2024-01-01"
end = "2024-9-01"
timeperiod = compute_simulation_dates(start_date=start, end_date=end)


### Initial conditions:
N = model.population.Nk[0]
s0 = 0.9999
i0 = 0.0001


# Transmissions: Infectious compartments
model.add_transition(source="S", target="E", params=("beta", "I"), kind="mediated") 
# Transmissions: Asymptomatic compartment
model.add_transition(source="S", target="E", params=("beta_a", "A"), kind="mediated")
# Latent transitions
model.add_transition(source="E", target="I", params="sigma", kind="spontaneous")
model.add_transition(source="E", target="A", params="sigma", kind="spontaneous")
# Recoveries
model.add_transition(source="I", target="R", params="gamma", kind="spontaneous") 
model.add_transition(source="A", target="R", params="gamma", kind="spontaneous")


## Run simulations
results = model.run_simulations(
    initial_conditions_dict={"S": s0*N, "I": i0*N},
    start_date= start,
    end_date= end,
    Nsim=100,
    rng=SEED,
)

# Extract and plot quantiles of compartment counts
df_quantiles = results.get_quantiles_compartments()
# plot_quantiles defaults to 300 dpi, too big for a screen window, so pass our own axes
_, ax = plt.subplots(figsize=(10, 4), dpi=100)
plot_quantiles(df_quantiles, columns=[ "S_total", "E_total", "A_total","I_total","R_total"], ax=ax, legend_loc="center left") 
_, ax = plt.subplots(figsize=(10, 4), dpi=100)
plot_quantiles(df_quantiles, columns=["E_total", "A_total","I_total",], ax=ax) # Plot just gen pop
plt.show()
