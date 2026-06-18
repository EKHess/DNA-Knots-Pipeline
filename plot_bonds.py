from matplotlib import pyplot as plt
import pandas as pd
import numpy as np
import os

pwd = os.getcwd().split("/")[-1]

data = pd.read_csv("megan_sim_bonds.dat",
                   sep=r'\s+')
data.columns = ['step', 'h_bonds']

steps, h_bonds = np.array(data.step), np.array(data.h_bonds)
min_hbond_step = np.argmin(h_bonds)
min_hbond = np.min(h_bonds)
print(f"Lowest no. h_bonds (n={min_hbond}) at step: {steps[min_hbond_step]}")

plt.figure(figsize=(10,2))
plt.plot(data.step, data.h_bonds)
plt.title(f"H Bonds vs. Integration Step ({pwd})")
plt.xlabel("Integration Step")
plt.ylabel("No. H Bonds in Helices")
plt.savefig("megan_sim_h_bonds.png", bbox_inches='tight', dpi=300)

