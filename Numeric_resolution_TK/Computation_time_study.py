### Import de toutes les fonctions
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from Animation_fonction import make_animation
from Fonctions import *
import time as time

## Parameters :

N_bact = np.arange(2, 11, 1)             # Nombre de bactéries = NxN
N_step = 5000           # Nombre de pas de temps
dt = 0.001              # Pas de temps

R = 1                 # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = 10                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion
gamma = 1               # Viscosité du milieu

### Partie de résolution

computation_time = np.zeros((5,9))
for i in range(5):
    a = 0
    for N_i in N_bact : 

        t_start = time.time()
        simu = resolution(N_i, N_step, dt=dt, n=n, kbT=kbT, R=R, Rg=Rg, k=k, gamma=gamma)
        t_stop = time.time()
        print(N_i, "Bacteria : Done")
        computation_time[i,a] = t_stop - t_start
        a += 1

np.save("Computation_time/N_bact_data.npy", computation_time)

## Parameters :

N_bact = 4             # Nombre de bactéries = NxN
N_step = np.arange(500, 10200, 200)           # Nombre de pas de temps
dt = 0.001              # Pas de temps

R = 1                 # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = 10                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion
gamma = 1               # Viscosité du milieu

### Partie de résolution

computation_time = np.zeros((5,N_step.shape[0]))

for i in range(5):
    a = 0
    for N_i in N_step : 
        t_start = time.time()
        simu = resolution(N_bact, N_i, dt=dt, n=n, kbT=kbT, R=R, Rg=Rg, k=k, gamma=gamma)
        t_stop = time.time()
        print(N_i, "Steps : Done")
        computation_time[i,a] = t_stop - t_start
        a += 1

np.save("Computation_time/N_step_data.npy", computation_time)