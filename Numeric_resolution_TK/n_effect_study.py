### Import de toutes les fonctions
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from Animation_fonction import make_animation
from Fonctions import *

##s Parameters :

N_bact = 7             # Nombre de bactéries = NxN
N_step = 40000           # Nombre de pas de temps
dt = 0.05             # Pas de temps

R = 1.0             # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = np.array([2, 10, 20, 50, 100, 200, 500])                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion
gamma = 50               # Viscosité du milieu

### Partie de résolution

for n_i in n : 
    simu = resolution(N_bact, N_step, dt=dt, n=n_i, kbT=kbT, R=R, Rg=Rg, k=k, gamma=gamma)
    print('n=', n_i, 'Done')
    np.save(f"Sim_data/n_study/n_{n_i:.1f}_simu.dat", simu)