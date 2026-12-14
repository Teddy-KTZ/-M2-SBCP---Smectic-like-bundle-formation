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

R = np.arange(0.4, 2.2, 0.2)                 # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = 30                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion
gamma = 50               # Viscosité du milieu

### Partie de résolution

for R_i in R : 
    simu = resolution(N_bact, N_step, dt=dt, n=n, kbT=kbT, R=R_i, Rg=Rg, k=k, gamma=gamma)
    #make_animation(simu, "test.mp4", R=R_i, nSec=5, fps=100)
    print('R=', R_i, 'Done')
    np.save(f"Sim_data/R_study/R_{R_i:.1f}_simu.dat", simu)