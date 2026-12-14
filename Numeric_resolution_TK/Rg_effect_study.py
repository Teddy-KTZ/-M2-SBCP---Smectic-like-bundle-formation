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

R = 1              # Rayon des bactéries
Rg = np.arange(0.2, 1.1, 0.1)                # Rayon de gyration
n = 30                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion
gamma = 50               # Viscosité du milieu

### Partie de résolution

for Rg_i in Rg : 
    simu = resolution(N_bact, N_step, dt=dt, n=n, kbT=kbT, R=R, Rg=Rg_i, k=k, gamma=gamma)
    #make_animation(simu, "test.mp4", R=R_i, nSec=5, fps=100)
    print('Rg=', Rg_i, 'Done')
    np.save(f"Sim_data/Rg_study/Rg_{Rg_i:.1f}_simu.dat", simu)