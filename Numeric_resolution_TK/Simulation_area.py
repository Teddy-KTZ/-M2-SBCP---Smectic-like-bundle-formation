### Import de toutes les fonctions
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from Animation_fonction import make_animation
from Fonctions import *

##s Parameters :

N_bact = 7             # Nombre de bactéries = NxN
N_step = 50000           # Nombre de pas de temps
dt = 0.05             # Pas de temps

R = 0.8            # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = 100                 # Concentration en agent déplitant
kbT = 0.01                 # Unité d'énergie thermique
k = 10**-9           # Raideur du potentiel de répultion

gamma = 50               # Viscosité du milieu

### Partie de résolution
 
simu = resolution(N_bact, N_step, dt=dt, n=n, kbT=kbT, R=R, Rg=Rg, k=k, gamma=gamma)
make_animation(simu, "test.mp4", R=R, nSec=30, fps=200)
print('R=', R, 'Done')
