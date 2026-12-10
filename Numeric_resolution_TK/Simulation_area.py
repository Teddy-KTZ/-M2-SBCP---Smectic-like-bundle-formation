### Import de toutes les fonctions
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from Animation_fonction import make_animation
from Fonctions import *

##s Parameters :

N_bact = 10             # Nombre de bactéries = NxN
N_step = 5000           # Nombre de pas de temps
dt = 0.001              # Pas de temps

R = 1.0                 # Rayon des bactéries
Rg = 0.2                # Rayon de gyration
n = 100                 # Concentration en agent déplitant
kbT = 1                 # Unité d'énergie thermique
k = 0.0001              # Raideur du potentiel de répultion
gamma = 1               # Viscosité du milieu

### Partie de résolution

simu = resolution(N_bact, N_step, dt, n, kbT, R, Rg, k, gamma)
#make_animation(simu, "test.mp4", R=R, nSec=20, fps=100)
print('Done')
np.save("out.npy", simu)
