import numpy as np
import matplotlib.pyplot as plt

def aire_contact(d, R, Rg):
    2*R**2*np.arccos(d/(2*R)) - (d/2)*np.sqrt(4*R**2 - d**2)


def energie_ij(d, n, kbT, R, Rg, k):
    """

    ***
    Paramètres : 
        r1 :    np.array du type [x,y] : Position i (taille 1x2)
        r2 :    np.array du type [x,y] : Position j (taille 1x2)
        n :     float : Concentration en agent déplitant
        kbT :   float : unité d'énergie thermique
        R :     float : Rayon des bactéries (sphères)
        Rg :    float : Rayon de gyration (rayon des particules déplitantes)
        k :     float : "raideur" de potentiel de répulsion

    ***
    Sortie : 
        [fx, fy] : np.array : force exercée de j sur i (taille 1x2)
    """
    if d<2*(R+Rg) :
        return - n*kbT*np.sqrt(4*(R+Rg)**2 - d**2)            # Potentiel de répulsion ~1/r^12
    else : 
        return 0 


## Etude de l'influence de R : 

R = np.arange(0.4, 2.2, 0.2)
Rg= 0.2
E = np.zeros((9, 49, 40000//5))
n = 30
a = 0

for R_i in R :
    data = np.load(f"Sim_data/R_study/R_{R_i:.1f}_simu.dat.npy")
    r = data[:, :2, :]
    N = r.shape[0]
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            for j in range(N):
                if j==i : 
                    pass                                           # On passe l'intéraction de la bactérie sur elle même
                elif d_i[j]<2*(R_i+Rg) :
                    E[a,i,t//5] += energie_ij(d_i[j], n, 0.01, R_i, Rg, 1)  # Calcul d'une force (déplétion/répulsion) si à proximité et sommation
                else : 
                    pass
    a+=1

np.save("System_energy/R_effect.npy", E)

## Etude de l'influence de Rg : 

R = 1
Rg = np.arange(0.2, 1.1, 0.1)
E = np.zeros((9, 49, 40000//5))
n= 30
a=0
for Rg_i in Rg :
    data = np.load(f"Sim_data/Rg_study/Rg_{Rg_i:.1f}_simu.dat.npy")
    r = data[:, :2, :]
    N = r.shape[0]
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            for j in range(N):
                if j==i : 
                    pass                                           # On passe l'intéraction de la bactérie sur elle même
                elif d_i[j]<2*(R+Rg_i) :
                    E[a,i,t//5] += energie_ij(d_i[j], 30, 0.01, R, Rg_i, 1)  # Calcul d'une force (déplétion/répulsion) si à proximité et sommation
                else : 
                    pass
    a+=1

np.save("System_energy/Rg_effect.npy", E)

## Etude de l'influence de n : 

R = 1
Rg = 0.2
E = np.zeros((7, 49, 40000//5))
n = np.array([2, 10, 20, 50, 100, 200, 500])    
a=0
for n_i in n :
    data = np.load(f"Sim_data/n_study/n_{n_i:.1f}_simu.dat.npy")
    r = data[:, :2, :]
    N = r.shape[0]
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            for j in range(N):
                if j==i : 
                    pass                                           # On passe l'intéraction de la bactérie sur elle même
                elif d_i[j]<2*(R+Rg) :
                    E[a,i,t//5] += energie_ij(d_i[j], n_i, 0.01, R, Rg, 1)  # Calcul d'une force (déplétion/répulsion) si à proximité et sommation
                else : 
                    pass
    a+=1

np.save("System_energy/n_effect.npy", E)