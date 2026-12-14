import numpy as np
import matplotlib.pyplot as plt

## Effet de R : 
R = np.arange(0.4, 2.2, 0.2)
D = np.zeros((9, 49, 40000//5))
a=0
for R_i in R : 
    data = np.load(f"Sim_data/R_study/R_{R_i:.1f}_simu.dat.npy")
    r = data[:,:2,:]
    N = r.shape[0]
    
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            d_i = d_i[d_i>0]
            D[a, i, t//5] = np.min(d_i)
    a+=1

np.save("System_distance/R_effect.npy", D)

## Effet de Rg : 

R = 1
Rg = np.arange(0.2, 1.1, 0.1)
D = np.zeros((9, 49, 40000//5))
a=0
for Rg_i in Rg : 
    data = np.load(f"Sim_data/Rg_study/Rg_{Rg_i:.1f}_simu.dat.npy")
    r = data[:,:2,:]
    N = r.shape[0]
    
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            d_i = d_i[d_i>0]
            D[a, i, t//5] = np.min(d_i)
    a+=1

np.save("System_distance/Rg_effect.npy", D)

## Effet de n : 
R = 1
n = np.array([2, 10, 20, 50, 100, 200, 500])   
D = np.zeros((7, 49, 40000//5))
a=0
for n_i in n : 
    data = np.load(f"Sim_data/n_study/n_{n_i:.1f}_simu.dat.npy")
    r = data[:,:2,:]
    N = r.shape[0]
    
    for t in range(0, r.shape[2], 5):
        r_t = r[:, :, t]
        for i in range(N) : 
            d_i = np.linalg.norm(r_t-np.ones_like(r_t)*r_t[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
            d_i = d_i[d_i>0]
            D[a, i, t//5] = np.min(d_i)
    a+=1

np.save("System_distance/n_effect.npy", D)