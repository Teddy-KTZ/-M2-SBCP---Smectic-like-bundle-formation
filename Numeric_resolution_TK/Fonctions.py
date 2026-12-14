# Imports nécessaires aux fonctions
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation


# Définition de la force exercée par la particule j sur la particule i 
# (dans le référenciel de la particule i)
def force_ij(r1, r2, n, kbT, R, Rg, k):
    """
    Retourne la force (fx,fy) que la bactérie j exerce sur la bactérie i
    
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

    d = np.linalg.norm(r1-r2)   # Distance entre les centres de bactéries
    vec_12 = (r2-r1)/d          # Vecteur unitaire
    if d<2*R :
        return - (12*k*(((2*R)**12/((d-1.5*R)**13))) )*vec_12              # Potentiel de répulsion ~1/r^12
    else : 
        return + n*kbT*np.sqrt(4*(R+Rg)**2 - d**2)*vec_12   # Potentiel de déplétion (source : article)

# Sommation de toutes les forces 
def all_force(r, n=1, kbT=1, R=1, Rg=0.2, k=1): 
    """
    Retourne le tableau de la somme des forces exercées sur chaque bactéries    
    ***
    Paramètres : 
        r :     np.array du type [[x1,y1], [x2,y2]] : tableau des positions des bactéries (taille Nx2)
        n :     float : Concentration en agent déplitant
        kbT :   float : unité d'énergie thermique
        R :     float : Rayon des bactéries (sphères)
        Rg :    float : Rayon de gyration (rayon des particules déplitantes)
        k :     float : "raideur" de potentiel de répulsion

    ***
    Sortie : 
        F : np.array : force exercée sur chaques particules i (type [Fx, Fy], taille Nx2)
    """

    N = r.shape[0]
    F = np.zeros(r.shape) # Initialisation de F
    for i in range(N) : 
        d_i = np.linalg.norm(r-np.ones_like(r)*r[i], axis=1)    # Distance de toutes les bactéries à la bactérie i
        for j in range(N):
            if j==i : 
                pass                                            # On passe l'intéraction de la bactérie sur elle même
            elif d_i[j]<2*(R+Rg) :
                F[i] += force_ij(r[i], r[j], n, kbT, R, Rg, k)  # Calcul d'une force (déplétion/répulsion) si à proximité et sommation
            else : 
                pass
    return F

# Actualisation de la position t+1
def time_step_euler(r, dt, n=1, kbT=1, R=1, Rg=0.2, k=1, gamma=1):
    """
    Retourne le tableau des positions au temps t+1 et celui de la somme des forces exercées sur chaque bactéries    
    ***
    Paramètres : 
        r :     np.array du type [[x1,y1], [x2,y2]] : tableau des positions des bactéries (taille Nx2)
        dt :    float : Pas de temps
        n :     float : Concentration en agent déplitant
        kbT :   float : unité d'énergie thermique
        R :     float : Rayon des bactéries (sphères)
        Rg :    float : Rayon de gyration (rayon des particules déplitantes)
        k :     float : "raideur" de potentiel de répulsion
        gamma : float : viscosité du milieu

    ***
    Sortie : 
        r(t+1) : tableau des positions au temps suivant (taille Nx2)
        F : np.array : force exercée sur chaques particules i (type [Fx, Fy], taille Nx2)
    """

    forces = all_force(r, n, kbT, R, Rg, k)                             # Calcul la somme des forces pour chaques bactéries
    noise = np.sqrt(2*kbT*dt/gamma) * np.random.normal(0, 1, r.shape)   # Calcule la contribution du bruit
    return r + forces*dt/gamma + noise, forces                          


# Fonction de résolution de simulation
def resolution(N, Nstep, dt=0.01, n=1, kbT=1, R=1, Rg=0.2, k=1, gamma=1):
    """
    Retourne le tableau des positions et des forces à tout temps pour une simulation de N bactéries à Nstep de temps  
    ***
    Paramètres : 
        N :     integer : Nombre de bactéries par ligne et colonnes 
        Nstep : float :  Nombre de pas de temps considéré
        dt :    float : Pas de temps
        n :     float : Concentration en agent déplitant
        kbT :   float : unité d'énergie thermique
        R :     float : Rayon des bactéries (sphères)
        Rg :    float : Rayon de gyration (rayon des particules déplitantes)
        k :     float : "raideur" de potentiel de répulsion
        gamma : float : viscosité du milieu

    ***
    Sortie : 
        r : np.array du type [[x1,y1], [x2,y2]...] : tableau des positions des bactéries et des forces exercées (taille Nx4)
    """

    #Initialisation de position
    x = np.arange(0, N)*3*R
    y = np.arange(0, N)*3*R
    grid = np.meshgrid(x,y)
    r = np.zeros((N*N, 4, Nstep))
    r[:, :2, 0] = np.array([grid[0], grid[1]]).reshape(2, N*N).T    # Initialisation de r comme [x, y, fx, fy]xN²xNstep

    for t in range(Nstep-1):
        r[:, :2, t+1], r[:, 2:, t]  = time_step_euler(r[:, :2, t], dt, n, kbT=kbT, R=R, Rg=Rg, k=k, gamma=gamma)   # Actualisation de r
        if t % (Nstep//5) == 0 :
            print(t/Nstep*100, "% Done")   # Suivi de la simulation
    return r

