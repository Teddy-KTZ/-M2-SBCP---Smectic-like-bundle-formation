
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.animation import FuncAnimation

# Paramètres physiques
kBT = 4.1e-3            # pN*µm
eta = 0.89e-3           # Pa*s = pN*s/µm²  (eau à 25 °C)
R = 1.0                 # rayon d'une bactérie (µm)
kr = 100.0              # raideur de Hertz (pN)
Rd = 0.01               # rayon du déplétant (µm)
Pi0 = 1e4               # pression osmotique des déplétants (pN/µm² = Pa)

gamma = 6 * np.pi * eta * R     # ≈ 0,017 pN*s/µm
D0 = kBT / gamma                # ≈ 0,24 µm²/s
F_dep = Pi0 * np.pi * Rd**2     # déplétion constante 

#Paramètres numériques
N = 30                  # nombre de bactéries
L = 20.0                # côté de la boîte (µm)
dt = 5e-4               # pas de temps (s)
rng = np.random.default_rng(0)


def distance(xi, yi, xj, yj):
    """Vecteur de i vers j et distance """
    dx = xj - xi
    dy = yj - yi
    dx -= L * round(dx / L)
    dy -= L * round(dy / L)
    return dx, dy, np.sqrt(dx**2 + dy**2)


def positions_initiales():
    """Tirage aléatoire en rejetant tout recouvrement."""
    r = np.zeros((N, 2))
    n = 0
    while n < N:
        x, y = rng.uniform(0, L, 2)
        libre = True
        for j in range(n):
            dx, dy, d = distance(x, y, r[j, 0], r[j, 1])
            if d < 2 * R:
                libre = False
        if libre:
            r[n] = [x, y]
            n += 1
    return r


def forces(r):
    """Force totale exercée sur chaque bactérie par toutes les autres."""
    F = np.zeros((N, 2))
    for i in range(N):
        for j in range(N):
            if i != j:
                dx, dy, d = distance(r[i, 0], r[i, 1], r[j, 0], r[j, 1])
                ex = dx / d
                ey = dy / d

                f = 0.0                    
                if d < 2 * R:
                    f = (-kr * (1 - d / (2 * R)) ** 1.5)
                elif d < 2 * R + 2 * Rd:
                    f = F_dep

                F[i, 0] += f * ex
                F[i, 1] += f * ey
                F[j, 0] -= f * ex
                F[j, 1] -= f * ey
    return F


def pas_euler(r):
    """r(t+dt) = r(t) + dt/γ · F + sqrt(2 D0 dt) · η"""
    r = r + dt / gamma * forces(r) + np.sqrt(2 * D0 * dt) * rng.standard_normal((N, 2))
    return r % L




#Animation

if __name__ == "__main__":
    r = positions_initiales()
    pas_par_image = 100                        

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")

    disques = []
    for i in range(N):
        disques.append(ax.add_patch(Circle(r[i], R, fc="tab:green", ec="k")))
    titre = ax.set_title("")

    def maj(k):
        global r
        for _ in range(pas_par_image):
            r = pas_euler(r)
        for i in range(N):
            disques[i].set_center(r[i])
        titre.set_text(f"t = {(k + 1) * pas_par_image * dt:.1f} s   ")
                       
        return disques + [titre]

    anim = FuncAnimation(fig, maj, frames=200, interval=30)
    plt.show()