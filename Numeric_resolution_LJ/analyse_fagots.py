import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle
from matplotlib.animation import FuncAnimation
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from simu_fagots import L, R, a, N


def paires_voisines(X):
    return cKDTree(X, boxsize=L).query_pairs(2 * a + 0.1, output_type="ndarray")


def vecteurs(X, paires):
    dr = X[paires[:, 1]] - X[paires[:, 0]]
    return dr - L * np.round(dr / L)


def g_de_r(X, r_max=12, n_bins=120):
    paires = cKDTree(X, boxsize=L).query_pairs(r_max, output_type="ndarray")
    d = np.linalg.norm(vecteurs(X, paires), axis=1)
    h, b = np.histogram(d, bins=n_bins, range=(0, r_max))
    r = 0.5 * (b[1:] + b[:-1])
    anneau = np.pi * (b[1:]**2 - b[:-1]**2)
    return r, 2 * h / (N * (N / L**2) * anneau)


def plus_proche_voisin(X):
    d, _ = cKDTree(X, boxsize=L).query(X, k=2)
    return d[:, 1]


def angles_entre_liens(X):
    paires = paires_voisines(X)
    ang = np.arctan2(*vecteurs(X, paires).T[::-1])
    liens = [[] for _ in range(N)]
    for (i, j), t in zip(paires, ang):
        liens[i].append(t)
        liens[j].append(t + np.pi)
    res = []
    for l in liens:
        for m in range(len(l)):
            for n in range(m + 1, len(l)):
                res.append(abs((l[m] - l[n] + np.pi) % (2 * np.pi) - np.pi))
    return np.degrees(res)


def plus_gros_agregat(X):
    paires = paires_voisines(X)
    A = coo_matrix((np.ones(len(paires)), (paires[:, 0], paires[:, 1])), shape=(N, N))
    _, lab = connected_components(A, directed=False)
    return np.bincount(lab).max() / N


def dessiner(ax, X, titre):
    ax.add_collection(PatchCollection([Circle(c, R) for c in X], fc="tab:green", ec="k", lw=0.3))
    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(titre)


if __name__ == "__main__":
    data = np.load("traj.npz")
    temps, traj = data["temps"], data["traj"]
    idx = [0, len(temps) // 10, len(temps) // 3, len(temps) - 1]

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    for ax, k in zip(axes, [idx[0], idx[2], idx[3]]):
        dessiner(ax, traj[k], f"t = {temps[k]:.0f}")
    fig.tight_layout()
    fig.savefig("fig_instantanes.png", dpi=150)

    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(16, 4.5))
    for n, k in enumerate(idx):
        c = plt.cm.viridis(n / (len(idx) - 1))
        a1.plot(*g_de_r(traj[k]), color=c, label=f"t = {temps[k]:.0f}")
        a2.hist(plus_proche_voisin(traj[k]), bins=40, range=(1.5, 6), density=True,
                histtype="step", lw=1.8, color=c, label=f"t = {temps[k]:.0f}")
        a3.hist(angles_entre_liens(traj[k]), bins=36, range=(0, 180), density=True,
                histtype="step", lw=1.8, color=c, label=f"t = {temps[k]:.0f}")
    a1.set_xlabel("r / R")
    a1.set_ylabel("g(r)")
    a2.set_xlabel("distance au plus proche voisin / R")
    a3.set_xlabel("angle entre deux liens (°)")
    for v in (60, 120, 180):
        a3.axvline(v, color="0.6", ls=":")
    for ax in (a1, a2, a3):
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig("fig_distances_angles.png", dpi=150)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    a1.plot(temps, [plus_gros_agregat(X) for X in traj], label="plus gros agrégat / N")
    a1.set_ylim(0, 1)
    a1.legend(frameon=False)
    a2.plot(temps, [2 * len(paires_voisines(X)) / N for X in traj], label="voisins au contact")
    a2.plot(temps, [plus_proche_voisin(X).mean() for X in traj], label="⟨plus proche voisin⟩ / R")
    a2.legend(frameon=False)
    for ax in (a1, a2):
        ax.set_xlabel("t")
    fig.tight_layout()
    fig.savefig("fig_indicateurs.png", dpi=150)

    fig, ax = plt.subplots(figsize=(6, 6))

    def maj(k):
        ax.clear()
        dessiner(ax, traj[k], f"t = {temps[k]:.0f}")

    FuncAnimation(fig, maj, frames=len(temps), interval=70).save("anim.gif", writer="pillow", fps=15, dpi=80)
