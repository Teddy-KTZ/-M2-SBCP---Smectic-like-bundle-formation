import numpy as np
from scipy.spatial import cKDTree

N = 300
phi = 0.30
R = 1.0
Rd = 0.15
eps = 4.0
k_rep = 500.0
kBT = 1.0
gamma = 1.0
dt = 2e-4
t_max = 100.0
n_sauvegardes = 101

L = np.sqrt(N * np.pi * R**2 / phi)
a = R + Rd


def aire_recouvrement(d):
    d = np.minimum(d, 2 * a)
    return 2 * a**2 * np.arccos(d / (2 * a)) - 0.5 * d * np.sqrt(4 * a**2 - d**2)


Pi = eps * kBT / aire_recouvrement(2 * R)


def positions_initiales(rng):
    X = np.zeros((N, 2))
    n = 0
    while n < N:
        x = rng.uniform(0, L, 2)
        dr = X[:n] - x
        dr -= L * np.round(dr / L)
        if np.all(np.linalg.norm(dr, axis=1) > 2 * R * 1.05):
            X[n] = x
            n += 1
    return X


def forces(X):
    paires = cKDTree(X, boxsize=L).query_pairs(2 * a, output_type="ndarray")
    i, j = paires[:, 0], paires[:, 1]
    dr = X[j] - X[i]
    dr -= L * np.round(dr / L)
    d = np.linalg.norm(dr, axis=1)
    f = Pi * np.sqrt(4 * a**2 - d**2)
    f[d < 2 * R] -= k_rep * (2 * R - d[d < 2 * R])
    fij = (f / d)[:, None] * dr
    F = np.zeros_like(X)
    np.add.at(F, i, fij)
    np.add.at(F, j, -fij)
    return F


def simuler(graine=0):
    rng = np.random.default_rng(graine)
    X = positions_initiales(rng)
    n_pas = int(t_max / dt)
    pas_sauv = np.linspace(0, n_pas, n_sauvegardes).astype(int)
    traj = np.zeros((n_sauvegardes, N, 2))
    bruit = np.sqrt(2 * kBT * dt / gamma)
    k = 0
    for n in range(n_pas + 1):
        if n == pas_sauv[k]:
            traj[k] = X
            k += 1
            if k == n_sauvegardes:
                break
        X = (X + forces(X) / gamma * dt + bruit * rng.standard_normal((N, 2))) % L
    return pas_sauv * dt, traj


if __name__ == "__main__":
    temps, traj = simuler()
    np.savez("traj.npz", temps=temps, traj=traj)
