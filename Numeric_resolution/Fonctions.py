import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

def force_ij(r1, r2, n, kbT, R, Rg, k):
    d = np.linalg.norm(r1-r2)
    vec_12 = (r2-r1)/d
    if d<2*R :
        return - (2*k*(d-2*R) + n*kbT*np.sqrt(4*R**2 - d**2))*vec_12
    else : 
        return + n*kbT*np.sqrt(4*(R+Rg)**2 - d**2)*vec_12

def all_force(r, n=1, kbT=1, R=1, Rg=0.2, k=1): 
    N = r.shape[0]
    F = np.zeros(r.shape)
    print("F", F)
    for i in range(2) : 
        d_i = np.linalg.norm(r-np.ones_like(r)*r[i], axis=1)
        print(d_i)
        for j in range(N):
            if j==i : 
                pass
            elif d_i[j]<2*(R+Rg) :
                F[i] += force_ij(r[i], r[j], n, kbT, R, Rg, k) 
            else : 
                pass
    return F

def time_step_euler(r, dt, n=1, kbT=1, R=1, Rg=0.2, k=1, gamma=1):
    forces = all_force(r, n, kbT, R, Rg, k)
    noise = np.sqrt(2*kbT*dt/gamma) * np.random.normal(0, 1, r.shape)
    return r + forces*dt/gamma + noise

def resolution(N, Nstep, dt=0.01, n=1, kbT=1, R=1, Rg=0.2, k=1, gamma=1):
    #Initialisation de position
    x = np.arange(0, N)*4*R
    y = np.arange(0, N)*4*R
    grid = np.meshgrid(x,y)
    r = np.zeros((N*N, 2, Nstep))
    r[:, :, 0] = np.array([grid[0], grid[1]]).reshape(2, N*N).T

    for t in range(Nstep-1):
        r[:, :, t+1] = time_step_euler(r[:, :, t], dt, n)
        print(t, "Step : Done !")

    return r

TEST = resolution(10, 500, dt=0.001, n=1, k=10**6, kbT=1)

print(TEST)


fps = 5 #frame per seconds
nSecond = 20

fig = plt.figure(figsize=[8, 8])
ax = plt.axes()
ax.scatter(TEST[:, 0, 0], TEST[:, 1, 0])

def anim_func(i):
    ax.clear()
    ax.scatter(TEST[:, 0, i], TEST[:, 1, i])
    return ax

anim = animation.FuncAnimation(fig, anim_func, frames=fps*nSecond, interval=1000/fps)
anim.save('anim_traj.mp4', fps=fps)

#for i in range(3*3) :
#    plt.plot(TEST[i, 0, :], TEST[i, 1, :])
#plt.scatter(TEST[:, 0, -1], TEST[:, 1, -1], color='g')
#plt.show()