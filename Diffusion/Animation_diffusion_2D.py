import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

dx = 0.1
dt = 0.05

D = 0.05
S = 0.1

x = np.arange(0, 10, dx)
y = np.arange(0, 10, dx)
t = np.arange(0, 10, dt)

rho = np.zeros([len(x), len(y), len(t)])
rho[len(x)//2-1:len(x)//2+2, len(y)//2-1:len(y)//2+2, 0] = 0.01

for j in range(len(t)-1):
    dx_plus = np.roll(rho[:, :, j], -1, 0)
    dx_moins = np.roll(rho[:, :, j], 1, 0)
    dy_plus = np.roll(rho[:, :, j], -1, 1)
    dy_moins = np.roll(rho[:, :, j], 1, 1)
    dx2 = (dx_plus + dx_moins -2*rho[:, :, j])/(dx**2)
    dy2 = (dy_plus + dy_moins -2*rho[:, :, j])/(dx**2)
    dt_rho = D*(dx2 + dy2)
    
    dt_rho[len(x)//2-1:len(x)//2+2, len(y)//2-1:len(y)//2+2] += S

    rho[:, :, j+1] = rho[:, :, j] + dt*dt_rho


fps = 5 #frame per seconds
nSecond = 2

fig = plt.figure(figsize=[8, 8])
ax = plt.axes(xlim=[len(x)//2-10,len(x)//2+11], ylim=[len(y)//2-10,len(y)//2+11])
im = plt.imshow(rho[:, :, 0])

def anim_func(i):
    im.set_array(rho[:, :, i])
    return [im]

anim = animation.FuncAnimation(fig, anim_func, frames=fps*nSecond, interval=1000/fps)
anim.save('test_anim.mp4', fps=fps)