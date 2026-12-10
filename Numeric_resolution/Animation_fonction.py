import numpy as np
import matplotlib.pyplot as plt

from matplotlib.animation import FuncAnimation

def make_animation(data, file_name="Untitled.mp4", fps=10, dpi=300, nSec=20):

    fig = plt.figure(figsize=[8, 8])
    ax = plt.axes()
    ax.scatter(data[:, 0, 0], data[:, 1, 0])

    def anim_func(i):
        ax.clear()
        ax.scatter(data[:, 0, i], data[:, 1, i])
        return ax

    anim = animation.FuncAnimation(fig, anim_func, frames=fps*nSec, interval=1000/fps)
    anim.save(file_name, fps=fps)