import numpy as np
import matplotlib.pyplot as plt

from matplotlib.animation import FuncAnimation
from matplotlib.patches import Ellipse

# Permet de faire et d'enregistrer une animation sous forma mp4

def make_animation(data, file_name="Untitled.mp4", R=1,  fps=10, nSec=20):
    """
    Sauvegarde une animation de la simulation dans un fichier mp4 
    ***
    Paramètres : 
        data :      np.array : Tableau des positions et forces obtenu par fonction `resolution`
        file_name : srt : nom du fichier pour enregistrement
        R :         float : Rayon des bactéries
        fps :       float : frame par secondes
        nSec :      integer : Temps de la vidéo

    ***
    Sortie : 
        XX

    """

    NUM = data.shape[0]
    xbox = [np.min(data[:, 0, :])-2*R, np.max(data[:, 0, :])+2*R]
    ybox = [np.min(data[:, 1, :])-2*R, np.max(data[:, 1, :])+2*R]
    fig = plt.figure(figsize=[8, 8])
    ax = plt.axes(xlim=xbox, ylim=ybox)
    NUM = data.shape[0]
    
    def anim_func(i):
        ax.clear()
        ax.set_xlim(xbox)
        ax.set_ylim(ybox)
        ells = [Ellipse(data[j, :, i-1], 2*R, 2*R, edgecolor='black') for j in range(NUM)]
        for e in ells :
            ax.add_artist(e)
        return ax

    anim = FuncAnimation(fig, anim_func, frames=fps*nSec, interval=1000/fps)
    anim.save(file_name, fps=fps)