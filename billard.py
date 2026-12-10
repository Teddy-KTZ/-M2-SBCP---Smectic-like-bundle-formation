import numpy as np 
import matplotlib.pyplot as plt
import matplotlib.patches as patches 
from matplotlib.patches import Circle

class boite:
    def __init__(self, longueur, hauteur):
        self.longueur = longueur
        self.hauteur = hauteur

    def reflechir(self, bacterie,rayon):
         

        if bacterie.x < rayon:
            bacterie.x = rayon
            if bacterie.vx < 0:
                bacterie.vx *= -1

        elif bacterie.x > self.longueur - rayon:
            bacterie.x = self.longueur - rayon
            if bacterie.vx > 0:
                bacterie.vx *= -1

        if bacterie.y < rayon:
            bacterie.y = rayon
            if bacterie.vy < 0:
                bacterie.vy *= -1

        elif bacterie.y > self.hauteur - rayon :
            bacterie.y = self.hauteur - rayon
            if bacterie.vy > 0:
                bacterie.vy *= -1

class bacterie (object):
    def __init__(self, x, y, vx, vy, rayon):
        self.x = x
        self.y = y
        self.vx = vx
        self.vy = vy
        self.rayon = rayon

    def move(self):
        self.x += self.vx
        self.y += self.vy

    def draw(self, ax):
        circle = patches.Circle((self.x, self.y), self.rayon, linewidth=1, edgecolor='b', facecolor='b')
        ax.add_patch(circle)

    def check_collision(self, boite):
        new_x, new_y = boite.reflechir(self.x, self.y)
        if (new_x, new_y) != (self.x, self.y):
            self.vx = new_x - self.x
            self.vy = new_y - self.y
            self.x = new_x
            self.y = new_y
    
    def collision(self, other):
    
        distance_min = 2 * rayon

        # Distance entre les centres
        dx = other.x - self.x
        dy = other.y - self.y
        distance = np.sqrt(dx**2 + dy**2)

        # Pas de collision si les bactéries sont suffisamment éloignées
        if distance >= distance_min:
            return

        # Éviter une division par zéro
        if distance == 0:
            return

        # Vecteur normal
        normal = np.array([dx, dy]) / distance

        # Vitesse relative
        relative_velocity = np.array([
            self.vx - other.vx,
            self.vy - other.vy
        ])

        # Projection sur la normale
        velocity_normal = np.dot(relative_velocity, normal)

        # Si les bactéries s'éloignent, pas de collision
        if velocity_normal <= 0:
            return

        # Échange des composantes normales des vitesses
        self.vx -= velocity_normal * normal[0]
        self.vy -= velocity_normal * normal[1]

        other.vx += velocity_normal * normal[0]
        other.vy += velocity_normal * normal[1]

        # Correction du chevauchement des bactéries
        overlap = distance_min - distance

        self.x -= normal[0] * overlap / 2
        self.y -= normal[1] * overlap / 2

        other.x += normal[0] * overlap / 2
        other.y += normal[1] * overlap / 2

class simulation (object):
    def __init__(self, n_bacteries):
        self.fig, self.ax = plt.subplots()
        self.bacteries = [bacterie(np.random.rand(), np.random.rand(), np.random.uniform(-0.01, 0.01), np.random.uniform(-0.01, 0.01), rayon) for _ in range(n_bacteries)]
        self.boites = boite(1,1)
    
    def update(self):
        for b in self.bacteries:
            b.move()
            self.boites.reflechir(b, rayon)

        # Collisions entre bactéries
        for i in range(len(self.bacteries)):
            for j in range(i + 1, len(self.bacteries)):
                self.bacteries[i].collision(self.bacteries[j])
    
    def draw(self):
        self.ax.clear()

        self.ax.set_xlim(0, self.boites.longueur)
        self.ax.set_ylim(0, self.boites.hauteur)
        self.ax.set_aspect('equal')

        for b in self.bacteries:
            b.draw(self.ax)

        plt.pause(0.01)

def main():
    global rayon
    rayon = 0.02  
    sim = simulation(n_bacteries=20)
    
    for _ in range(1000):  # Run the simulation for 100 steps
        sim.update()
        sim.draw()

if __name__ == "__main__":
    main()
