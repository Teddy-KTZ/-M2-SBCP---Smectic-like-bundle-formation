Simulation 2D de bactéries (disques) en mouvement brownien qui s'attirent par déplétion à cause des EPS, d'après l'article de Takeuchi et al.

## Fichiers

* `billard+forces.py` : version 1, 30 bactéries, animation en direct.
* `simu_fagots.py` : version 2, 300 bactéries, enregistre la trajectoire dans `traj.npz`.
* `analyse_fagots.py` : lit `traj.npz` et trace les figures et l'animation.

## Utilisation

```bash
python billard+forces.py

python simu_fagots.py
python analyse_fagots.py
```

Dépendances : `numpy`, `scipy`, `matplotlib`, `pillow`.

## Résultat

Les bactéries s'agrègent en amas hexagonaux compacts. Pour obtenir des fagots, il faudrait des bactéries allongées.
