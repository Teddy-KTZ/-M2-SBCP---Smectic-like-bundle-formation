# Numeric Physics project - Smectic-like bundle formation
## For your information
This repository is made to keep a trace of the work done on the numerical physics project for M2 SBCP of Sorbonne University. 

This project is based on the smectic-like bundle formation of planktonic bacteria upon nutrient starvation paper from Kazumasa Takeuchi Group (Tokyo University, Hongo campus). 

Code and document will be writen in French.

![Result of a simulation and initial state](Illustration_example.png)

## Content

This repository is splited in several folders and files. All `Draft.ipynb` notebooks are made to test functions, dimentionality of operations and modules functions it's very messy and not very interesting to see. The detailed project historic is writen in `Lab_book.md` and is very important to understand our logic and all things that have been done since the begining of the project.

- **Diffusion** : Study of the diffusion phenomena. Writing down equations and solve them at 1D and 2D in the `Diffusion.ipynb` notebook. Make it more visual by allowing a 2D simulation visualisation with the execution of `Animation_diffusion_2D.py`. 

- **Numeric resolution_TK** : 2 folders. `Fonctions.py` contain all fonctions needed to solve and simulate the bacteria trajectory. `Animation_fonction.py` has a fonction used to produce mp4 videos of simulations (data are needed).`Simulation_area.py` is the file to open and run to lauch a simulation and save it as a mp4 format. 

- **Numeric resolution_TK>Ellipsoid-area** : `Ellipsoid.ipynb` is a notebook made for manipulating allipses and their proprities. *To be considered as a draft notebook*

- **Numeric resolution_TK>Circle-area** : `Potentiel.ipynb` is a notebook used to choose and investigate the different potential energy we planed to include into our simulation. Includes functions and graphs (not detailled).

- **Numeric resolution_LJ** : LJ's numerical python file for resolutions (detailled inside)

-**Papers** : Containing useful papers concerning the subject (more or less far from it)


