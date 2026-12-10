# Lab notebook - Projet de Physique Numérique 

## 04-11-2026 : Séance 1

### --- Article : Smectic-like bundle formation of planktonic bacteria upon nutrient starvation

Dans cet article (voir le pdf pour plus de détails), les bactéries privées de nutriments se rassemblent en fagots. Cette formation est causée par la sécretion déléments extracellulaire qui, par un effet de dépletion, fait rapporcher les bactéries et les grosse particules. 

### --- But du projet / Objectifs ---

Le but de ce projet est de reconstituer le système et le mettre en équation. Il serait idéal de pouvoir simuler une visualisation d système. 

Parmis les outils à utiliser et maitriser : physique théorique, simulation et résolution d'équation différentielles, visualisation matplotlib, animation, python orienté-objet, calcul dans C/C++ et appréciation de la vitesse de simulation/nombre de paramètre et évolution du système dans sa complexité. 

### --- Discussion avec C. Deroulers ---

On peut séparer le système d'étude en trois différents paramètres à simuler. Chaques paramètres doivent être étudiés et comparer afin de savoir dans quelles conditions on dois résoudre les équations. Parmi elles, le question de la discretisation (ou continuité) dois être posée. En effet, pour des particules discrètes, on aurait un nombre N de particules avec une position $(x,y)$, une vitesse associée. Cependant, pour les systèmes très nombreux mais très petit, on généralise ces particules sous forme d'une densité de particules (ou concentration).  
- Nutriments : $n(x,y,t)$. Il est généralement considéré continu au vu de la taille de ces particules. 
- Extracellular polymerous substances (EPS) : $e(x,y,t)$. Produite pas les cellules, il serait plus compliqué de les considérer continues en concentration car il s'agit de molécules plus grosses que des nutriments mais plus petites que des bactéries.
- Bactéries : $b(x,y,t)$. Elles seront considérée ponctuelles. On ne prendra pas en compte leur multiplication ou la mort cellulaire.

**Pour chaques paramètres, il faut vérifier l'ordre de grandeur**. Il faudra aussi **vérifier les constantes relatives à la diffusion de chaques paramètres**. En effet, si la déplétion de nutriment se fait autours d'une bactérie sur une échelle bien inférieure à la bactérie, alors la concentration en nutriment est la même pour le reste des bactéries. Dans la variation temporelle de la concentration en nutriment : 
$$\frac{\partial n(x,y,t)}{\partial t} = D_n \Delta^2 n(x,y,t) - f_c(x,y,t)$$
Avec $f_c(x,y,t)$ la fonction de "consommation" en nutriment. On devra donc comparer les termes de diffusion et de consommation pour savoir comment évolue les différents paramètres. 

On devra aussi imposer des conditions aux bord, notamment des conditions sur les flux et les concentrations (par exemple, concentration  nulle aux bords). 

**Première étape : simuler à une dimension une source de d'EPS à z=0 pour lesquelles :**

$$\frac{\partial n(x,t)}{\partial t} = D_n \Delta^2 n(x,t)\,,\,n(0, 0)=1$$

#### Un mot sur la méthode d'euler ou le RK4 : 
La méthode d'Euler est une méthode d'intégration numérique qui permet la résolution d'edo. Elle repose sur la décomposition de la dérivé suivant un développement de Taylor : 

$$\frac{dx}{dt}\approx \frac{x(t+\Delta T)-x(t)}{\Delta T}$$

Ici, $dx/dt$ est connu depuis l'edo. On peut faire plusieurs edo consécutives afin d'avoir des edo de degré suppérieurs. On peut développer les développements limité à des ordres suppérieurs : 

$$\frac{d^2x}{dt^2}\approx \frac{x(t+\Delta T)+x(t-\Delta T) - 2x(t)}{\Delta T^2} + O(\Delta T^2)$$

Les méthodes d'Eulers sont rapides mais divergent rapidement pour les EDO successives (voir l'exercice sur la résolution de l'oscillateur). 

La méthode de Runge-Kutta de 4e ordre (RK4) vient apporter plus de stabilité et de précision. Au lieu d'utiliser la dérivé directe dx/dt au temps k, Runge-Kutta prédit la dérivée au centre de l'interval ($y_c(t+\Delta T/2) = y(n) + d_1\Delta T/2$) avec $d_1$ la dérivée au point y(t).  puis on calcule la dérivée au point $y_c$ ($d_2$) et on répète pour avoir $y(t+\Delta T)$. Ça, c'est le RK2, les erreurs sont de l'ordre de $\Delta t^3$ c'est à dire qu'on peut avoir le même résolution qu'un Euleur avec $10^2$ intervals en moins. Cependant, le RK demande plus de calculs donc peut-être plus de temps de computation. 

Remarque : le RK 4 se fait en 4 étapes qui donne une erreur de l'ordre $\Delta t^5$ : 

$k_1 = hf(x_n, y_n)$
$k_2 = hf\left(x_n + \frac{h}{2}, y_n + \frac{k_1}{2}\right)$
$k_3 = hf\left(x_n + \frac{h}{2}, y_n + \frac{k_2}{2}\right)$
$k_4 = hf(x_n + h, y_n + k_3)$

#### Suite de la discusion sur le projet : 

D'après l'article de Takeuchi, les fagots se forment suite à des effets entropiques de depletion entre les bactéries. La formation d'EPS provoque un potentiel de dépletion qui dépends de la position au niveau de la bactérie (extrémité ou coté plat) mais aussi de la concentration en agent de dépletion (EPS). Deux approches peuvent être faites : 
- Approche 1 : interraction singulière entre chaques bactéries du type $U_{1-2}$ entre les bactéries 1 et 2. Il faudra donc sommer l'ensemble des énergies modulo la distance et l'orientation des interactions pour en déduire le vecteru de force et donc le déplacement par un PFD. 
- Approche 2 : Interaction générée comme un champs de potentiels $U$ pour lequel, l'addition de chaques champs mênera à une carte des potentiel décendant et donc aux décentes de gradient nécessaires à toutes les bactéries. 

Ces deux approches font l'hypothèse que les EPS sont des particules bien inférieures en taille que les bactéries et que l'on peut les modélier comme un champs de densité (ou de concentration). 

Dans le cas où modéliser ce champs ne serait pas juste physiquement, on peut toujours les modéliser comme des sphères rigides de rayon $r$ qui se comporterait comme du sable autour de grosse particules, les bactéries. 

### --- Suite des évènements ---

1. Formuler les équations du mouvement et conditions aux bords pour le mouvement de bactéries. Peut être commencé par un mouvement en trajectoire aléatoire et diffusion + collision (type billard avec bruits). 

2. Formuler les équations pour la production d'EPS en un point de l'espace dans l'hypothèse de champs de concentration. Il faudra un point source. 

3. Se renseigner sur la résolution numérique d'EDO avec C/C++ pour accélérer la résolution pour chaques systèmes. 

---
**FIN DE SEANCE**
---
## Interséance 1 

### Création d'un GitHub repository pour stockage de matériel + traçage des différentes versions de codes et du projet

Création du repository sur GitHub avec un README.md et un .gitignore pour ne pas partager les fichier .pdf.

## 09-11-2026 : Séance 2

### --- Premier programme : Résolution d'une équation de diffusion ---

#### Par methode d'Euler 

On décompose les dérivées suivant un développement limité d'Euler : 

$$\partial_t\rho = \frac{\rho(t+\Delta t) - \rho(t)}{\Delta t}$$

$$\partial_x^2\rho = \frac{\rho(x+\Delta x) + \rho(x-\Delta x) - 2\rho(x)}{\Delta x^2}$$

Ces relations on été prouvées sur papier. 

On créer le Jupyter Notebook Difusion.ipynb pour résoudre les problèmes à une dimension, puis à deux dimensions.

### --- Discussion avec C. Deroulers + L. Gomez ---

Une méthode plus précise a été mis en place pour la prédiction des trajectoires des bactéries. En effet, il a été posé la question de savoir comment on calcule l'accélération de la bactérie. Pour cela, on dois avoir accés à la somme des forces (PFD), elle même découlant d'un gradient de potentiel. Ce potentiel est directement déduit des formules d'énergies issues du papier de Shimaya *et al*. 

$$U \approx [EPS] \times k_b T \times V_{eff}$$

Avec le volume effectif $V_{eff}$ qui corresponds au volume de fluide déplacé dans l'espace entre deux bactéries. 

Cette énergie corresponds à une énergie de dépletion. $V_{eff}$ dépends du mode de contact entre les bactéries et surtout de la taille des particules déplétives (ici les EPS). Ainsi, on estime un rayon de gyration $R_g$ qui correponds au rayon des EPS qui, si collé avec la bactérie, ne permet de déterminer la distance minimale $d_{min}$ pour laquelle les deux bactéries n'ont aucune particules d'EPS autours d'elles. 

Ainsi, $R_g$ sera vu comme un paramètre à modifier. Le volume $V_{eff}$ peut aussi être déterminé numériquement (par somme de pixel contenu dans les deux zones de dépletions de bactéries). 

#### Dans le cadre d'une approche de type "Champs de potentiel"

Il faut comprendre que les champs trouvé et les énergies calculées pour chacune des N bactéries devront être sommés. Après avoir été sommé, on pourra connaitre le champs total de potentiel qui, lors de la détermination des forces agissant sur la bactérie $i$ sera le gradient de ce champs (moins le champs de la bactérie $i$). On se retrouve donc avec N fonctions de deux variables. 

Une autre approche serait de calculer un champs total prenant en compte toutes les interractions entre les bactéries. On aurais donc une fonction $f(x,y,x_i,y_i)_{i \in[0,N]}$ donc une fonction à 2(N+1) variables.

#### Idée : Calculer en boucle les interractions entres bactéries seulement, sans passer par un champs

On pourrait se passer de l'information du champs en tous points (x,y) pour se concentrer seulement sur les interractions entres bactéries. Pour cela, en boucle, on estime $U$ entre deux bactéries et on en déduit son vecteur de déplacement suivant la direction entre les deux bactéries. Cette approche peut-être une bonne idée, notamment pour comprendre des comportements asymptotiques ($[EPS]=1$ uniformément) et dans lexécution du code. En effet, on peut restraindre le calcul de $U$ seulement aux bactéries qui ont un volume effectif (la distance entre deux bactérie est inférieure à une fonction de $d$ et $R_g$). 

#### Dans tous les cas pour $[EPS]=1$ uniformément :

On peut esquisser la forme de l'énergie de dépletion entre deux bactéries suivant leur distance. Ainsi, c'est une fonction "symétrique" qui a une énergie nulle dans le cas du recouvrement des deux bactéries mais qui a un minimum au volume de recouvrement maximal. Elle décroit très rapidement à zéro. 

---
**FIN DE SEANCE**
---
## Interséance 2

### --- Idée : Calculer numériquement les valeurs de $V_{eff}$ pour toutes les positions autours d'une bactérie et pour toute les orientations possibles (dans le cadre d'un problème non symétrique) ---

Il faudrait faire cette simulation sur un grille de taille $N \times N$ sur laquell, on place une bactérie en son centre. Enfin, on fait tourner un algorithme qui calcule $V_eff$ pour toutes les positions d'une certaine bactérie virtuelle.

Ce résultat donnera un tableau de taille $N \times N \times D$ ($D$ pour chaque angles d'orientation entre les deux bactéries) qui sera un calcul du volume effectif que l'on pourra utiliser tel quel dans le modèle. Ces calculs seront "préalables" afin que la simulation des pairs d'interractions ou du champs soient plus rapides et moins coûteux. 

## Séance 3 

### --- Résolution de l'équation de diffusion ---

Continuation du Notebook `Diffisuon.ipynb` et résolution de l'équation de diffusion simple, puis avec une source type Dirac : 

$$\partial_t\rho = D\Delta\rho + S\delta_{\vec{r}} $$

Un autre source peut être réfinie comme une somme de Dirac à plusieurs endroits. S est un paramètre du système comme D. 

### --- Discussion avec C. Deroulers ---

#### Au sujet des conditions aux bords

Dans le Notebook `Diffisuon.ipynb`, les conditions aux bord périodiques ont été mise en place. On boucle l'espace en $x$ pour faire écoluer le système sur un cercle (ou sur un tore dans le cas de la diffusion à deux dimensions). On remarque que les conditions aux bords périodiques peuvent être codées suivants plsuieurs protocoles : 
- Utiliser `rho[(j+1)%N]` dans le cas de double boucles (boucle sur le temps et l'espace). Permet d'avoir `rho[0]=rho[N]`. 
- Utiliser `np.append()` comme au début du notebook pour créer les tableaux qui ont subis un shift. La fonction `np.roll()` a le même résultat avec moins d'efforts. 
- Pour une simulation en 2 dimension, `np.roll()` semble une bonne solution à condition de shift les données suivants es axes bien précis à ajouter en argument à la fonction. 

Pour ce qui est de la vitesse de calcul, l'utilisation de `np.roll()` et des boucles en C reviennent à la même chose. En effet, c'est les boucles python qui prennent beaucoup de temps pour la vérification de chaques types de variables à chaques étapes, alors que `np.roll()` prends en argument des tableaux entiers (bien plus définis).

Pour les conditions aux bords non périodiques (définition d'une boîte), on prends en compte que physiquement, le flux à travers la boîte doit être nul ($\vec{j}=0$). On sait que le flux $\vec{j}$ est l'opposé du gradient de la densité. Afin d'être sûr que $\vec{j}=0$, on assure le calcul de la densité entre les indices 1 et N-1, on force la valeur à 0 et N égale à celle à 1 et N-1. Cela permet d'avoir un gradient nul. Afin d'être plus précis et propre dans la définition du gradient nul, on peut ajouter deux lignes virtuelles (avoir un tableaux de N+2 valeurs) pour copier une seconde fois la valeur à 0 et N. Le gradent entre ces trois valeurs (-1, 0 et 1) est donc nul et le flux nul est assuré.   

#### Au sujet du calcul du volume d'intersection (idée de l'interséance 2)

Le volume d'interse'ction entre deux éllipsoïdes peut être calculé en amont via une tabulation de fonction. Là, on devras faire des simulations et en déduire l'aire d'intersection suivant la distance entre deux éllipsoïdes et leur orientation respective. 

Cette tabulation permettrait un gain de temps de calcul dans le cas où ce calcul serait trop gourmand. Sinon, une formule pourrait être trouvée en utilisant des formules mathématiques trouvées dans des papiers. 

En vérifiant que les éllipse ne sont pas trop loin (volume nul) ou trop proches (éllipses qui se chavauchent), on pourrait avoir le calcul du volume entre deux sphéroïdes de demis axes $a+R_g$ et $b+R_g$.

## Interséance 3

### --- Création du fichier `Animation_diffusion_2D.py` ---

Fichier qui prends les résultats du notebook de la diffusion pour mettre en animation, me sert à comprendre comment utiliser le module animation de matplotlib. 


## Séance 4

### --- Recherches bibliographiques sur les volumes d'intersections de deux ellipsoïdes ---

On pourrait s'inspirer de l'article de Hughes&Chraibi pour calculer l'aire de l'intersection de deux ellipsoïdes. Mais je le trouve beaucoup trop compliqué et une formule n'apparaît pas de leur travail qui reste de la simulation. 

Je voudrais une formule "simple" prenant en compte les demis axes $a+R_g$ et $b+R_g$ à une distance $d$ et un angle relatif de $\theta$.

### --- Création de Ellipsoide.ipynb pour la manipulation d'ellipses et pour le calcul de l'aire de recouvrement. ---

## Séance 5 

### --- Equations des ellipses --- 

Pour une ellipse de centre $x_0, y_0$, d'orientation $\theta$, et de demis axes $a$ et $b$ : 

$$\frac{[(x-x_0)\cos(\theta) + (y-y_0)\sin(\theta)]^2}{a^2} + \frac{[(x-x_0)\sin(\theta) - (y-y_0)\cos(\theta)]^2}{b^2} = 1$$

Et dans le cas d'une paramétrisation : 

$$x(t) = a\cos(\theta)\cos(t) - b\sin(\theta)\sin(t) + x_0 \\ y(t)= a\sin(\theta)\cos(t) - b\cos(\theta)\sin(t) + x_0$$

Cela nous servira a tracer des ellipses et il faut quand même réfléchir à diminuer le nombre de paramètres en prenant en compte le rapport d'aspect $R=a/b$ 

### --- Question - Quand deux ellipsoïdes commencent-ils à se recouvrir ? ---

Vidéo à propos de l'algoritme de GJK (Gilbert Johnson Keerthi) : https://www.youtube.com/watch?v=ajv46BSqcK4

## Séance 6 

### --- Mise en commun des codes par push sur la branche de Luca ---

### --- Discution avec C. Deroulers --- 

#### À propos des résultats préliminaires 

Il serait judicieux de commencer à se concentrer à faire marcher un algorithme dans le cadre de disques (ronds) sans passer par des ellipses pour le moment. Dans ce cadre là, une organisation de plus grande compacité serait la formation de motifs hexagonaux. 

Pour plus tard, après l'obtention des résultats dans le cadre du cercle (pour lequel les aires de recouvrements et les distances minimales de contact sont bien connues), on pourra envisager de représenter les bactéries comme des segments ou des rectangles à fort rapport d'aspect. 

#### À Propos des forces et des équations à prendre en compte

Une approximation en régime sur-amorti peut être possible car les effets visquex sont prépondérants dans le système. Donc on peut négliger le terme d'inertie $m\vec{a}$. Ainsi, on aurait un système tel que :

$$\gamma \vec{v} = \vec{F}_{depl} - \vec{F}_{repuls} + noise$$

Où on a les force de dépletion et de répulsions, du même type mais à opposer. Les forces de répulsions aident à avoir une meilleure dynamique de rebonds entre particules sans avoir de règles strictes qui pourrait amener à des problèmes dans la simulation. 

#### Note : Luca commencera à implémenter ces forces répulsives dans le bilard qu'il a déjà fait. 

## Séance 7 

### --- Trouver la formule de l'aire d'intersection entre deux cercles de rayon R ---

Pour deux cercles de rayons $R_1$ et $R_2$ et de centre $(x_1, y_1)$ et $(x_2,y_2)$ on a une conditions de contact des deux cercles tel que la distance des centre $D=\sqrt{(x_1-x_2)^2+(y_1-y_2)^2}$: 

$$ D < R_1 + R_2$$

L'aire de recouvrement de ces deux cercles est alors : 

$$A = R_1^2\arccos\left(\frac{D^2 + R_1^2 - R_2^2}{2DR_1}\right)+ R_2^2\arccos\left(\frac{D^2 + R_2^2 - R_1^2}{2DR_2}\right) \\- \frac{1}{2}\sqrt{(D+R_1-R_2)(D-R_1+R_2)(-D+R_1+R_2)(D+R_1+R_2)}$$

Pour des cercles de même rayon $R_1=R_2=R$ on a donc $D<2R$ et l'aire peut être simplifiée à : 

$$A(R,D) = 2R^2\arccos\left(\frac{D}{2R}\right) - \frac{D}{2}\sqrt{4R^2-D^2}$$

Cette aire intervient directement dans le calcul de l'énergie de déplétion $U_d \approx nk_bTA(R,D)$ de laquelle on déduira la force de déplétion par une dérivation suivant $r$ (ici la distance entre deux particules $D$). on pourra donc en déduire que : 

$$\frac{\partial A}{\partial r}(R=cte) = - \sqrt{4R^2-r^2}$$

L'équation de Langevin correspondante est donc : 

$$\frac{d\vec{r}}{dt} = \frac{1}{\gamma} (\vec{F}_d + \vec{F}_r) + \eta(t)$$

Avec $\eta(t)$ un bruit gaussien sur les 2 directions de l'espace. Comme on l'a dit, la force de dépletion peut être déduite de $\frac{\partial A}{\partial r}$ mais la force de répultion qui doit venir du fait de la non-coincidence des bactéries aura une autre forme. 

- Essayer un potentiel harmonique avec une très grosse raideur. $U\approx k(r-2R)^2$ qui s'annule en $2R$ et est fixé à 0 au delà. il permet, associé au potentiel de dépletion d'avoir un minimum d'énergie pour la valeur $2R$. 

- Voir pour un contact de Hertz entre deux solide et en déduire l'énergie potentielle de répultion (depuis la déformation ?) C'est à creuser. 

## Interséance 7 

### --- Création de `Potentiels.ipynb` pour la comparaison des différents potentiels discutés précédemment. 

Potentiel harmonique $k(d-2R)^2$ : Bonne connexion au potentiel de dépletion grâce à son zéro à $2R$ (et sa dérivée nulle). Bonne analogie biologique en considérant les particules comme des objets élastiques (deux resorts). On pourait aller plus loin en cherchant un contact de Hertz entre les deux et en déduire les contraintes et forces associées. 

Potentiel de répulsion $\approx k\left(\frac{2R}{d}\right)^{12}$ : Saut (discontinuité) avec le potentiel de dépletion mais rattrape toujours le potentiel harmonique à un moment. 

Remarque : Je pense opter pour un potentiel de répulsion pour éviter de devoir mettre des constantes de raideurs k extrèmes (harmonique est plus "pentues" que la repulsion seulement si la valeur de k est $>10^5$)

## Séance 8

### --- Construction de l'algorithme de simulation avec les fonctions à utiliser ---

Construction d'un algorithme permettant de calculer les trajectoires de N bactéries sur $N_step$ pas de temps. Pour cela, définitions de fonctions qui pourront s'appeler et résoudre le problème (dans le fichier `Fonction.py`) : 
-  `force_ij` : Retourne la force (fx,fy) que la bactérie j exerce sur la bactérie i. Sa complexité doit être $O(N)$ (pas de boucle).
- `all_force` : Retourne le tableau de la somme des forces exercées sur chaque bactéries. Contient 2 boucles est de complexité $O(N^2)$. 
- `time_step_euler` : Retourne le tableau des positions au temps t+1 et celui de la somme des forces exercées sur chaque bactéries. Elle appelle les autres fonction donc je pense qu'elle a une complexité de $O(N^2)$.
- `resolution` : Retourne le tableau des positions et des forces à tout temps pour une simulation de N bactéries à Nstep de temps. Complexité $O(N^2N_{step})$. Il initie aussi les $N^2$ bactéries sur une grille toutes identiquement espacées de $3R$.

### --- Essais de l'algorithme avec une définition minimale des paramètres ---

Création du fichier `Simulation_area.py` qui permet de définir les paramètres et faire tourner des simulations. 