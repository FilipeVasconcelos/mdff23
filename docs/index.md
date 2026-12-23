---
title: Documentation de mdff et mdff23
---

mdff et mdff23 sont deux codes de dynamique moléculaire classique.
[mdff](https://github.com/FilipeVasconcelos/mdff) est écrit en Fortran,
[mdff23](https://github.com/FilipeVasconcelos/mdff23) est sa réécriture en C.
Ils lisent les mêmes configurations, partagent les mêmes exemples et la plupart
des mots-clés. Cette documentation couvre les deux.

Pour chercher un mot-clé, ou trouver son équivalent dans l'autre code, voir
l'[index](mots-cles.html).

## Un premier calcul

De l'argon liquide à 90 K, avec un potentiel de Lennard-Jones : 5000 pas de 1 fs,
dont 1000 d'équilibration. C'est
l'[exemple ex01](https://github.com/FilipeVasconcelos/mdff23/tree/main/examples/ex01).
Le calcul demande deux fichiers dans le même dossier : la configuration
de départ [POSFF](fichiers.html#format) et le [fichier de contrôle](syntaxe.html).

<div class="cote" markdown="1">
<div markdown="1">

### mdff

```
&controltag
  calc          = 'md'
  lnmlj         = .true.
  cutshortrange = 8.5
  seed          = 12345
&end
&mdtag
  integrator    = 'nve-vv'
  npas          = 5000
  dt            = 0.001
  temp          = 90.0
  nequil        = 1000
  nprint        = 100
&end
&fieldtag
  mass          = 39.95
&end
&non_bondedtag
  epslj(1,1)    = 0.010323576
  sigmalj(1,1)  = 3.405
&end
```

```
mpirun -np 4 mdff.x control.F
```

</div>
<div markdown="1">

### mdff23

```
lmd            true
lnmlj          true
cutshortrange  8.5
seed           12345

integrator     nve-vv
npas           5000
dt             0.001
temp           90.0
nequil         1000
nprint         100

massit         39.95

trunc          no
epslj          0.010323576
sigmalj        3.405
```

```
OMP_NUM_THREADS=4 mdff23.x control.s
```

</div>
</div>

Les mots-clés utilisés : [[calc]] et [[lmd]], [[lnmlj]], [[cutshortrange]], [[seed]],
[[integrator]], [[npas]], [[dt]], [[temp]], [[nequil]], [[nprint]], [[mass]], [[ctrunc]],
[[epslj]], [[sigmalj]].

L'énergie, la température et la pression s'affichent à l'écran et sont écrites
dans [OSZIFF](fichiers.html#osziff). La dernière configuration est dans
[CONTFF](fichiers.html#sorties).

## Unités

| Grandeur | Unité |
|---|---|
| longueur | Å |
| énergie | eV |
| masse | u |
| temps | ps |
| température | K |
| pression | GPa |
| force | eV/Å |
| charge | e |
| dipôle | e·Å |
| polarisabilité | Å³ |
| gradient de champ électrique | V/Å² |
| masse volumique | g/cm³ |

Les unités réduites de Lennard-Jones sont aussi disponibles : [[lreduced]] dans
mdff, l'exécutable `mdff23_RED.x` pour mdff23.

## Mots-clés par thème

- [Type de calcul](calcul.html) : choix du calcul, des interactions et des rayons de coupure
- [Dynamique](dynamique.html) : intégrateurs, thermostats, barostats
- [Potentiels](potentiels.html) : Lennard-Jones, BMHFT, BKS, CHIK, Morse
- [Coulomb et Ewald](coulomb.html) : charges, dipôles, somme d'Ewald
- [Ions polarisables](pim.html) : modèle PIM, centres de Wannier
- [Optimisation](optimisation.html) : positions et boîte
- [Vibrations](vibrations.html) : modes, densité d'états, bandes de phonons
- [Gradients de champ et RMN](rmn.html)
- [Analyse](analyse.html) : g(r), diffusion, premiers voisins
- [Composition](stochio.html) : nombre d'ions et taille de boîte à partir d'une stœchiométrie
