---
title: Documentation de mdff23
---

[mdff23](https://github.com/FilipeVasconcelos/mdff23) est un code de dynamique moléculaire classique écrit en C,
parallélisé avec OpenMP et, en option, MPI. Cette documentation décrit ses mots-clés,
avec leur rôle, leur unité et leur valeur par défaut, et les fichiers qu'il lit et écrit.

Pour chercher un mot-clé, voir l'[index](mots-cles.html).

## Un premier calcul

De l'argon liquide à 90 K, avec un potentiel de Lennard-Jones : 5000 pas de 1 fs,
dont 1000 d'équilibration. C'est
l'[exemple ex01](https://github.com/FilipeVasconcelos/mdff23/tree/main/examples/ex01).
Le calcul demande deux fichiers dans le même dossier : la configuration
de départ [POSFF](fichiers.html#format) et le [fichier de contrôle](syntaxe.html).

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

Les mots-clés utilisés : [[lmd]], [[lnmlj]], [[cutshortrange]], [[seed]],
[[integrator]], [[npas]], [[dt]], [[temp]], [[nequil]], [[nprint]], [[massit]], [[trunc]],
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

Les unités réduites de Lennard-Jones sont aussi disponibles, avec l'exécutable
`mdff23_RED.x`.

## Mots-clés par thème

- [Type de calcul](calcul.html) : choix du calcul, des interactions et des rayons de coupure
- [Dynamique](dynamique.html) : intégrateurs, thermostats, barostats
- [Potentiels](potentiels.html) : Lennard-Jones, BMHFT, BKS, CHIK
- [Coulomb et Ewald](coulomb.html) : charges, dipôles, somme d'Ewald
- [Ions polarisables](pim.html) : modèle PIM
- [Optimisation](optimisation.html) : positions et boîte
- [Vibrations](vibrations.html) : modes, densité d'états, bandes de phonons
- [Gradients de champ et RMN](rmn.html)
- [Analyse](analyse.html) : g(r), diffusion
