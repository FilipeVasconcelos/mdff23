# mdff23

[![Compilation](https://github.com/FilipeVasconcelos/mdff23/actions/workflows/build.yml/badge.svg)](https://github.com/FilipeVasconcelos/mdff23/actions/workflows/build.yml)

mdff23 est un code de dynamique moléculaire classique écrit en C, parallélisé
avec OpenMP et, en option, MPI. C'est la réécriture en C de
[mdff](https://github.com/FilipeVasconcelos/mdff) (Fortran). Les exemples sont
communs aux deux codes, ce qui permet de comparer leurs résultats.

**Documentation de mdff23 : [mots-clés, unités, valeurs par défaut et fichiers](https://filipevasconcelos.github.io/mdff23/)**
(sources dans [docs/](docs/))

## Ce que fait le code

**Potentiels**

- Lennard-Jones n-m et mélanges, troncature simple, linéaire ou quadratique
- Born-Mayer-Huggins-Fumi-Tosi (BMHFT), avec dispersion amortie (Tang-Toennies)
- BKS et CHIK pour la silice (voir [Potentiel CHIK](#potentiel-chik-silice))
- interactions coulombiennes par sommation d'Ewald : charges et dipôles
- ions polarisables (PIM) : dipôles induits auto-cohérents, amortissement à
  courte portée, prédicteur ASPC

**Dynamique moléculaire** (mot-clé `integrator`)

| Ensemble | Valeurs |
|---|---|
| NVE | `nve-vv` (Verlet vitesse), `nve-lf`, `nve-lfq` (saute-mouton), `nve-be` (Beeman) |
| NVT | `nvt-nhcn` (chaînes de Nosé-Hoover), `nvt-nhc2`, `nvt-and` (Andersen) |
| NPT | `npt-nhcnp` (isotrope, chaînes de Nosé-Hoover) |
| NPE | `npe-vv` (barostat de Berendsen) |

Avec `nve-vv`, les vitesses peuvent être renormalisées pendant l'équilibration :
Berendsen, ou thermostat stochastique CSVR (`lcsvr true`).

**Analyse et optimisation**

- fonctions de distribution radiale (`lrdf`)
- déplacement quadratique moyen et autocorrélation des vitesses à la volée
  (`lmsd`, `lvacf`)
- minimisation des positions et de la cellule (`lopt`), par L-BFGS ou gradient
  conjugué
- modes de vibration, densité d'états et bandes de phonons (`lvib`)
- gradient de champ électrique (RMN)
- redémarrage exact d'un calcul (`full_restart`)

## Compilation

Dépendances (Ubuntu/Debian) :

    sudo apt install libopenblas-dev liblapacke-dev liblbfgs-dev
    sudo apt install libopenmpi-dev openmpi-bin   # optionnel, pour MPI
    sudo apt install libomp-dev                   # seulement pour clang

Puis, dans `src/` :

    make                 # gcc + OpenMP (défaut)
    make CC=clang        # clang (LLVM OpenMP)
    make CC=mpicc        # MPI + OpenMP (toute commande CC contenant "mpi" active -DMPI)
    make CC=mpiicx       # Intel oneAPI (icx + Intel MPI)

Changer de compilateur relance automatiquement une compilation complète
(les objets de compilateurs différents ne se lient pas entre eux).

La compilation donne deux exécutables : `mdff23.x` travaille en unités physiques
(eV, Å, ps, K, GPa) et `mdff23_RED.x` en unités réduites de Lennard-Jones.

## Premier calcul

    export PATH=$PWD/src:$PATH        # depuis la racine du dépôt
    mkdir essai && cd essai
    cp ../examples/ex01/config/{control.s,POSFF} .
    OMP_NUM_THREADS=4 mdff23.x control.s

Avec MPI : `mpirun -np 4 mdff23.x control.s`.

Le code lit un fichier de contrôle (une suite de `mot-clé valeur`) et la
configuration de départ, dans le dossier courant.

| Fichier | Contenu |
|---|---|
| `POSFF` | entrée : cellule, types d'ions, positions (et vitesses, forces) |
| `TRAJFF` | trajectoire ; entrée pour `lrdf` et `lopt` |
| `ISCFF` | configurations minimisées ; entrée pour `lvib` |
| `OSZIFF` | énergies, température et pression au cours du temps |
| `CONTFF` | configuration finale |
| `RESTART` | état complet pour redémarrer |

`bin/` contient des scripts de conversion (POSCAR, xyz) et de tracé.

## Graine du générateur aléatoire (`seed`)

Les vitesses initiales (et le thermostat CSVR) utilisent `rand()`. Le mot-clé
`seed` du fichier de contrôle fixe la graine :

    seed  12345

- présent : la graine est cette valeur, les runs sont reproductibles (même
  résultat quel que soit le nombre de processus MPI) ;
- absent : la graine est tirée de l'horloge et change à chaque lancement.

La graine utilisée est affichée en début de sortie. Avec la même graine, mdff23
et mdff (Fortran) ne donnent pas les mêmes vitesses : les générateurs diffèrent.
En `full_restart`, les vitesses sont relues du fichier RESTART.

## Potentiel CHIK (silice)

CHIK s'écrit avec le potentiel `lbmhft`, plus un mur répulsif et un lissage :

    V(r)   = A exp(-B r) - C / r^6 + D24 / r^24
    V_s(r) = (V(r) - V(rc)) exp(-gamma2 / (r - rc)^2)

| Mot-clé | Rôle | Défaut |
|---|---|---|
| `D24bmhft` | mur `D24 / r^24` (eV Å²⁴), une valeur par paire comme `Abmhftd` | 0 |
| `lsmooth_bmhft` | décalage et lissage à `cutshortrange` (rc) | `false` |
| `gamma2_bmhft` | γ² du lissage (Å²) | 0.05 |

Paramètres publiés, pour les types dans l'ordre O, Si :

    cutshortrange 6.5
    qit     -0.955209
    qit      1.910418
    lbmhft   true
    #          O-O          O-Si           Si-Si
    Abmhftd  659.595398   27029.419922   3150.462646
    Bbmhftd    2.590066       5.158606      2.851451
    Cbmhftd   26.836679     148.099091    626.751953
    D24bmhft 113.0           29.0      3423200.0
    lsmooth_bmhft true

Quand `cutshortrange` dépasse la moitié de la plus petite largeur de la cellule,
la somme Born-Mayer-Huggins parcourt explicitement les images périodiques, sans
liste de Verlet. On peut donc garder rc = 6.5 Å dans une boîte de 24 atomes.

## Exemples

Chaque dossier de `examples/` contient ses fichiers d'entrée et, le plus
souvent, un script `run` et un `README`. Certains comparent les résultats à
DL_POLY et CP2K, s'ils sont installés. Les exemples marqués 📓 ont un notebook
de résultats commenté.

| Exemple | Sujet |
|---|---|
| [ex00](examples/ex00) 📓 | énergie statique d'un cristal cfc de Lennard-Jones |
| [ex01](examples/ex01) 📓 | argon à 90 K, NVE |
| [ex02](examples/ex02) 📓 | énergie des agrégats Lennard-Jones de la Cambridge Cluster Database |
| [ex03](examples/ex03) 📓 | recherche du minimum global d'agrégats LJ |
| [ex04](examples/ex04) | champ électrique et gradient de champ (RMN) |
| [ex05](examples/ex05) | densité d'états et bandes de phonons de l'argon cfc |
| [ex06](examples/ex06) 📓 | argon liquide, NVT Nosé-Hoover |
| [ex07](examples/ex07) | argon, NVT avec chaînes de Nosé-Hoover |
| [ex08](examples/ex08) 📓 | argon liquide, NPT |
| [ex09](examples/ex09) | forces statiques d'un verre borosilicaté (PIM), comparées à CP2K |
| [ex10](examples/ex10) | préparation d'une trempe |
| [ex11](examples/ex11) | configurations aléatoires de SiO₂ |
| [ex12](examples/ex12) 📓 | SiO₂ liquide avec ions polarisables (PIM) |
| [ex13](examples/ex13) | TiO₂ anatase, énergie en fonction du volume (PIM) |
| [ex14](examples/ex14) | redémarrage exact d'un calcul |
| [ex15](examples/ex15) | SiO₂ avec le potentiel BKS |
| [ex16](examples/ex16) | verre borosilicaté (PIM), NVT |
| [ex17](examples/ex17) | mélange de Kob-Andersen, structures inhérentes |
| [ex18](examples/ex18) | forces, énergie et contrainte statiques de SiO₂ (PIM), comparées à CP2K |
| [ex20](examples/ex20) | somme d'Ewald sur NaCl, constante de Madelung |
| [ex21](examples/ex21) | thermostat CSVR sur l'argon |
| [ex22](examples/ex22) 📓 | ajustement du PIM de SiO₂ sur des calculs DFT |
| [ex23](examples/ex23) | comparaison des intégrateurs |
| [ex24](examples/ex24) | diffusion dans l'argon liquide (Rahman, 1964) |
| [ex25](examples/ex25) | relaxation des positions et de la cellule |
| [ex27](examples/ex27) | silice amorphe : trempe avec le potentiel CHIK, à 2,20 g/cm³ ou à pression nulle |

## Références

- Algorithmes de dipôles induits `scf_kO_*` : Kirill Okhotnikov (2014).
- Optimiseur `sastry` : d'après un code de Srikanth Sastry.
- Potentiel n-m : la version Fortran est adaptée d'un code de Frédéric Affouard.
- Troncature quadratique : S. Sengupta, F. Vasconcelos, F. Affouard et
  S. Sastry, *J. Chem. Phys.* **135**, 194503 (2011).
- Thermostat CSVR : G. Bussi, D. Donadio et M. Parrinello,
  *J. Chem. Phys.* **126**, 014101 (2007).
- Modèle PIM : M. Salanne et al., *Theor. Chem. Acc.* **131**, 1143 (2012).
- Potentiel CHIK : A. Carré, J. Horbach, S. Ispas et W. Kob, *EPL* **82**, 17001
  (2008) ; lissage : A. Carré, S. Ispas, J. Horbach et W. Kob,
  *Comput. Mater. Sci.* **124**, 323 (2016).
- L-BFGS : bibliothèque [libLBFGS](https://github.com/chokkan/liblbfgs).

## Licence

[CC0 1.0](LICENSE) (domaine public).
