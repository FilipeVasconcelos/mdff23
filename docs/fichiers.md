---
title: Fichiers et formats
---

Les noms de fichiers sont fixes. Le programme les lit et les écrit dans le dossier
où il est lancé.

## Format des configurations {#format}

POSFF, CONTFF, TRAJFF, ISCFF et OPTFF ont le même format. TRAJFF, ISCFF et OPTFF
contiennent plusieurs configurations, écrites l'une après l'autre.

```
6
SiO2
   10.0   0.0   0.0
    0.0  10.0   0.0
    0.0   0.0  10.0
2
O Si
4 2
Cartesian
O    0.40   -0.44   -0.36
...
```

1. nombre total d'atomes ;
2. nom du système ;
3. les trois vecteurs de la boîte, un par ligne, en Å ;
4. nombre de types ;
5. symboles des types, dans l'ordre qui sert à tous les paramètres par type ;
6. nombre d'atomes de chaque type ;
7. `Cartesian` (ou `C`) pour des positions en Å, `Direct` (ou `D`) pour des positions fractionnaires ;
8. une ligne par atome : symbole, position, puis vitesse et force si elles sont
   présentes. Les mots-clés [[fposff]] et [[ftrajff]] disent lesquelles lire.

## Fichiers lus {#entrees}

| Fichier | Contenu | Lu par |
|---|---|---|
| POSFF | configuration de départ | dynamique, calcul statique, [[ldist]] |
| TRAJFF | trajectoire | [optimisation](optimisation.html), [g(r)](analyse.html), [premiers voisins](analyse.html#voisins), [gradients de champ](rmn.html#trajectoire) |
| EFGALL | tenseurs du gradient de champ, écrits par un calcul précédent | [[lefg_restart]] |
| ISCFF | configurations minimisées | [vibrations](vibrations.html) |
| ISTHFF | énergie des configurations minimisées | [[vibcalc]] vib+fvib |
| RESTART | état complet du calcul, en binaire | [[full_restart]] |

## Fichiers écrits {#sorties}

| Fichier | Contenu | Mot-clé |
|---|---|---|
| OSZIFF | énergie, température, pression au cours du temps | [[fprint]] |
| CONTFF | dernière configuration, colonnes choisies par [[ftrajff]] | [[cprint]] |
| TRAJFF | trajectoire | [[tprint]] |
| RESTART | état complet du calcul | [[lwrite_restart]] |
| ISCFF | configurations minimisées | [optimisation](optimisation.html) |
| ISTHFF | énergie, gradient et pression des configurations minimisées | [optimisation](optimisation.html) |
| OPTFF | chemin de minimisation | [[opt_traj]] |
| EFALL | champ électrique sur chaque ion | [[lcoulombic]] |
| DIPFF | dipôles induits | [ions polarisables](pim.html) |
| DIPWFC | dipôles des centres de Wannier | [[lwrite_dip_wfc]] |
| EFGALL | tenseurs du gradient de champ | [[doefg]], [[lefg]] |
| NMRFF | composantes principales et asymétrie du gradient de champ | [[doefg]], [[lefg]] |
| DTVZZFF, DTETAFF, DTIBUFF | distributions du gradient de champ | [[lefg_stat]] |
| GRTFF, NRTFF | g(r) et nombre de voisins intégré | [g(r)](analyse.html) |
| VOIS1FF, DTNBFF | premiers voisins et distribution de leur nombre | [[lvois1]] |
| DISTFF | histogramme des distances entre les ions de POSFF | [[ldist]] |
| MSDFF | déplacement quadratique moyen | [[lmsd]] |
| VACFFF | autocorrélation des vitesses | [[lvacf]] |
| EIGFF, VECTFF | carrés des fréquences et vecteurs propres | [vibrations](vibrations.html) |
| DOSFF, DOSKFF | densités d'états, ou bandes pour DOSKFF | [vibrations](vibrations.html) |
| VIBFF | énergie libre vibrationnelle des structures inhérentes | [[vibcalc]] vib+fvib |
| MODFF | configurations déplacées le long des modes | [[vibcalc]] vib+gmod |

### OSZIFF {#osziff}

Chaque pas écrit occupe deux lignes, sous un en-tête qui se répète :

| Ligne | Colonnes |
|---|---|
| 1 | pas, temps, énergie totale, énergie cinétique, énergie potentielle, partie à courte portée, partie coulombienne |
| 2 | pas, température, pression, viriel à courte portée, viriel coulombien, volume, grandeur conservée |

La grandeur conservée (Htot) inclut l'énergie du thermostat et du barostat. C'est
elle qui doit rester constante, quel que soit l'[ensemble](dynamique.html#integrator).

## Lecture des configurations

{% include mots.html theme="fichiers" groupe="lecture" %}

## Écriture de la trajectoire

{% include mots.html theme="fichiers" groupe="trajectoire" %}

## Redémarrage

{% include mots.html theme="fichiers" groupe="redemarrage" %}
