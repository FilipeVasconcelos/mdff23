---
title: Fichier de contrôle
---

Le fichier de contrôle contient les paramètres du calcul. Son nom est donné en
argument au programme.

## Une liste de mots-clés {#liste}

```
mdff23.x control.s
```

Chaque mot-clé est suivi de sa valeur, séparée par des espaces :

```
integrator  nvt-nhcn
dt          0.001
massit      15.999
massit      28.084
```

- L'ordre est libre. Les majuscules et les minuscules sont distinguées.
- Les booléens s'écrivent `true` ou `false`. `yes`, `no`, `y`, `n`, `t` et `f`
  marchent aussi.
- Un paramètre qui dépend du type d'ion ([[massit]], [[qit]],
  [[dipit]], [[polit]]) est répété, une ligne par type, dans l'ordre
  de [POSFF](fichiers.html#format).
- Un paramètre de paire ([[epslj]], [[sigmalj]], [[Abmhftd]]…) est écrit sur une
  seule ligne, sous la forme du triangle supérieur : pour deux types, 11 12 22 ;
  pour trois types, 11 12 13 22 23 33.
- L'amortissement des ions polarisables ([[lpoldamping]] et la suite)
  prend trois numéros de type, comptés à partir de 0.
- Il peut y avoir 8 types au plus, avec des symboles de deux caractères au plus.

## Commentaires {#commentaires}

Un commentaire commence par `#`, `!` ou `//` et va jusqu'à la fin de la ligne. Il peut
suivre une valeur ou occuper une ligne entière, et contenir n'importe quel mot :

```
temp  300        # température de départ, avant temp 500
#temp 500
```

## Erreurs et avertissements {#erreurs}

Le fichier est vérifié avant le calcul. Le programme s'arrête, avec le numéro de la
ligne, s'il trouve :

- un mot-clé inconnu ou mal écrit ;
- une valeur absente ou du mauvais type, par exemple `npas 1e5` : [[npas]] est un entier.

Il s'arrête aussi si :

- un paramètre par type est donné plus de fois qu'il n'y a de types, ou un
  paramètre de paire a trop de valeurs ;
- le fichier ne demande pas exactement un type de calcul : [[lmd]], [[lstatic]],
  [[lopt]], [[lrdf]] ou [[lvib]] ;
- il manque un rayon de coupure ([[cutshortrange]], [[cutlongrange]]) ou les réglages
  de la somme d'Ewald ([[lautoES]], ou [[alphaES]] et [[kES]]) dont le calcul a besoin.

Si un paramètre de paire a moins de valeurs que de paires, les dernières gardent leur
valeur par défaut et le programme affiche un avertissement.

## Exécutables {#executables}

Deux exécutables sont compilés : `mdff23.x` pour les [unités physiques](index.html#unités)
et `mdff23_RED.x` pour les unités réduites de Lennard-Jones.
