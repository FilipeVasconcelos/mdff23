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

<div class="note" markdown="1">
**Pas de vrais commentaires.** Le programme lit tous les mots du fichier, même après
un `#`. Une ligne `# temp 500` change donc la température. Pour désactiver un
mot-clé, coller le `#` devant lui : `#temp 500`. Dans un texte libre, éviter les
mots qui sont aussi des mots-clés.
</div>

<div class="note" markdown="1">
**Un mot-clé mal écrit est ignoré sans message.** Le calcul continue avec la valeur
par défaut. En cas de résultat inattendu, vérifier les paramètres que le programme
affiche au début du calcul.
</div>

<div class="note" markdown="1">
**Certains mots-clés n'ont pas de valeur par défaut**, en particulier [[trunc]],
[[cutshortrange]], [[cutlongrange]] et [[lautoES]]. Il faut toujours les donner quand le
calcul les utilise.
</div>

Deux exécutables sont compilés : `mdff23.x` pour les [unités physiques](index.html#unités)
et `mdff23_RED.x` pour les unités réduites de Lennard-Jones.
