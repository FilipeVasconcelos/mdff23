---
title: Fichier de contrôle
---

Le fichier de contrôle contient les paramètres du calcul. Son nom est donné en
argument au programme. Les deux codes n'ont pas la même syntaxe.

## mdff : des sections Fortran {#sections}

```
mdff.x control.F
```

Les paramètres sont rangés dans des sections (des *namelists* Fortran) qui
commencent par `&nom` et finissent par `&end` :

```
&mdtag
  integrator = 'nvt-nhcn'     ! commentaire
  dt         = 0.001
  mass       = 15.999 28.084
&end
```

- Les majuscules et les minuscules sont équivalentes dans les noms. Les textes se
  mettent entre apostrophes, les logiques s'écrivent `.true.` et `.false.`.
- `!` commence un commentaire. Le texte situé hors des sections est ignoré.
- L'ordre des sections et celui des mots-clés est libre.
- Un mot-clé inconnu, ou placé dans la mauvaise section, arrête le programme avec
  le message `wrong tag`.
- Les types d'ions sont numérotés à partir de 1, dans l'ordre de
  [POSFF](fichiers.html#format). On peut remplir un tableau élément par élément,
  `sigmalj(1,2) = 3.4`, ou d'un coup, `mass = 15.999 28.084`. Il peut y avoir
  16 types au plus.

Une section nécessaire au calcul doit être présente, même vide :

| Section | Contenu | Nécessaire pour |
|---|---|---|
| `&controltag` | [type de calcul, interactions, fichiers](calcul.html) | tous les calculs |
| `&fieldtag` | [masses](potentiels.html), [charges](coulomb.html) | tous les calculs avec interactions |
| `&mdtag` | [dynamique](dynamique.html) | [[calc]] = `'md'` |
| `&non_bondedtag` | [potentiels à courte portée](potentiels.html) | [[lnmlj]], [[lbmhft]], [[lbmhftd]], [[lmorse]] |
| `&coulombtag` | [somme d'Ewald](coulomb.html) | [[lcoulomb]] |
| `&pimtag` | [ions polarisables](pim.html) | [[lcoulomb]], même sans ion polarisable |
| `&opttag` | [optimisation](optimisation.html) | [[calc]] = `'opt'` |
| `&vibtag` | [vibrations](vibrations.html) | [[calc]] = `'vib'` et ses variantes |
| `&efgtag` | [gradients de champ](rmn.html) | [[calc]] = `'efg'` |
| `&grtag` | [g(r)](analyse.html) | [[calc]] = `'gr'` |
| `&msdtag` | [déplacement quadratique moyen](analyse.html) | [[lmsd]] |
| `&vacftag` | [autocorrélation des vitesses](analyse.html) | [[lvacf]] |
| `&vois1tag` | [premiers voisins](analyse.html) | [[calc]] = `'vois1'` |
| `&stochiotag` | [composition](stochio.html) | [[calc]] = `'stochio'` |

## mdff23 : une liste de mots-clés {#mdff23}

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
- Un paramètre qui dépend du type d'ion ([[mass=massit]], [[qch=qit]],
  [[dip=dipit]], [[poldip=polit]]) est répété, une ligne par type, dans l'ordre
  de [POSFF](fichiers.html#format).
- Un paramètre de paire ([[epslj]], [[sigmalj]], [[abmhftd]]…) est écrit sur une
  seule ligne, sous la forme du triangle supérieur : pour deux types, 11 12 22 ;
  pour trois types, 11 12 13 22 23 33.
- L'amortissement des ions polarisables ([[ldip_damping=lpoldamping]] et la suite)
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

Deux exécutables sont compilés : `mdff23.x` pour les [unités physiques](index.html#unités)
et `mdff23_RED.x` pour les unités réduites de Lennard-Jones.

## Passer d'un code à l'autre

La plupart des mots-clés portent le même nom. L'[index](mots-cles.html) donne la
correspondance pour les autres. Trois différences reviennent souvent :

- la [liste de voisins](calcul.html#lvnlist) est active par défaut dans mdff et pas dans mdff23 ;
- la [trajectoire](fichiers.html#ltraj) est écrite par défaut dans mdff23 et pas dans mdff ;
- plusieurs mots-clés de mdff23 n'ont pas de valeur par défaut, en particulier
  [[ctrunc=trunc]], [[cutshortrange]], [[cutlongrange]] et [[lautoES]] : il faut toujours les donner.
