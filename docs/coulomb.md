---
title: Coulomb et somme d'Ewald
---

Les interactions coulombiennes sont activées par [[lcoulombic]]. Le réglage courant
tient en trois mots-clés, plus les charges :

```
lcoulombic    true
cutlongrange  8.0
lautoES       true
epsw          1e-6
qit           -2.0
qit           4.0
```

(extrait : il faut aussi les autres mots-clés du calcul)

## Charges, dipôles et quadrupôles

{% include mots.html theme="coulomb" groupe="moments" %}

## Somme d'Ewald

La somme est partagée en une partie directe, coupée à [[cutlongrange]], et une
partie dans l'espace réciproque. Avec [[lautoES]], le programme choisit ce partage
lui-même. Un rayon [[cutlongrange]] plus grand allège l'espace réciproque et
alourdit l'espace direct.

{% include mots.html theme="coulomb" groupe="ewald" %}

## Champ électrique

Le champ électrique sur chaque ion est toujours calculé, et écrit dans
[EFALL](fichiers.html#sorties). Son gradient est décrit sur la page
[Gradients de champ et RMN](rmn.html).
