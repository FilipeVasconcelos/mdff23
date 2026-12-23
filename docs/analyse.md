---
title: Analyse
---

## Fonction de distribution radiale {#gr}

Elle est calculée après coup sur [TRAJFF](fichiers.html#entrees), avec
[[lrdf]] `true`. Les résultats, pour
toutes les paires de types, sont dans GRTFF et NRTFF.

{% include mots.html theme="analyse" groupe="gr" %}

## Diffusion {#diffusion}

Le déplacement quadratique moyen et l'autocorrélation des vitesses sont calculés
pendant la dynamique, sans passer par une trajectoire. L'un et l'autre donnent le
coefficient de diffusion. L'[exemple ex24](https://github.com/FilipeVasconcelos/mdff23/tree/main/examples/ex24)
les compare sur l'argon liquide.

{% include mots.html theme="analyse" groupe="msd" %}
