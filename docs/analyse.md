---
title: Analyse
---

## Fonction de distribution radiale {#gr}

Elle est calculée après coup sur [TRAJFF](fichiers.html#entrees), avec
[[lrdf]] `true`. Les résultats, pour
toutes les paires de types, sont dans GRTFF et NRTFF.

{% include mots.html theme="analyse" groupe="gr" %}

## Premiers voisins {#voisins}

Calculés après coup sur les [[nconf_gr=nconf]] configurations de TRAJFF avec [[lvois1]].
VOIS1FF donne, pour chaque configuration et chaque ion, le nombre de voisins
N<sub>b</sub> puis le nombre de voisins de chaque type. DTNBFF donne P(N<sub>b</sub>), la
fraction des ions qui ont N<sub>b</sub> voisins, pour tous les ions puis pour chaque type.

Avec `sann` (van Meel *et al.*, J. Chem. Phys. 136, 234107, 2012), les distances
r<sub>1</sub> ≤ r<sub>2</sub> ≤ … des candidats, pris à moins de 0,75 [[cutshortrange]],
sont triées, et le nombre de voisins est le plus petit m ≥ 3 tel que
(r<sub>1</sub> + … + r<sub>m</sub>)/(m − 2) ≤ r<sub>m+1</sub>. La méthode n'a pas de
paramètre. L'[exemple ex30](https://github.com/FilipeVasconcelos/mdff23/tree/main/examples/ex30)
compare les deux définitions dans NaCl fondu.

{% include mots.html theme="analyse" groupe="vois1" %}

## Diffusion {#diffusion}

Le déplacement quadratique moyen et l'autocorrélation des vitesses sont calculés
pendant la dynamique, sans passer par une trajectoire. L'un et l'autre donnent le
coefficient de diffusion. L'[exemple ex24](https://github.com/FilipeVasconcelos/mdff23/tree/main/examples/ex24)
les compare sur l'argon liquide.

{% include mots.html theme="analyse" groupe="msd" %}
