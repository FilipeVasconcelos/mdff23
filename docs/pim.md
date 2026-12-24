---
title: Ions polarisables (PIM)
---

Dans le modèle PIM (*polarizable ion model*), chaque ion polarisable porte un dipôle
induit par le champ des autres ions :

<div class="formule">μ<sub>i</sub> = α<sub>i</sub> · E<sub>i</sub>( charges, dipôles )</div>

Comme le champ dépend des dipôles, l'équation est résolue à chaque pas de façon
auto-cohérente. Le modèle demande [[lcoulombic]].

Exemple pour la silice, avec un oxygène (type 1) polarisable et l'amortissement entre
oxygène et silicium :

```
polit  1.59150 0 0  0 1.59150 0  0 0 1.59150
polit  0 0 0  0 0 0  0 0 0
lpoldamping  0 0 1  true
pol_damp_b   0 0 1  3.66480
pol_damp_c   0 0 1  1.44589
pol_damp_k   0 0 1  4
algo_pim           scf_kO_precond
conv_tol_ind       1e-6
extrapolate_order  4
```

## Polarisabilités

{% include mots.html theme="pim" groupe="polarisabilites" %}

## Amortissement à courte portée

À courte distance, les nuages électroniques se recouvrent et le champ de la charge
d'un voisin est multiplié par :

<div class="formule">f(r) = 1 − c e<sup>−b r</sup> Σ<sub>n=0…k</sub> (b r)<sup>n</sup> / n!</div>

{% include mots.html theme="pim" groupe="amortissement" %}

## Auto-cohérence

{% include mots.html theme="pim" groupe="autocoherence" %}

## Dipôles des centres de Wannier

Quand la configuration contient les centres des fonctions de Wannier maximalement
localisées d'un calcul DFT, donnés comme un type supplémentaire, le dipôle d'un ion
est calculé à partir de ses centres :

<div class="formule">μ<sub>i</sub> = −2e Σ<sub>w</sub> (r<sub>w</sub> − r<sub>i</sub>)</div>

{% include mots.html theme="pim" groupe="wannier" %}
