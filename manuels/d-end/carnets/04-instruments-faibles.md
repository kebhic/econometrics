<!-- script: faibles -->
# Instruments faibles et inférence robuste, en {langage}

Carnet du volume **D-END**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/04-instruments-faibles.html).

## Le problème

Un instrument agit sur $x$, mais faiblement. L'estimation $\hat\beta = \hat r/\hat\pi$ divise par un petit nombre mal connu. Même avec des milliers d'observations, la réponse peut être fausse et l'intervalle trop étroit.

## La théorie

La force se mesure par $F = \hat\pi^2/\hat V_\pi$. Il reste environ une part $1/F$ du biais des moindres carrés. L'intervalle d'Anderson et Rubin garde les valeurs $b$ telles que $(\hat r - b\hat\pi)^2 \leq 3{,}84\,(\hat V_r - 2b\hat C + b^2\hat V_\pi)$. Il est juste même si l'instrument est faible. Il est borné si et seulement si $F > 3{,}84$.

## À la main

Nombres construits, avec $c = 4$ : $\hat\pi = 0{,}5$ et $\hat r = 1$, d'écarts-types 0,1 et 0,3. Alors $\hat\beta = 2$ et $F = 25$. L'intervalle habituel est $[0{,}56 ; 3{,}44]$, le robuste $[0{,}76 ; 4{,}00]$.

## La vérification

Exécutez la cellule suivante. Pour chaque instrument, `_a` est le coefficient $A$ de (4.9) : s'il est négatif, l'ensemble robuste est **à l'extérieur** des deux racines `_bas` et `_haut`.
<!-- code -->
## À vous

1. Pour quel instrument `_a` est-il négatif ? Lisez l'ensemble robuste.
2. Comparez `hasard50` et `mco`. Expliquez avec la formule du biais.
3. Changez la corrélation 0,9 en 0,5, puis en 0,99. Que devient `mu3_couv` ?
4. Pourquoi `ar_couv` ne dépend-elle pas de la force ?
