<!-- script: courbes -->
# Moindres carrés non linéaires, en {langage}

Carnet du volume **D-EST**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/06-moindres-carres-non-lineaires.html).

## Le problème

La relation est une courbe de forme connue. Comment trouver ses paramètres, sans tomber dans un faux minimum ?

## La théorie

**Le critère** : $S(\theta) = \sum_i(y_i - m(x_i, \theta))^2$.

**Le pas de Gauss-Newton** : $d = (M'M)^{-1}M'u$, où $M$ contient les dérivées de la courbe et $u$ les résidus.

**Le frein** : si le pas fait monter $S$, on le raccourcit.

## À la main

Le modèle est $y = x^\theta$, avec $(2, 3)$ et $(4, 8)$. On part de $\theta = 1$ : les résidus sont 1 et 4, les dérivées 1,386 et 5,545. Le pas vaut $23{,}57/32{,}67 = 0{,}72$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `engel` : la dépense alimentaire. `ces` et `humain` : la fonction de production. `cycle` et `depart` : les faux minimums. `ajoutee` et `multipliee` : la simulation.
<!-- code -->
## À vous

1. Partez de $\theta = 3$ dans l'exemple. Combien de pas faut-il ?
2. Pour le cycle, essayez tous les départs de 5 à 60. Lesquels trouvent 19,6 ?
3. Retirez les dix pays les plus pauvres. Que devient $\sigma$ ?
4. Dans la simulation, prenez une erreur deux fois plus forte. Le logarithme se trompe-t-il davantage ?
