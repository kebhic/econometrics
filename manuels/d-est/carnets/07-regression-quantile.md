<!-- script: quantiles -->
# Régression quantile, en {langage}

Carnet du volume **D-EST**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/07-regression-quantile.html).

## Le problème

L'effet est-il le même en bas, au milieu et en haut ? La moyenne ne le dit pas.

## La théorie

**La perte à deux prix** : un point au-dessus de la droite coûte $\tau$ par unité, un point en dessous coûte $1 - \tau$.

**Le résultat** : une part $\tau$ des points est sous la droite.

**La précision** : $\tau(1 - \tau)D^{-1}JD^{-1}$, où $D$ mesure si les points sont serrés autour de la droite.

## À la main

Les points sont $(1, 1)$, $(2, 2)$, $(3, 6)$ et $(4, 4)$. La droite $y = x$ passe par trois points. Le dernier est à 3 unités : la perte est $0{,}5 \times 3 = 1{,}5$. Toute autre droite par deux points coûte au moins 3.

## La vérification

Exécutez la cellule suivante. `nombres` et `main` : les exemples. `engel` : la dépense alimentaire. `plan` : l'épargne. `wilayas` : une valeur fausse. `eventail` et `extremes` : la simulation.
<!-- code -->
## À vous

1. Remplacez $(3, 6)$ par $(3, 60)$. Que deviennent les deux pentes ?
2. Estimez les 19 quantiles de 0,05 à 0,95 pour Engel. Dessinez les pentes.
3. Retirez le ménage le plus riche. La droite médiane bouge-t-elle ?
4. Dans la simulation, prenez $\tau = 0{,}99$ avec 50 observations. Les intervalles tiennent-ils encore ?
