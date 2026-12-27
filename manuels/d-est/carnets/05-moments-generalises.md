<!-- script: moments -->
# Méthode des moments généralisés, en {langage}

Carnet du volume **D-EST**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/05-moments-generalises.html).

## Le problème

La théorie donne des moyennes, pas une loi. Comment estimer, et comment vérifier ?

## La théorie

**Les conditions** : $E[h(w, \theta_0)] = 0$. Dans les données : $\bar h(\theta)$.

**L'estimation** : on minimise $\bar h'W\bar h$. Les meilleurs poids sont $W = S^{-1}$, l'inverse de la variance des conditions.

**Le test** : $J = n\,\bar h'\hat S^{-1}\bar h$ suit un $\chi^2(L - p)$ si les conditions sont vraies.

## À la main

Deux enquêtes : 10 (écart-type 1) et 13 (écart-type 2). Les poids sont 1 et 0,25. L'estimation est $13{,}25/1{,}25 = 10{,}6$, et $J = 1{,}8$. Les deux enquêtes sont d'accord.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `gamma` : la loi gamma pour 48 wilayas. `euler` : la consommation américaine, avec chaque choix d'instruments. `sim` : la simulation. En R, la simulation demande environ une demi-minute.
<!-- code -->
## À vous

1. La seconde enquête donne 16 au lieu de 13. Que devient $J$ ?
2. Gardez seulement les années avant 1985. Le modèle de consommation est-il encore rejeté ?
3. Ajoutez le taux de croissance d'il y a trois trimestres. Que deviennent $\gamma$ et $J$ ?
4. Dans la simulation, prenez 20 instruments. Que devient la couverture ?
