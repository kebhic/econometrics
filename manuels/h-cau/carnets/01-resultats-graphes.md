<!-- script: graphes -->
# Résultats potentiels et graphes causaux, en {langage}

Carnet du volume **H-CAU**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/01-resultats-graphes.html).

## Le problème

Une formation aide-t-elle à gagner plus ? On cherche ce qui serait arrivé sans elle.

## La théorie

**Résultats potentiels** : $y_{1i}$ avec le traitement, $y_{0i}$ sans. On n'en voit qu'un.

**Un écart simple** contient l'effet moyen, la différence de départ, et la différence entre les effets.

**La porte arrière** : on compare des semblables, case par case, puis on fait une moyenne.

$$\tau = \sum_x\big(E[y \mid d = 1, x] - E[y \mid d = 0, x]\big)P(x)$$

## À la main

Cent fermes. Petites : 5 tonnes avec la subvention (40 fermes), 3 sans (10). Grandes : 9 avec (10), 8 sans (40). Écart simple : $5{,}8 - 7 = -1{,}2$. À taille égale : $\frac12 \times 2 + \frac12 \times 1 = 1{,}5$.

## La vérification

Exécutez la cellule suivante. `main` et `ferme` : les calculs ci-dessus. `admission`, `dep` : Berkeley, 1973. `tirage`, `enquete`, `avant` : la formation. `sim` : quatre graphes simulés, où la vraie valeur est toujours 1.
<!-- code -->
## À vous

1. À Berkeley, retirez le département A. Que devient l'écart total ?
2. Pour la formation, fermez seulement la porte du revenu de 1975. Que devient l'effet avec l'enquête ?
3. Dans la collision, multipliez l'erreur de $c$ par 3. Le contrôle est-il encore dangereux ?
4. Simulez un graphe avec une fourche **et** une chaîne. Quelle variable faut-il contrôler ?
