<!-- script: quasi -->
# Quasi-vraisemblance et mauvaise spécification, en {langage}

Carnet du volume **D-EST**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/04-quasi-vraisemblance.html).

## Le problème

Une loi est presque toujours fausse. Quelles conclusions tiennent encore ?

## La théorie

**La moyenne survit** avec les lois normale, de Poisson et exponentielle. Le score est $\frac{\partial\mu}{\partial\theta}\,\frac{y - \mu}{V(\mu)}$. Il est nul en moyenne dès que la moyenne est juste.

**La précision** : le sandwich $\frac1n\hat A^{-1}\hat B\hat A^{-1}$.

**Les tests** : le rapport de vraisemblance suit $\frac BA\chi^2(1)$, et non $\chi^2(1)$.

## À la main

Quatre comptages : 0, 1, 2 et 9. La moyenne est 3. Avec Poisson, l'écart-type est $\sqrt{3/4} = 0{,}87$. La variance observée est 12,5 : le sandwich donne $\sqrt{12{,}5/4} = 1{,}77$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `wilayas` : la loi exponentielle. `revenu` : trois lois pour 9 275 ménages. `dollars` : le changement d'unité. `monde1` et `monde2` : la simulation.
<!-- code -->
## À vous

1. Remplacez 9 par 3 dans les comptages. Lequel des deux écarts-types est le plus grand ?
2. Retirez le carré de l'âge. Les trois lois donnent-elles encore les mêmes coefficients ?
3. Ajoutez une loi avec $V(\mu) = \mu^3$. Que devient l'effet du couple ?
4. Dans le monde 2, mettez le hasard plus fort quand $x$ est petit. Dans quel sens le logarithme se trompe-t-il ?
