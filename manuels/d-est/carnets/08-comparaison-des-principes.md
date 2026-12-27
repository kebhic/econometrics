<!-- script: principes -->
# Comparaison des principes, en {langage}

Carnet du volume **D-EST**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/08-comparaison-des-principes.html).

## Le problème

Cinq méthodes répondent à la même question, sur les mêmes données. Pourquoi leurs réponses diffèrent-elles, et que faut-il écrire ?

## La théorie

**Trois méthodes visent la moyenne** : le score est $z\,\mu^{1 - \lambda}(y - \mu)$, avec $\lambda = 0$ (moindres carrés), 1 (Poisson) ou 2 (gamma).

**Deux méthodes visent le logarithme** : sa moyenne ou sa médiane.

**L'écart de deux méthodes** : $\sum_i(\varphi^a_i - \varphi^b_i)^2$ est sa variance, où $\varphi_i$ est la part de l'observation $i$.

## À la main

Les groupes sont (1, 2, 6) et (2, 6, 10). Le rapport des moyennes est $6/3 = 2$. Le rapport des médianes est $6/2 = 3$. Le rapport des moyennes géométriques est $4{,}93/2{,}29 = 2{,}15$.

## La vérification

Exécutez la cellule suivante. `main` et `groupes` : les exemples. `engel` : l'alimentation, avec et sans le ménage le plus riche. `wilayas` : les entreprises. `multiplie`, `ajoute`, `change` et `extremes` : les quatre mondes. `recherche` : le piège de la méthode qui arrange.
<!-- code -->
## À vous

1. Retirez les cinq ménages les plus riches. Les méthodes changent-elles encore ?
2. Retirez Alger des 48 wilayas. Quelles méthodes bougent le plus ?
3. Dans le monde 4, prenez 1 % d'erreurs au lieu de 5 %. Qui gagne ?
4. Ajoutez une sixième méthode à la liste `METHODES` : la droite sur les logarithmes, sans les 5 % de valeurs extrêmes.
