<!-- script: nardl -->
# NARDL et asymétries, en {langage}

Carnet du volume **F-MUL**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/08-nardl-asymetries.html).

## Le problème

Une hausse et une baisse ont-elles le même effet, au signe près ? Un modèle ARDL le suppose. Un modèle NARDL permet de le tester.

## La théorie

**On coupe la série** : $x^+$ additionne les hausses, $x^-$ additionne les baisses. Alors $x_t = x_0 + x_t^+ + x_t^-$.

**Deux longs termes** : $\beta^+ = -\delta^+/\rho$ et $\beta^- = -\delta^-/\rho$. Une baisse de 1 donne $-\beta^-$.

**Le piège** : la différence $\beta^+ - \beta^-$ mesure l'effet du chemin parcouru $A = x^+ - x^-$. Ce chemin monte toujours, comme le temps.

## À la main

Six dates : $\hat\omega^+ = 3/6 = 0{,}5$ et $\hat\omega^- = 9/6 = 1{,}5$. La variance des erreurs est $1/4$. Donc $W_C = -1/0{,}289 = -3{,}46$ : les deux effets sont différents.

## La vérification

Exécutez la cellule suivante. `main` : les exemples. `us` : chômage et production aux États-Unis. `prix`, `monnaie` : l'Algérie, sans puis avec le temps. `bornes` : les seuils quand $x$ est coupé en deux. `monde` : des cas où l'on connaît la vérité.
<!-- code -->
## À vous

1. Aux États-Unis, retirez les années 1974 et 1975. La différence reste-t-elle ?
2. En Algérie, remplacez le pétrole par une promenade au hasard. Que vaut $W_L$ ?
3. Coupez le pétrole à sa hausse moyenne au lieu de zéro. Les deux effets changent-ils ?
4. Dans le monde `inegal`, passez à 400 dates. Le modèle avec le temps voit-il enfin la différence ?
