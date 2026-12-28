<!-- script: granger -->
# Causalité au sens de Granger, en {langage}

Carnet du volume **F-MUL**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/02-causalite-granger.html).

## Le problème

Le passé du pétrole aide-t-il à prévoir la monnaie en Algérie ? Et l'inverse ?

## La théorie

**L'idée** : $z$ cause $x$ au sens de Granger si le passé de $z$ réduit l'erreur de prévision sur $x$.

**Le test** : on estime l'équation de $x$ sans $z$, puis avec. On compare les sommes de carrés $S_0$ et $S_1$ : $F = \frac{(S_0 - S_1)/q}{S_1/\nu}$.

**Plusieurs tests** : la correction de Holm multiplie la plus petite probabilité par le nombre de tests.

## À la main

Avec neuf dates, $S_0 = 24$ et $S_1 = 6$. On teste un coefficient, et $\nu = 6$. Donc $F = 18/1 = 18$, au-dessus du seuil 5,99 : $z$ aide à prévoir $x$. Dans l'autre sens, $F = 0{,}4$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `test`, `tous`, `monnaie` : l'Algérie. `retards`, `periode`, `rejeu` : le même test, calculé autrement. `simulation` : des cas où l'on connaît la vérité.
<!-- code -->
## À vous

1. Dans l'exemple à la main, changez la dernière valeur de $x$ en 3. Le lien reste-t-il ?
2. Testez le pétrole avec huit retards. Que devient la probabilité ?
3. Dans la cause cachée, donnez le même délai aux deux séries. Le faux lien disparaît-il ?
4. Dans les marches au hasard, ajoutez deux retards au lieu d'un. Le test est-il encore juste ?
