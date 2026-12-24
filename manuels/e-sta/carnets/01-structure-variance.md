<!-- script: variance -->
# Structure et décomposition de la variance, en {langage}

Carnet du volume **E-STA**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/01-structure-variance.html).

## Le problème

On suit 144 pays de 1990 à 2019. Les différences de revenu viennent-elles surtout du pays, ou de l'année ?

## La théorie

**Partage** : $\sum(y_{it} - \bar y)^2 = T\sum_i(\bar y_{i\cdot} - \bar y)^2 + \sum(y_{it} - \bar y_{i\cdot})^2$. Le premier terme est l'inter, le second l'intra.

**Pentes** : $b_{\text{totale}} = \theta\,b_{\text{inter}} + (1 - \theta)\,b_{\text{intra}}$, où $\theta$ est la part inter de la variance de $x$.

**Observations utiles** : $n_u = NT/(1 + (T - 1)\rho)$, où $\rho$ est la corrélation entre deux dates d'un même individu.

## À la main

Pays A : $x = 1, 2, 3$ et $y = 6, 5, 4$. Pays B : $x = 5, 6, 7$ et $y = 10, 9, 8$. Variance de $y$ : inter 24, intra 4, donc 86 %. Pente inter : $(9 - 5)/(6 - 2) = 1$. Pente intra : $-1$. Pente totale : $\frac{24}{28} - \frac{4}{28} = 0{,}71$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `revenu`, `invest`, `prix` : parts entre pays, entre années et le reste, corrélation, statistique $F$ et observations utiles. `pente_population` et `pente_prix` : une relation, quatre comparaisons. `ecart` : dispersion entre pays, année par année. `hasard` : la part inter quand il n'y a aucun effet individuel.
<!-- code -->
## À vous

1. Quelle variable a la plus grande part « reste » ? Pourquoi ?
2. Refaites le partage pour le capital humain, colonne `capital_humain`.
3. Gardez seulement 1990 et 2019. La part entre les pays change-t-elle ?
4. Pourquoi la part inter vaut-elle environ la moitié avec deux dates et aucun effet ?
