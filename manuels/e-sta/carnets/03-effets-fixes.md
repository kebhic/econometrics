<!-- script: fixes -->
# Effets fixes, en {langage}

Carnet du volume **E-STA**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/03-effets-fixes.html).

## Le problème

Chaque pays a quelque chose de particulier, que l'on ne mesure pas, et qui peut être lié à son capital. Comment s'en débarrasser ? On compare chaque pays à lui-même.

## La théorie

**Modèle** : $y_{it} = \beta x_{it} + \alpha_i + u_{it}$, sans hypothèse sur le lien entre $\alpha_i$ et $x_{it}$.

**Transformation** : $y_{it} - \bar y_{i\cdot} = \beta(x_{it} - \bar x_{i\cdot}) + (u_{it} - \bar u_{i\cdot})$. L'effet $\alpha_i$ a disparu.

**Avec les années** : on retire la moyenne du pays et celle de l'année, puis on ajoute la moyenne générale.

**Degrés de liberté** : $N(T - 1) - k$, et non $NT - k$.

## À la main

Pays A : $x = 1, 2, 3$ et $y = 8, 10, 9$. Pays B : $x = 4, 5, 6$ et $y = 4, 6, 5$. Pente empilée : $-16/17{,}5 = -0{,}91$. Effets fixes : $2/4 = 0{,}5$. Effets : $\hat\alpha_A = 8$ et $\hat\alpha_B = 2{,}5$. Écart-type : $\sqrt{(3/3)/4} = 0{,}5$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus, aussi avec des indicatrices. `empile`, `fixe`, `double`, `differences` : quatre régressions, avec le capital seul, puis avec le capital humain (`_h`). `poids` : qui fait le résultat. `sim` : mille panels dans trois situations.
<!-- code -->
## À vous

1. Gardez seulement 1990 et 2019. Les effets fixes et les différences donnent-ils la même pente ?
2. Retirez les quatorze pays qui pèsent le plus. Que devient la pente ?
3. Dans la simulation de l'erreur de mesure, passez de 5 à 20 dates. La pente s'améliore-t-elle ? Pourquoi ?
4. Remplacez le capital par la population, et la production par le revenu par habitant. Comparez avec le chapitre 1.
