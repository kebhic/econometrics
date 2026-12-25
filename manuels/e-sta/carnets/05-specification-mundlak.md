<!-- script: mundlak -->
# Test de Hausman et approche de Mundlak, en {langage}

Carnet du volume **E-STA**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/05-specification-mundlak.html).

## Le problème

Faut-il croire les effets fixes ou les effets aléatoires ? On compare la pente dans le temps et la pente entre individus. Puis on met les deux dans la même régression.

## La théorie

**Hausman** : $H = (\hat\beta_w - \hat\beta_b)^2/(V_w + V_b)$, comparé à 3,84.

**Mundlak** : $y_{it} = \mu + \beta x_{it} + \pi\bar x_{i\cdot} + a_i + u_{it}$. On trouve $\hat\beta = \hat\beta_w$ et $\hat\pi = \hat\beta_b - \hat\beta_w$.

**Version par grappes** : $W$ est le carré du rapport $t$ de $\hat\pi$.

## À la main

Avec les trois individus du chapitre 4 : $\hat\beta_w = 1$, $\hat\beta_b = 0{,}75$, $V_w = 0{,}333$, $V_b = 0{,}1875$. Donc $H = 0{,}0625/0{,}5208 = 0{,}12$ et $\hat\pi = -0{,}25$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus, de trois façons. `k`, `kh`, `afrique`, `population`, `prix` : les régressions du chapitre ; `_an` : en retirant les années. `T2`, `T5` : les premières années seulement. `sim` : part des mille panels où chaque test rejette.
<!-- code -->
## À vous

1. Dans la simulation, passez de 50 à 200 individus. Le test voit-il mieux un lien faible ?
2. Calculez l'écart visible, $2{,}8 \times$ l'écart-type de $\hat\pi$, pour chaque régression.
3. Remplacez l'Afrique par l'Europe dans le modèle de Mundlak. Le coefficient est-il stable ?
4. Retirez les années de la régression des prix. Que deviennent $H$ et $W$ ?
