<!-- script: inference -->
# Inférence en panel, en {langage}

Carnet du volume **E-STA**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/06-inference-panel.html).

## Le problème

Dans un panel, les lignes se ressemblent de deux façons : un pays d'une année à l'autre, et tous les pays la même année. Quel écart-type faut-il utiliser ?

## La théorie

Soit $s_{it} = \tilde x_{it}\hat u_{it}$ et $S = \sum\tilde x_{it}^2$.

**Par pays** : on additionne chaque ligne, puis on met au carré. **Par année** : on additionne chaque colonne.

**Deux dimensions** : $\hat V_I + \hat V_T - \hat V_0$, où $\hat V_0$ utilise la somme des carrés de toutes les cases.

**Variable commune** : la pente est celle des moyennes annuelles. On a $T$ observations.

## À la main

Produits $s$ : A : $2, 0, -1$ ; B : $2, 0, -1$ ; C : $1, 0, -3$ ; $S = 6$. Lignes : $1, 1, -2$. Colonnes : $5, 0, -5$. Par pays : $\sqrt{\frac32 \times 6}/6 = 0{,}50$. Par année : $\sqrt{\frac32 \times 50}/6 = 1{,}44$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `niveau`, `croissance` : production et capital, avec cinq écarts-types. `crise` : l'année 2009. `placebo` : part des mille variables au hasard déclarées significatives. `sim` : mille panels simulés. Les simulations prennent un peu de temps.
<!-- code -->
## À vous

1. Dans la simulation « petit », passez à 10 individus et 40 dates. Quelle méthode s'améliore ?
2. Changez la mémoire des variables au hasard, de 0,8 à 0,95. Que deviennent les grappes par année ?
3. Remplacez 2009 par 1991 dans la règle des permutations. Que vaut $p$ ?
4. Faites le test placebo avec une variable différente pour chaque pays. Les grappes par pays marchent-elles ?
