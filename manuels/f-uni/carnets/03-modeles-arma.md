<!-- script: arma -->
# Modèles ARMA, en {langage}

Carnet du volume **F-UNI**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/03-modeles-arma.html).

## Le problème

Au marché de Fulton, le poisson coûte d'habitude 0,80 dollar la livre. Ce matin, il est à 1,50 dollar. Faut-il acheter aujourd'hui, ou attendre ?

## La théorie

**ARMA(p, q)** : $y_t = c + \sum_i \varphi_i y_{t-i} + \varepsilon_t + \sum_j \theta_j \varepsilon_{t-j}$.

**Effet d'un choc** : $\psi_0 = 1$, puis $\psi_j = \theta_j + \sum_i \varphi_i \psi_{j-i}$. **Erreur de prévision** : variance $\sigma^2(1 + \psi_1^2 + \dots + \psi_{h-1}^2)$.

**Choix** : $\text{AIC} = n\ln(S/n) + 2k$ et $\text{BIC} = n\ln(S/n) + k\ln n$. On garde le plus petit.

## À la main

Avec les écarts 4, 2, 2, 0 : $\hat\varphi = 12/24 = 0{,}5$, chocs 0, 1, $-1$, donc $\hat\sigma^2 = 2/2 = 1$. Si l'écart est de 8 aujourd'hui, on prévoit 4, 2, 1. Les variances d'erreur sont 1, 1,25 et 1,3125.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `poisson` et `alger` : AIC et BIC de six modèles ; `aic20` désigne un ARMA(2, 0). `ar1`, `ar2`, `mixte` : coefficients, écarts-types, test des résidus. `prevision` : prix prévu, avec les bornes à 95 %. `dehors1` et `dehors5` : erreurs hors échantillon à 1 et 5 jours. `simbruit` et `simar1` : 2 000 séries simulées.
<!-- code -->
## À vous

1. Quel modèle le BIC choisit-il pour chaque série ?
2. Remplacez 1,50 dollar par 0,40 dollar. Que prévoit le modèle ?
3. Ajoutez un AR(3) à la liste. Le BIC le choisit-il ?
4. Dans la simulation, remplacez 97 dates par 500. L'AIC se trompe-t-il moins ?
