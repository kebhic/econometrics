<!-- script: autocorrelations -->
# Autocorrélations, en {langage}

Carnet du volume **F-UNI**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/02-autocorrelations.html).

## Le problème

Une forte hausse des prix à Alger ce mois-ci annonce-t-elle une forte hausse le mois prochain ?

## La théorie

**Autocorrélation estimée** : $\hat\rho_l = \sum_t (y_t - \bar y)(y_{t-l} - \bar y) \,/\, \sum_t (y_t - \bar y)^2$. Pour un pur hasard, 95 % des barres restent dans la bande $\pm 1{,}96/\sqrt n$.

**Autocorrélation partielle** : le lien direct. Au retard 2, $\varphi_{22} = (\rho_2 - \rho_1^2)/(1 - \rho_1^2)$.

**Test global** : $Q_{LB} = n(n+2)\sum_{l \leq m} \hat\rho_l^2/(n-l)$, comparé à un khi-deux à $m$ degrés de liberté.

## À la main

La série 3, 6, 4, 7, 5, 5 a pour écarts $-2, 1, -1, 2, 0, 0$. La somme des carrés est 10. On trouve $\hat\rho_1 = -5/10 = -0{,}5$, $\hat\rho_2 = 4/10 = 0{,}4$, $\varphi_{22} = 0{,}15/0{,}75 = 0{,}2$ et $Q_{LB} = 48 \times 0{,}09 = 4{,}32$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `brute` : hausse mensuelle des prix. `corrigee` : la même, sans la moyenne de chaque mois. `annuelle` : hausse sur douze mois. Pour chacune : autocorrélations `r`, partielles `phi`, barres hors de la bande `hors`, part prévisible `prevu12`, statistiques `lb` et probabilités critiques `p`. `hasard` : 2 000 bruits blancs.
<!-- code -->
## À vous

1. Combien de barres sortent de la bande avant, puis après le retrait des saisons ?
2. Où est la plus forte autocorrélation partielle de la hausse sur douze mois ? Pourquoi ?
3. Calculez le corrélogramme de l'indice lui-même. Que vous apprend-il ?
4. Dans la simulation, remplacez 50 dates par 500. Les deux tests se rapprochent-ils ?
