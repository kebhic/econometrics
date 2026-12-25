<!-- script: aleatoires -->
# Effets aléatoires, en {langage}

Carnet du volume **E-STA**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/04-effets-aleatoires.html).

## Le problème

Les effets fixes n'utilisent que les changements dans le temps. Peut-on garder aussi la comparaison entre pays ? Oui, si l'effet de chaque pays n'a aucun lien avec $x$.

## La théorie

**Modèle** : $y_{it} = \mu + \beta x_{it} + \alpha_i + u_{it}$, avec $\operatorname{E}(\alpha_i \mid x_i) = 0$.

**Transformation** : $y_{it} - \lambda\bar y_{i\cdot}$, avec $\lambda = 1 - \sqrt{\sigma_u^2/(\sigma_u^2 + T\sigma_\alpha^2)}$.

**Moyenne pondérée** : $\hat\beta = (1 - w)\hat\beta_w + w\hat\beta_b$, où $\hat\beta_w$ est la pente intra et $\hat\beta_b$ la pente inter.

## À la main

A : $x = 1, 3$, $y = 3, 7$. B : $x = 3, 5$, $y = 5, 5$. C : $x = 5, 7$, $y = 7, 9$. Pente intra : 1. Pente inter : 0,75. Variances : $\hat\sigma_u^2 = 2$ et $\hat\sigma_1^2 = 3$. Poids : $w = 0{,}64$. Pente des effets aléatoires : 0,84.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `k`, `kh`, `afrique` : capital, puis éducation, puis indicatrice Afrique ; `_an` : en retirant les années. `T2`, `T5`, `T10` : les premières années seulement. `population` : revenu et population. `sim` : mille panels courts, sans lien puis avec un lien entre l'effet et $x$.
<!-- code -->
## À vous

1. Dans la simulation, passez de 3 à 15 dates. Que devient le biais des effets aléatoires ? Pourquoi ?
2. Remplacez l'Afrique par l'Europe. Le coefficient est-il plus stable ?
3. Utilisez seulement 1990 et 2019. Comparez le poids de l'inter avec celui de 1990 et 1991.
4. Calculez les effets prédits des pays avec deux années, puis avec trente. Qui change le plus ?
