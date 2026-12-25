<!-- script: logit -->
# Logit et probit, en {langage}

Carnet du volume **G-BIN**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/02-logit-probit.html).

## Le problème

Une probabilité doit rester entre 0 et 1. Une droite en sort. Quelle courbe utiliser, et comment l'estimer ?

## La théorie

$P(y = 1 \mid x) = F(x'\beta)$. Pour le **logit**, $F(z) = 1/(1 + e^{-z})$. Pour le **probit**, $F$ est la loi normale.

Dans un logit, $\ln\frac{p}{1 - p} = x'\beta$ : augmenter $x_j$ de 1 multiplie la **cote** par $e^{\beta_j}$.

On estime par le maximum de vraisemblance. Pour le logit, il faut résoudre $\sum_i(y_i - p_i)x_i = 0$, pas à pas, avec la méthode de Newton.

## À la main

Sans jeune enfant : 16 femmes sur 20 travaillent, cote 4. Avec : 5 sur 10, cote 1. Donc $\hat\beta_0 = \ln 4 = 1{,}386$ et $\hat\beta_1 = -1{,}386$. Écart-type : $\sqrt{\frac1{16} + \frac14 + \frac15 + \frac15} = 0{,}844$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `logit`, `ecart`, `probit`, `activite` : 753 femmes. `credit` : 2 380 demandes, et le test de la forme de la courbe. `sim` : 500 échantillons simulés par cas.
<!-- code -->
## À vous

1. Dans le programme, remplacez le nombre de jeunes enfants par deux indicatrices : un enfant, deux ou plus. L'effet est-il proportionnel ?
2. Ajoutez au logit du crédit une indicatrice « charges au-dessus de 40 % ». La log-vraisemblance monte-t-elle beaucoup ?
3. Dans la simulation « petit_fort », passez à 100 personnes. Que devient la pente moyenne ?
4. Avec R, comparez vos résultats à `glm(activite ~ ., family = binomial, data = d)`, après avoir ajouté l'expérience au carré.
