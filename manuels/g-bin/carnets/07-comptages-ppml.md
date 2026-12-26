<!-- script: comptages -->
# Poisson, binomial négatif, PPML et excès de zéros, en {langage}

Carnet du volume **G-BIN**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/07-comptages-ppml.html).

## Le problème

Combien de visites chez le médecin ? Combien l'Algérie vend-elle à chaque pays ? La réponse est un nombre positif, souvent nul.

## La théorie

**Moyenne** : $E[y_i \mid x_i] = \exp(x_i'\beta)$. Un coefficient se lit en pourcentage.

**PPML** : $\sum_i(y_i - \mu_i)x_i = 0$. Il suffit que la moyenne soit juste ; la loi de $y$ ne compte pas.

**Binomial négatif** : $\mathrm{Var}(y) = \mu + \alpha\mu^2$. Plus de dispersion, plus de zéros.

## À la main

Pays proches : 16, 4 et 1. Pays lointains : 6, 0 et 0. Avec le PPML : $\ln(7/2) = 1{,}25$. Avec le logarithme, sans les zéros : $1{,}39 - 1{,}79 = -0{,}41$. Le signe est faux.

## La vérification

Exécutez la cellule suivante. `main` : les calculs ci-dessus. `visites`, `poisson`, `nb`, `haie`, `zinb`, `assurance`, `part` : 4 406 personnes. `log`, `ppml`, `commerce`, `algerie` : 22 588 flux entre 166 pays. `pme` : les entreprises créées en 2021 dans les 48 wilayas. `sim` : une simulation.
<!-- code -->
## À vous

1. Retirez l'assurance du modèle des visites. Les autres coefficients changent-ils ?
2. Refaites le tableau de l'Algérie pour la Tunisie, le Maroc ou l'Égypte.
3. Estimez le modèle $\ln(y + 1)$ avec les flux en dollars, puis en millions. Que devient l'effet d'un accord ?
4. Avec le fichier `pme.csv`, refaites le modèle des wilayas pour 2010 et pour 2019. Tipaza est-elle déjà au-dessus de la prévision ?
5. Dans la simulation, prenez 2 000 observations. L'intervalle robuste atteint-il 95 % ?
