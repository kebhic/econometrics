<!-- script: sarima -->
# ARIMA et SARIMA, en {langage}

Carnet du volume **F-UNI**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/04-arima-sarima.html).

## Le problème

De combien les prix vont-ils monter à Alger le mois prochain ? Et le mois de Ramadan compte-t-il ?

## La théorie

**Double différence** : $w_t = (y_t - y_{t-1}) - (y_{t-12} - y_{t-13})$. **SARIMA** : $w_t = (1 + \theta L)(1 + \Theta L^{12})\varepsilon_t$.

**La saison s'apprend** : avec $\lambda = -\Theta$, la prévision d'un mois devient, l'année suivante, $\hat x_{t+12} = \hat x_t + (1 - \lambda)(x_t - \hat x_t)$.

**Ramadan** : $y_t = \beta R_t + u_t$, où $R_t$ est la part du Ramadan tombée dans le mois $t$.

## À la main

Trois hausses d'août : 0,4, puis 1,0, puis 1,6. Avec $\lambda = 0{,}6$ : $0{,}4 + 0{,}4 \times 0{,}6 = 0{,}64$, puis $0{,}64 + 0{,}4 \times 0{,}96 = 1{,}02$. Recopier l'an dernier donnerait 1,6 ; la moyenne donnerait 1,0.

## La vérification

Exécutez la cellule suivante ; comptez jusqu'à une minute. `main` : le calcul ci-dessus. `differences` : écarts-types et autocorrélations. `aucun`, `regulier`, `saison`, `deux`, `ramadan` : AIC, BIC, coefficients, tests des résidus. `placebo` : statistique $t$ des douze mois lunaires ; le neuvième est le Ramadan. `an2024` : l'année 2024 prévue fin 2023. `dehors` : erreurs hors échantillon à 1, 3 et 12 mois.
<!-- code -->
## À vous

1. Pourquoi le modèle sans Ramadan est-il refusé ?
2. Quel mois lunaire a le deuxième plus grand effet ? Proposez une explication, puis une façon de la tester.
3. À quel horizon la saison cesse-t-elle d'aider ?
4. Commencez l'évaluation en 2021 au lieu de 2019. Les conclusions changent-elles ?
