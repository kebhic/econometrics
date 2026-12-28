<!-- script: projections -->
# Projections locales, en {langage}

Carnet du volume **F-MUL**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/04-projections-locales.html).

## Le problème

Un choc sur le pétrole : que devient la monnaie en Algérie, un an, puis deux ans plus tard ? Peut-on répondre sans croire à un VAR ?

## La théorie

**L'idée** : une régression par délai $h$, $y_{t+h} = \alpha_h + \theta_h x_t + \text{passé} + e_{t+h}$. Les coefficients $\theta_0, \theta_1, \dots$ dessinent la réponse.

**L'écart-type** : avec le passé dans la régression, un écart-type robuste suffit.

**Le prix** : moins d'hypothèses, mais plus d'incertitude.

## À la main

Huit chocs de $+1$ ou $-1$. Les sommes $\sum x_t y_{t+h}$ valent 16, 12 et 4. On divise par 8 : l'effet est 2, puis 1,5, puis 0,5.

## La vérification

Exécutez la cellule suivante. `main`, `prudence` : les exemples. `monnaie`, `prix` : l'Algérie. `retards`, `periode` : d'autres choix. `signe` : les hausses et les baisses. `juste`, `oubli` : deux mondes où l'on connaît la vérité.
<!-- code -->
## À vous

1. Calculez l'effet du pétrole sur la monnaie après trois ans. Combien de dates reste-t-il ?
2. Retirez les retards de la régression. L'effet change-t-il ?
3. Dans le second monde, donnez quatre retards au VAR. Trouve-t-il l'effet ?
4. Séparez les hausses et les baisses pour la monnaie, sans la crise de 2008-2009.
