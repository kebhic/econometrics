<!-- script: bayesien -->
# VAR bayésiens et de grande taille, en {langage}

Carnet du volume **F-MUL**, chapitre 9. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/09-var-bayesiens.html).

## Le problème

Un VAR avec neuf séries et quatre retards a 333 coefficients. Avec 200 dates, il apprend le hasard. Comment garder toutes les séries ?

## La théorie

**L'idée de départ** : chaque série dépend de son dernier niveau, et les autres effets sont proches de zéro. L'écart-type de départ est $\frac{\lambda}{l}\frac{\sigma_i}{\sigma_j}$ au retard $l$.

**Le mélange** : $\bar B = (X'X + W)^{-1}(X'Y + W B_0)$. C'est une régression ordinaire avec quelques lignes inventées.

**La force** $\lambda$ : on garde celle qui rend les données les plus probables.

## À la main

Quatre dates donnent $\sum x^2 = 4$ et $\sum xy = 2$, donc $\hat b = 0{,}5$. L'idée « effet nul » avec un poids de 4 donne $2/8 = 0{,}25$. L'idée « effet de 1 » donne $6/8 = 0{,}75$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `us` : la force choisie. `examen` : les erreurs de prévision. `duel` : les différences dépassent-elles le hasard ? `alg` et `tirages` : le pétrole et la monnaie. `monde` : des cas où l'on connaît la vérité.
<!-- code -->
## À vous

1. Dans le monde `calme`, prenez $d_i = 1$ au lieu de 0. Que devient l'intervalle de l'effet propre ?
2. Aux États-Unis, retirez la monnaie. Les prévisions changent-elles ?
3. En Algérie, mettez douze retards. L'effet du pétrole change-t-il ?
4. Ajoutez une série tirée au hasard. Le VAR ordinaire en souffre-t-il plus que le VAR bayésien ?
