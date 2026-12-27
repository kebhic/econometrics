<!-- script: pertes -->
# M-estimation, en {langage}

Carnet du volume **D-EST**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/01-m-estimation.html).

## Le problème

Moyenne, médiane, régression, logit : peut-on tout calculer avec une seule recette ?

## La théorie

**L'estimation** : $\hat\theta = \arg\min_\theta \frac1n\sum_i\rho(w_i, \theta)$. La perte $\rho$ est le prix d'une erreur.

**L'écart-type sandwich** : $\frac1n\hat A^{-1}\hat B\hat A^{-1}$, avec la courbure $A$ et le bruit du score $B$.

**Newton** : $\theta_{k+1} = \theta_k + \hat A^{-1}\bar\psi(\theta_k)$.

## À la main

Cinq nombres : 1, 2, 3, 4 et 20. La moyenne est 6, la médiane 3. Huber, avec $c = 3$, donne 3,25 en un seul pas depuis la médiane.

## La vérification

Exécutez la cellule suivante. `main` et `newton` : les exemples. `wilayas` et `sans_max` : l'Algérie. `epargne` et `eligible` : les ménages américains. `sim` : la simulation.
<!-- code -->
## À vous

1. Ajoutez un nombre énorme aux cinq premiers. Que deviennent les trois réponses ?
2. Pour les wilayas, mettez $c = 5$. Quelle réponse connue retrouvez-vous ?
3. Écrivez le score de Poisson, et donnez-le à `m_estimer`.
4. Dans la simulation, prenez une loi penchée, comme $e^z$. Les trois méthodes ont-elles encore la même cible ?
