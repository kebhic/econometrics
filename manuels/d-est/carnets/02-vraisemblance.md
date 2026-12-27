<!-- script: vraisemblance -->
# Maximum de vraisemblance, en {langage}

Carnet du volume **D-EST**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/02-vraisemblance.html).

## Le problème

On choisit une loi pour des données. Quel paramètre prendre ? Et quelle loi ?

## La théorie

**La log-vraisemblance** : $\ell(\theta) = \sum_i\ln f(y_i; \theta)$. On cherche son maximum.

**La précision** : l'inverse de l'information, $-\ell''(\hat\theta)$.

**Comparer** : $\text{AIC} = 2p - 2\ell(\hat\theta)$. Le plus petit gagne.

## À la main

Trois durées : 2, 3 et 7 mois. $\ell(\lambda) = 3\ln\lambda - 12\lambda$. Le maximum est $\hat\lambda = 0{,}25$, et la durée moyenne est de 4 mois.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `lognormale`, `gamma`, `normale` et `exponentielle` : les 48 wilayas. `revenu` : les revenus coupés. `sim` et `forme` : la simulation.
<!-- code -->
## À vous

1. Ajoutez une durée de 20 mois. Que deviennent $\hat\lambda$ et son écart-type ?
2. Estimez les quatre lois pour la population des wilayas. Laquelle gagne ?
3. Pour les revenus, gardez seulement ceux qui dépassent 20 000 dollars, et changez la coupure. Retrouvez-vous les mêmes paramètres ?
4. Dans la simulation, prenez une loi plus dispersée que l'exponentielle. L'intervalle de la courbure est-il trop large ou trop court ?
