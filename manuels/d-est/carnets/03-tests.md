<!-- script: tests -->
# Tests de Wald, du score et du rapport de vraisemblance, en {langage}

Carnet du volume **D-EST**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-est/03-tests.html).

## Le problème

Un grand modèle colle toujours mieux qu'un petit. Est-ce un vrai progrès, ou le hasard ?

## La théorie

**Rapport de vraisemblance** : $LR = 2[\ell(\hat\theta) - \ell(\tilde\theta)]$. C'est la hauteur perdue.

**Wald** : la distance entre $\hat\theta$ et l'hypothèse, au carré, divisée par la variance.

**Score** : la pente au point de l'hypothèse, au carré, divisée par l'information.

Sous $H_0$, les trois suivent un $\chi^2(q)$ quand $n$ est grand. Le seuil est 3,84 pour une contrainte.

## À la main

Sur 20 demandes de crédit, 6 sont acceptées. On teste $q = 0{,}5$. Wald : $0{,}04/0{,}0105 = 3{,}81$. Score : $16^2/80 = 3{,}20$. Rapport : 3,29. On ne rejette pas.

## La vérification

Exécutez la cellule suivante. `credit` et `durees` : les exemples. `forme` : la loi exponentielle contre la loi gamma, pour 48 wilayas. `vuong` : la lognormale contre la gamma. `logit` : le couple et la taille du ménage. `niveau`, `seuil` et `puissance` : la simulation.
<!-- code -->
## À vous

1. Prenez 60 crédits acceptés sur 200. Les trois tests se rapprochent-ils ?
2. Testez $k = 3$ pour les wilayas. Wald et le rapport donnent-ils la même décision ?
3. Dans le logit, retirez les carrés du revenu et de l'âge. Les tests changent-ils ?
4. Dans la simulation, prenez $n = 20$. Quel test est le plus proche de 5 % ?
