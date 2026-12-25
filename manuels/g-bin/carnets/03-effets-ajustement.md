<!-- script: effets -->
# Effets marginaux et qualité de l'ajustement, en {langage}

Carnet du volume **G-BIN**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/03-effets-ajustement.html).

## Le problème

Un coefficient de logit ne se lit pas en points. Et « le modèle a raison dans 88 % des cas » ne prouve rien. Comment traduire, et comment juger ?

## La théorie

**Effet moyen** : la moyenne des $\hat p_i(1 - \hat p_i)\hat\beta_j$.

**Écart-type** : $\hat G'\hat V\hat G$, par la méthode delta.

**Aire sous la courbe** : part des paires (oui, non) où le modèle donne la plus grande probabilité au oui.

**Seuil** : dire oui si $p > c_f/(c_f + c_m)$, où $c_f$ est le coût d'une fausse alerte et $c_m$ celui d'un oui manqué.

## À la main

Oui : 0,8 ; 0,6 ; 0,3. Non : 0,7 ; 0,4 ; 0,2 ; 0,1. Douze paires, dont $4 + 3 + 2 = 9$ bien classées : l'aire est 0,75. Avec le seuil 0,5 : sensibilité 2/3, spécificité 3/4.

## La vérification

Exécutez la cellule suivante. `main` : les calculs ci-dessus. `effet`, `ecart`, `femme_moyenne`, `discret` : effets pour 753 femmes. `credit` : trois modèles du refus de crédit. `seuil` : trois seuils. `sim` : un modèle trop chargé, et la méthode delta.
<!-- code -->
## À vous

1. Calculez l'effet moyen de cinq années d'âge en plus avec la formule du vrai changement.
2. Dans le troisième modèle du crédit, cherchez le seuil qui donne le plus petit coût si un refus manqué coûte trois fois plus qu'une fausse alerte.
3. Dans la simulation, passez de 200 à 1 000 personnes. Les quinze variables inutiles font-elles encore des dégâts ?
4. Refaites les effets moyens avec un probit. Les différences sont-elles grandes ?
