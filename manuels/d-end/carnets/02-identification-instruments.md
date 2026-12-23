<!-- script: instrument -->
# Identification par instruments, en {langage}

Carnet du volume **D-END**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/02-identification-instruments.html).

## Le problème

De combien les achats de poisson baissent-ils quand le prix monte ? Le prix et la quantité se décident ensemble : une régression ordinaire ne montre pas la demande. Mais la mer fait bouger le prix sans changer l'envie d'acheter.

## La théorie

Si l'instrument $z$ n'est pas lié à l'erreur et s'il fait bouger $x$, alors $\beta = \operatorname{Cov}(z, y)/\operatorname{Cov}(z, x)$. Quand $z$ vaut 0 ou 1, c'est le rapport de deux écarts de moyennes. Avec d'autres variables, $\hat\beta = (Z'X)^{-1}Z'y$.

## À la main

Quatre jours construits pour l'exercice. Mer calme : prix 5 et 3, quantités 9 et 7. Forte mer : prix 7 et 5, quantités 7 et 5. Les moindres carrés donnent une pente de 0. L'instrument donne $(6 - 8)/(6 - 4) = -1$, la vraie pente.

## La vérification sur 97 jours de marché

Exécutez la cellule suivante. Les données viennent de Graddy (1995), distribuées avec le package R `wooldridge`.
<!-- code -->
## À vous

1. Vérifiez que `rapport` et `iv` sont égaux. Pourquoi ?
2. Comparez `iv_et` et `mco_et`. Le rapport est-il proche de $1/$`cor_zx` ?
3. Changez la définition de la forte mer : 4 pieds, puis 5 pieds. L'élasticité est-elle stable ?
4. Remplacez les vagues par `vent_avant`, la force du vent quelques jours plus tôt. L'instrument est-il aussi fort ?
