<!-- script: grappes -->
# Inférence par grappes, en {langage}

Carnet du volume **D-DIA**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/05-inference-par-grappes.html).

## Le problème

5 786 élèves, mais 79 écoles. Les élèves d'une même école se ressemblent. Combien d'informations avons-nous ?

## La théorie

Pour une moyenne, $\mathbb V(\bar y) = \frac{\sigma^2}{n}[1 + (m-1)\rho]$. Pour une pente, on additionne d'abord dans chaque groupe, $s_g = X_g'\hat e_g$, puis on calcule $c\,(X'X)^{-1}\big(\sum_g s_gs_g'\big)(X'X)^{-1}$ avec $c = \frac{G}{G-1}\cdot\frac{n-1}{n-k}$.

## À la main

Quatre écoles construites pour l'exercice. Sans programme : notes (8, 10) et (12, 14). Avec programme : (13, 15) et (17, 19). La pente est 5. L'écart-type classique est 1,83 ($t = 2{,}74$). L'écart-type par école est 2,49 ($t = 2{,}00$, seuil 3,18).

## La vérification sur l'expérience STAR

Exécutez la cellule suivante. Les données viennent du fichier public du projet STAR (Achilles et coll., 2008).
<!-- code -->
## À vous

1. Pourquoi `fille_rapport` est-il proche de 1, et `rural_rapport` proche de 4 ?
2. Comparez `petite_gr` et `petite_classe`. Pourquoi un regroupement plus fin donne-t-il un écart-type plus grand ?
3. Refaites le calcul avec les quatre écoles de l'exemple à la main.
4. Gardez seulement les dix premières écoles. Que devient `rural_gr` ? Peut-on s'y fier ?
