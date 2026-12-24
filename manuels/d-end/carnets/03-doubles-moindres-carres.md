<!-- script: dmc -->
# Doubles moindres carrés, en {langage}

Carnet du volume **D-END**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/03-doubles-moindres-carres.html).

## Le problème

Combien rapporte une année d'études ? Ceux qui étudient longtemps diffèrent des autres. Mais certains ont grandi près d'une université, et ont étudié plus longtemps pour cette raison.

## La théorie

Première étape : on projette $X$ sur les instruments, $\hat X = Z(Z'Z)^{-1}Z'X$. Seconde étape : $\hat\beta = (\hat X'\hat X)^{-1}\hat X'y$. Les résidus se calculent avec $X$, jamais avec $\hat X$. Quand les instruments ne sont pas corrélés entre eux, le résultat est une moyenne des estimations, avec des poids proportionnels à $\hat\pi_j^2$.

## À la main

Quatre observations construites pour l'exercice : $x = (4, 0, -2, -2)$, $y = (7, -3, -3, -1)$, $z_1 = (1, 1, -1, -1)$, $z_2 = (1, -1, 1, -1)$. La première étape donne $\hat x = (3, 1, -1, -3)$, et la seconde $24/20 = 1{,}2$. Les moindres carrés donnent 1,5.

## La vérification sur 3 010 hommes, puis sur le marché aux poissons

Exécutez la cellule suivante. Les données viennent de Card (1993) et de Graddy (1995), distribuées avec le package R `wooldridge`.
<!-- code -->
## À vous

1. Vérifiez que `deux`, `a_la_main` et `controle` sont égaux. Pourquoi ?
2. Comparez `deux_juste` et `deux_faux`. D'où vient la différence ?
3. Que devient l'estimation quand on oublie les contrôles à la première étape (`oubli`) ?
4. Utilisez seulement `cycle_court` comme instrument. Que se passe-t-il ?
