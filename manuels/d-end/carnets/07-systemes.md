<!-- script: ensemble -->
# Systèmes : SUR et triples moindres carrés, en {langage}

Carnet du volume **D-END**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/07-systemes.html).

## Le problème

Deux entreprises voisines subissent les mêmes chocs. Peut-on mieux estimer leurs équations en les traitant ensemble ?

## La théorie

**SUR.** Les erreurs d'une même année sont liées, avec une matrice $\Sigma$. On applique les moindres carrés généralisés aux équations empilées : $\hat\beta = [X'(\hat\Sigma^{-1} \otimes I)X]^{-1}X'(\hat\Sigma^{-1} \otimes I)y$.

**Triples moindres carrés.** La même formule, avec la projection sur les instruments $P_Z$ à la place de $I$.

**Le gain.** $\operatorname{Var}(SUR)/\operatorname{Var}(MCO) = (1 - \rho^2)/(1 - \rho^2r^2)$ : il faut des erreurs liées et des variables explicatives différentes.

## À la main

$x_1 = (1, 1, -1, -1)$, $y_1 = (3, 1, -3, -1)$, $x_2 = (1, -1, 1, -1)$, $y_2 = (5, -3, -3, 1)$. Les moindres carrés donnent 2 et 1. Avec $\hat\sigma_{12} = 3$ et $\hat\sigma_{22} = 10$, on retire $0{,}3\,\hat u_2$ de $y_1$ : la pente devient 1,7. La seconde reste 1.

## La vérification

Exécutez la cellule suivante. `ge` et `wh` : General Electric et Westinghouse ; `mco` et `sur` sont les coefficients, `se` et `se_sur` leurs écarts-types. `C`, `I`, `W` : consommation, investissement et salaires dans le modèle de Klein ; `dmc` et `tmc` sont les doubles et triples moindres carrés. `k` : effet d'une dépense publique, la première année (`an1`) et au plus haut (`max`, à la date `date`).
<!-- code -->
## À vous

1. De combien baissent les écarts-types avec SUR ? Pourquoi si peu, alors que `lien_rho` est grand ?
2. Quels coefficients du modèle de Klein changent le plus entre `dmc` et `tmc` ?
3. Comparez `erreurs_J` à 21,03, la limite à 5 % pour 12 degrés de liberté. Que faut-il en conclure ?
4. Donnez aux deux entreprises les mêmes variables explicatives. Que devient l'écart entre `mco` et `sur` ?
