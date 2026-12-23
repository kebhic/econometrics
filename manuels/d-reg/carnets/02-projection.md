<!-- script: mco -->
# Les moindres carrés comme projection orthogonale, en {langage}

Carnet du volume **D-REG**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/02-projection.html).

## Le problème

Comment la dépense alimentaire $y_i$ d'un ménage varie-t-elle avec son revenu $x_i$ ? On écrit $y_i = \beta_0 + \beta_1 x_i + u_i$, soit $y = X\beta + u$. La loi d'Engel correspond à $\beta_0 > 0$.

## La théorie

Le résidu est perpendiculaire aux colonnes de $X$ : $X'(y - X\hat\beta) = 0$. On en tire

$$\hat\beta = (X'X)^{-1}X'y, \qquad s^2 = \frac{\hat e'\hat e}{n-k}, \qquad \widehat{\mathbb V}(\hat\beta) = s^2 (X'X)^{-1}.$$

## À la main

Sur cinq ménages construits pour l'exercice, avec $x = (2,4,6,8,10)'$ et $y = (2,3,3,5,7)'$ :

$$X'X = \begin{pmatrix} 5 & 30 \\ 30 & 220 \end{pmatrix}, \quad X'y = \begin{pmatrix} 20 \\ 144 \end{pmatrix}, \quad \hat\beta = \frac{1}{200}\begin{pmatrix} 80 \\ 120 \end{pmatrix} = \begin{pmatrix} 0{,}4 \\ 0{,}6 \end{pmatrix}.$$

## La vérification, sur 235 ménages réels

Exécutez la cellule suivante. Les données viennent de Koenker et Bassett (1982).
<!-- code -->
## À vous

1. Vérifiez que la constante est positive. Que dit alors la loi d'Engel ?
2. Comparez `et_pente` et `hc1_pente`. Quelle hypothèse est mise en doute ?
3. Refaites le calcul à la main ci-dessus en remplaçant les données par les cinq ménages.
4. Divisez le revenu par 100. Quelles lignes de la sortie changent, et pourquoi ?
