<!-- script: multiple -->
# La régression multiple, en {langage}

Carnet du volume **D-REG**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/04-multiple.html).

## Le problème

Les pays plus éduqués produisent plus par travailleur, mais ils ont aussi plus de capital. Que reste-t-il de l'effet de l'éducation *à capital égal* ? On écrit $y_i = \beta_0 + \beta_1 x_{i1} + \beta_2 x_{i2} + u_i$, où $y$, $x_1$ et $x_2$ sont les logarithmes de la production, du capital par travailleur et de l'indice de capital humain.

## La théorie

Soit $\hat r$ le résidu de la régression de $x_2$ sur $x_1$ et une constante. Alors (Frisch-Waugh-Lovell) :

$$\hat\beta_2 = \frac{\hat r'y}{\hat r'\hat r}.$$

Si l'on oublie $x_1$, la pente devient $\tilde\beta_2 = \hat\beta_2 + \hat\beta_1\hat\delta$, où $\hat\delta$ est la pente de $x_1$ sur $x_2$.

## À la main

Cinq magasins construits pour l'exercice : prix $x_1 = (1,2,3,4,5)$, publicité $x_2 = (0,2,1,2,5)$, ventes $y = (2,9,5,5,9)$.

$$X'X = \begin{pmatrix} 5 & 15 & 10 \\ 15 & 55 & 40 \\ 10 & 40 & 34 \end{pmatrix}, \quad X'y = \begin{pmatrix} 30 \\ 100 \\ 78 \end{pmatrix}, \quad \hat\beta = \begin{pmatrix} 5 \\ -1 \\ 2 \end{pmatrix}.$$

Avec le prix seul, la pente serait $+1 = -1 + 2 \times 1$.

## La vérification, sur 144 pays

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Comparez `humain` et `humain_fwl`, puis `humain_seul` et `decomposition`. Quels théorèmes vérifiez-vous ?
2. Comparez `humain` et `humain_sans_ven`. Que conclure sur le rôle d'un seul pays ?
3. Refaites le calcul à la main en remplaçant les données par les cinq magasins.
4. Ajoutez une quatrième colonne tirée au hasard. Que deviennent `R2` et `R2_ajuste` ?
