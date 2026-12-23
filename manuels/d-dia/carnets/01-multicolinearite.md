<!-- script: colinearite -->
# Multicolinéarité, en {langage}

Carnet du volume **D-DIA**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/01-multicolinearite.html).

## Le problème

Aux États-Unis, de 1947 à 1962, le PNB, les prix et la population ont augmenté ensemble. Peut-on mesurer l'effet de chacun sur l'emploi ?

## La théorie

$\mathbb V(\hat\beta_j) = \frac{\sigma^2}{S_{jj}} \times \text{VIF}_j$, avec $\text{VIF}_j = \frac{1}{1 - R_j^2} = (R^{-1})_{jj}$, où $R$ est la matrice des corrélations. Pour un effet combiné, $\mathbb V(c'\hat\beta) = \sigma^2c'(X'X)^{-1}c$.

## À la main

Quatre magasins construits pour l'exercice : $x_1 = (1,3,5,7)$, $x_2 = (2,2,4,8)$, $y = (8,16,20,40)$. On trouve $S_{11} = 20$, $S_{22} = 24$, $S_{12} = 20$, donc $r^2 = 5/6$ et VIF = 6. Les coefficients sont 2 et 3. Leur somme a une variance estimée de 1, contre 6 et 5 pour chacun.

## La vérification, sur deux jeux de données réelles

Exécutez la cellule suivante. Les données viennent de Longley (1967) et de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Comparez `pnb_6` et `pnb_3`, puis leurs écarts-types. Quelle question chaque modèle pose-t-il ?
2. Retirez une autre année que 1962. Quels coefficients changent de signe ?
3. Comparez `et_somme` et `et_ecart`. Lequel est petit, et pourquoi ?
4. Refaites le calcul à la main avec les quatre magasins, puis changez une vente d'une unité.
