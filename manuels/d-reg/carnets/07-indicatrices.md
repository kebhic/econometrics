<!-- script: indicatrices -->
# Variables indicatrices et interactions, en {langage}

Carnet du volume **D-REG**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/07-indicatrices.html).

## Le problème

Un travailleur produit moins en Afrique que dans le reste du monde. Est-ce parce que la relation entre capital et production est différente, ou parce qu'il y a moins de capital ?

## La théorie

Avec $D_i = 1$ pour l'Afrique et 0 sinon : $y_i = \beta_0 + \beta_1x_i + \delta_0D_i + \delta_1D_ix_i + u_i$. L'écart entre les groupes est $\delta_0 + \delta_1x$. Une seule droite suffit si $\delta_0 = \delta_1 = 0$ (test de Chow).

## À la main

Six ouvriers construits pour l'exercice. Non formés : $x = (1,2,3)$, $y = (2,4,3)$, droite $2 + 0{,}5x$. Formés : $x = (1,2,3)$, $y = (4,5,9)$, droite $1 + 2{,}5x$. Donc $\hat\delta_0 = -1$, $\hat\delta_1 = 2$, et l'écart est $-1 + 2x$.

## La vérification, sur 144 pays

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Pourquoi `pente_afrique` et `pente_separee` sont-elles égales ?
2. Remplacez l'Afrique par l'Europe dans la définition de `D`. Que devient le test de Chow ?
3. Prenez l'Asie comme référence des continents. Qu'est-ce qui change, et qu'est-ce qui ne change pas ?
4. Refaites le calcul à la main avec les six ouvriers.
