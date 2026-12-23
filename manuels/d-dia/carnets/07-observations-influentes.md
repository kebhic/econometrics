<!-- script: influence -->
# Observations influentes et estimation robuste, en {langage}

Carnet du volume **D-DIA**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/07-observations-influentes.html).

## Le problème

Quand le PIB par habitant augmente, de combien augmente la consommation ? Trois pays sur 175 suffisent à changer la réponse.

## La théorie

Le levier est $h_{ii} = x_i'(X'X)^{-1}x_i$. Sans l'observation $i$, l'estimateur devient $\hat\beta - \frac{(X'X)^{-1}x_i\hat e_i}{1 - h_{ii}}$. Une droite résistante donne moins de poids aux grands résidus, en partant de la médiane des pentes entre couples de points.

## À la main

Cinq points construits pour l'exercice : $x = (0,1,2,3,9)$, $y = (1,3,5,7,9)$. Les MCO donnent $2{,}6 + 0{,}8x$. Le cinquième point a un levier de 0,92 et un résidu de $-0{,}8$. Sans lui, la pente est $0{,}8 + 1{,}2 = 2$. La médiane des dix pentes entre couples est aussi 2.

## La vérification sur 175 pays et 48 wilayas

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 et de l'ONS (recensement de 2008).
<!-- code -->
## À vous

1. Comparez `pente`, `sans_trois` et `tukey`. Laquelle retenez-vous, et pourquoi ?
2. Comparez les mêmes nombres en logarithmes. Que constate-t-on ?
3. Affichez les noms des pays dont le poids de Tukey est inférieur à 0,05. Qu'ont-ils en commun ?
4. Refaites le calcul avec les cinq points de l'exemple à la main.
