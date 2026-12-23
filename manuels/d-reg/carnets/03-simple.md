<!-- script: simple -->
# La régression simple, en {langage}

Carnet du volume **D-REG**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/03-simple.html).

## Le problème

De combien la consommation par habitant $y_i$ diffère-t-elle, en moyenne, entre deux pays dont le PIB par habitant $x_i$ diffère de 1 000 dollars ? On écrit $y_i = \beta_0 + \beta_1 x_i + u_i$.

## La théorie

Avec $S_{xx} = \sum (x_i - \bar x)^2$ et $S_{xy} = \sum (x_i - \bar x)(y_i - \bar y)$ :

$$\hat\beta_1 = \frac{S_{xy}}{S_{xx}}, \qquad \hat\beta_0 = \bar y - \hat\beta_1\bar x, \qquad \mathbb V(\hat\beta_1 \mid x) = \frac{\sigma^2}{S_{xx}}, \qquad s^2 = \frac{1}{n-2}\sum \hat e_i^{\,2}.$$

## À la main

Sur cinq pays construits pour l'exercice, avec $x = (10,20,30,40,50)$ et $y = (12,19,29,36,44)$ :

$$S_{xx} = 1\,000, \quad S_{xy} = 810, \quad \hat\beta_1 = 0{,}81, \quad \hat\beta_0 = 28 - 0{,}81 \times 30 = 3{,}7.$$

## La vérification, sur 175 pays

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Multipliez `pente` par `pente_inverse`. Quel nombre de la sortie retrouvez-vous, et pourquoi ?
2. Comparez `pente` et `pente_163`. Que dit cet écart sur la forme de la relation ?
3. Refaites le calcul à la main ci-dessus en remplaçant les données par les cinq pays.
4. Écrivez les huit échantillons du chapitre et vérifiez que la moyenne des pentes vaut 2.
