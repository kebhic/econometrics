<!-- script: spectre -->
# Analyse spectrale, en {langage}

Carnet du volume **F-UNI**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/07-analyse-spectrale.html).

## Le problème

L'Algérie vit avec deux calendriers : l'année solaire, 12 mois, et l'année lunaire, 11,64 mois. Peut-on retrouver la seconde dans les prix, sans donner aucune date à l'ordinateur ?

## La théorie

**Périodogramme** : $I(\omega) = \frac1n\big[(\sum e_t\cos\omega t)^2 + (\sum e_t\sin\omega t)^2\big]$, avec $e_t = y_t - \bar y$. Pour $n$ impair, $\sum e_t^2 = 2\sum_jI(\omega_j)$ : chaque onde a sa part de la variance.

**Séparer deux ondes** : l'écart de leurs fréquences doit dépasser $1/n$.

**Filtre** : $f_x(\omega) = |H(\omega)|^2f_y(\omega)$. Appliqué à une marche au hasard, le filtre de Hodrick et Prescott fabrique un cycle de sept ans et demi.

## À la main

Série 7, 2, 3, 4 ; écarts $3, -2, -1, 0$. Période 4 : cosinus $4$, sinus $-2$, $I = 20/4 = 5$. Période 2 : $I = 16/4 = 4$. Partage : $2 \times 5 + 4 = 14 = 9 + 4 + 1$.

## La vérification

Exécutez la cellule suivante ; comptez une à deux minutes. `main` : le calcul ci-dessus. `loi` : longueur de l'année lunaire, et seuils simulés. `prix` et `monnaie` : trois plus hautes barres, partage de la variance, tests, meilleure longueur d'année. `n101`, `n401`, `n1601` : précision d'une barre et d'une moyenne de barres. `hp` : le cycle fabriqué par le filtre.
<!-- code -->
## À vous

1. Quelle est la meilleure longueur d'année pour les prix ? Et pour la monnaie ?
2. Gardez seulement les 120 derniers mois. L'année lunaire se voit-elle encore ?
3. Ajoutez la première harmonique dans la recherche. Que se passe-t-il près de 12 mois ?
4. Changez le réglage du filtre. La période du faux cycle suit-elle la formule ?
