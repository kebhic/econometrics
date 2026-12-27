<!-- script: exposition -->
# Instruments de type shift-share, en {langage}

Carnet du volume **H-CAU**, chapitre 9. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/09-shift-share.html).

## Le problème

Un choc national touche certaines régions plus que d'autres. Comment s'en servir pour mesurer un effet ?

## La théorie

**L'exposition** : $z_\ell = \sum_k s_{\ell k}\,g_k$, la moyenne des chocs avec les parts de la région comme poids.

**L'équation par secteur** : on trouve exactement le même effet avec les secteurs. Le vrai nombre d'observations est le nombre de chocs.

**Les chocs utiles** : $\big(\sum_k s_k\big)^2 / \sum_k s_k^2$.

## À la main

Région A : parts 0,6 et 0,1. Région B : parts 0,2 et 0,3. Chocs : 10 et 2. Les expositions sont 6,2 et 2,6. Avec des importations de 5 et 2, et un emploi de $-4$ et $-1$, l'effet est $-1$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `chine`, `secteurs`, `rotemberg` : le choc chinois. `angem` : le microcrédit en Algérie. `faux` : de faux chocs.
<!-- code -->
## À vous

1. Dans le choc chinois, retirez la période 1990-2000. Que devient l'effet ?
2. Pour l'ANGEM, réunissez le commerce et les services. Les chocs utiles changent-ils ?
3. Trouvez la wilaya qui a la meilleure structure, et celle qui a le meilleur effet local.
4. Dans la simulation, mettez 500 régions au lieu de 200. Le test habituel devient-il meilleur ?
