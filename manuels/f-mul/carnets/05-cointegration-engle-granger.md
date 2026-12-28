<!-- script: cointegration -->
# Cointégration : Engle-Granger, en {langage}

Carnet du volume **F-MUL**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/05-cointegration-engle-granger.html).

## Le problème

Deux séries montent ensemble pendant des années. Ont-elles un lien durable, ou est-ce le hasard ?

## La théorie

**La corde** : $x$ et $y$ se promènent, mais l'écart $z_t = y_t - \alpha - \beta x_t$ revient toujours vers 0.

**Deux étapes** : on estime la droite, puis on teste l'écart avec $\Delta z_t = \rho z_{t-1} + e_t$. Le seuil est plus sévère que pour une série seule : environ $-3{,}4$ avec deux séries.

**La correction d'erreur** : quand l'écart est grand, au moins une série bouge pour le réduire.

## À la main

Huit dates. La pente est $84/42 = 2$. L'écart est $1, 0, -1, -1, 0, 0, 1, 0$. Puis $\hat\rho = -3/4$, et $t = -2{,}2$. Avec huit dates, on ne peut pas conclure.

## La vérification

Exécutez la cellule suivante. `main`, `matrice` : les exemples. `petroles` : Brent et WTI. `monnaie`, `prix`, `les_trois` : l'Algérie. `sans_lien`, `puissance`, `pente` : des mondes où l'on connaît la vérité.
<!-- code -->
## À vous

1. Dessinez l'écart entre le Brent et le WTI. Où est-il le plus grand ?
2. Faites le test sur les années 2011 à 2019 seulement. La corde est-elle visible ?
3. Fabriquez deux promeneurs sans lien, et dessinez-les. Combien de fois croyez-vous voir un lien ?
4. Ajoutez une série de production à l'Algérie, si vous en trouvez une. Que devient le test ?
