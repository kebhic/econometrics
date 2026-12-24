<!-- script: tests -->
# Tests d'exogénéité et de suridentification, en {langage}

Carnet du volume **D-END**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/05-tests-exogeneite.html).

## Le problème

Un instrument coûte cher en précision. En avait-on besoin ? Et quand on en a plusieurs, se contredisent-ils ?

## La théorie

**Hausman.** On compare les moindres carrés et les doubles moindres carrés : $H = (\hat\beta - \hat\beta_{MCO})^2/(\hat V - \hat V_{MCO})$. En pratique, on ajoute $\hat v = x - \hat x$ à la régression et on regarde son $t$ robuste.

**Sargan.** On régresse les résidus $\hat u$ sur les instruments : $S = nR^2$ suit un $\chi^2(\ell - 1)$ si tous les instruments sont valides. Le test ne voit que les désaccords entre instruments.

## À la main

Avec $x = (4, 0, -2, -2)$ et $y = (7, -3, -3, -1)$, les résidus $y - 1{,}2x$ valent 2,2, $-3$, $-0{,}6$ et 1,4. Leur projection sur les instruments a pour somme des carrés 3,2. Donc $S = 3{,}2/(16{,}16/4) = 0{,}79$.

## La vérification

Exécutez la cellule suivante. Pour chaque cas : `_H` est la statistique de Hausman, `_t` le $t$ robuste de $\hat v$, `_F` le $F$ de la première étape, `_S` la statistique de Sargan et `_SR` sa version robuste.
<!-- code -->
## À vous

1. Pour quels cas le test de Sargan rejette-t-il ? Les limites sont 3,84 pour deux instruments, 7,81 pour quatre et 9,49 pour cinq.
2. Vérifiez que `_ecart` est égal à `_mco` moins `_iv`.
3. Pourquoi `jours_S` est-il petit, alors que `jours_iv` est absurde ? Regardez `jours_F`.
4. Retirez `vent_avant` des instruments de la mer. Que devient $S$ ? Est-ce une bonne façon de faire ?
