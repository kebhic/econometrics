<!-- script: robuste -->
# Hétéroscédasticité et variances robustes, en {langage}

Carnet du volume **D-DIA**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/02-heteroscedasticite.html).

## Le problème

La dépense alimentaire des ménages riches varie beaucoup plus que celle des ménages pauvres. Que valent alors nos écarts-types ?

## La théorie

La vraie variance est $(X'X)^{-1}X'\Omega X(X'X)^{-1}$. White (1980) remplace $\sigma_i^2$ par $\hat e_i^2$. La version HC3 utilise $\hat e_i^2/(1 - h_{ii})^2$, où $h_{ii}$ est le levier.

## À la main

Six exploitations construites pour l'exercice : $x = (1,1,1,1,4,4)$, $y = (3,5,3,5,9,17)$. La pente est 3 et les résidus sont $(-1,1,-1,1,-4,4)$. La variance classique est $9/12 = 0{,}75$ ; HC0 donne $132/144 = 0{,}92$ ; HC2 donne 1,81.

## La vérification, sur 235 ménages

Exécutez la cellule suivante. Les données d'Engel viennent de Koenker et Bassett (1982).
<!-- code -->
## À vous

1. Comparez `et_cl` et `et_hc3`, puis `log_cl` et `log_hc3`. Que change le logarithme ?
2. Retirez le ménage dont le revenu est le plus élevé. Que deviennent la pente et HC3 ?
3. Refaites le calcul à la main avec les six exploitations.
4. Simulez des erreurs de variance constante. Les écarts-types classique et robuste sont-ils proches ?
