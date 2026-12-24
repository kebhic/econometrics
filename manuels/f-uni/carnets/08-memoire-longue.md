<!-- script: memoire -->
# Mémoire longue, en {langage}

Carnet du volume **F-UNI**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/08-memoire-longue.html).

## Le problème

Quelle taille donner à un barrage sur le Nil, pour livrer chaque année le débit moyen ? Et le Nil a-t-il une mémoire longue, ou une rupture ?

## La théorie

**Réservoir** : étendue des sommes cumulées des écarts à la moyenne. Sans mémoire, $R/s \approx \sqrt{\pi n/2}$.

**Mémoire longue** : $(1 - L)^dy_t = \varepsilon_t$, avec $0 < d < 1/2$. Les autocorrélations s'effacent comme $l^{2d-1}$, et $\rho_l = \rho_{l-1}\frac{l - 1 + d}{l - d}$.

**Whittle local** : on estime $d$ avec les $m$ premières fréquences ; l'écart-type est $\frac{1}{2\sqrt m}$.

## À la main

Débits 5, 7, 6, 2 ; moyenne 5 ; sommes des écarts $0, 2, 3, 0$ ; $R = 3$ ; $s = \sqrt{14/4} = 1{,}87$ ; $R/s = 1{,}60$. Pour $d = 0{,}4$ : $\psi = 0{,}4 ; 0{,}28 ; 0{,}224$ et $\rho_1 = 0{,}4/0{,}6 = 0{,}67$.

## La vérification

Exécutez la cellule suivante ; comptez une à deux minutes. `main` : le calcul ci-dessus. `barrage` : le réservoir du Nil et la rupture, en centaines de millions de mètres cubes. `nil`, `monnaie`, `prix` : estimations de $d$, avec `rupt` après une rupture, et BIC de trois modèles. `acf` : autocorrélations et précision de la moyenne pour $d = 0{,}4$. `sim` : qui trompe qui ?
<!-- code -->
## À vous

1. Pour le Nil, quel modèle a le plus petit BIC ?
2. Gardez seulement les années après 1899. Quelle taille de réservoir faut-il ?
3. Dans la simulation, divisez le saut par deux. Le test de mémoire longue se trompe-t-il encore ?
4. Pourquoi l'écart-type de $\hat d$ dépend-il de $m$, et non de $n$ ?
