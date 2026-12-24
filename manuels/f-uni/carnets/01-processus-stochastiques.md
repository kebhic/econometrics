<!-- script: processus -->
# Processus stochastiques et stationnarité, en {langage}

Carnet du volume **F-UNI**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/01-processus-stochastiques.html).

## Le problème

L'indice des prix d'Alger a pour moyenne 168 sur 2002 à 2024. Ce chiffre a-t-il un sens ? Et combien d'informations y a-t-il vraiment dans 264 mois d'inflation ?

## La théorie

**Stationnarité.** Moyenne et variance constantes, covariance qui ne dépend que de l'écart entre les dates.

**AR(1)** : $y_t = \varphi y_{t-1} + \varepsilon_t$, variance $\sigma^2/(1 - \varphi^2)$, autocorrélation $\varphi^l$. **Marche au hasard** : $\varphi = 1$, variance $t\sigma^2$.

**Observations utiles** : $n\,(1 - \varphi)/(1 + \varphi)$. **Somme glissante** de $m$ termes : autocorrélation $1 - l/m$.

## À la main

Avec $\varphi = 0{,}5$ et $\sigma^2 = 3$, la variance est $3/0{,}75 = 4$. Cent dates en valent $100 \times 0{,}5/1{,}5 = 33$. L'écart-type de la moyenne est 0,35, et non 0,20.

## La vérification

Exécutez la cellule suivante. `indice`, `mensuelle`, `annuelle` : moyennes et écarts-types des deux moitiés, autocorrélations à 1 et 12 mois. `utile` : précision de l'inflation moyenne. `saison` : hausse moyenne de quelques mois. `tendance` : droite ajustée et marche avec dérive. `hasard` : 2 000 paires de marches au hasard sans lien.
<!-- code -->
## À vous

1. Laquelle des trois séries a des moitiés semblables ?
2. Comparez `annuelle_rho1` à $11/12$. Qu'en concluez-vous ?
3. Calculez la moyenne de chaque mois de l'année. Les prix montent-ils au même rythme toute l'année ?
4. Dans la simulation, remplacez 100 dates par 400. La part des faux liens augmente-t-elle ?
