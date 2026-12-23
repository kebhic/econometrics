<!-- script: inference -->
# Tests et intervalles de confiance, en {langage}

Carnet du volume **D-REG**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/06-inference.html).

## Le problème

Dans 144 pays, le capital humain a-t-il un effet sur la production, à capital et emploi égaux ? Les rendements d'échelle sont-ils constants ? On écrit $\ln Q_i = \beta_0 + \beta_1\ln K_i + \beta_2\ln L_i + \beta_3\ln h_i + u_i$.

## La théorie

$$t = \frac{\hat\beta_j - \beta_j^0}{\operatorname{et}(\hat\beta_j)} \sim t_{n-k}, \qquad F = \frac{(\text{SCR}_0 - \text{SCR})/q}{\text{SCR}/(n-k)} \sim F_{q,n-k}.$$

Les p-valeurs sont des rapports d'aires sous $\sin^{q-1}\theta\,\cos^{\nu-1}\theta$, avec $\nu = n - k$.

## À la main

Cinq magasins construits pour l'exercice : $\hat\beta_2 = 2$, $s^2 = 5$, deux degrés de liberté.

$$\operatorname{et} = \sqrt{5 \times 50/200} \approx 1{,}118, \quad t \approx 1{,}789, \quad p = 1 - \sqrt{3{,}2/5{,}2} \approx 0{,}216.$$

Avec Fisher : $F = (26 - 10)/5 = 3{,}2 = t^2$.

## La vérification, sur 144 pays

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Comparez `p_valeur` et `p_robuste`. Quelle hypothèse sépare ces deux nombres ?
2. Testez que l'élasticité du capital vaut 1/3.
3. Calculez l'intervalle à 99 % du capital humain. Contient-il zéro ?
4. Refaites le calcul à la main : retrouvez $p \approx 0{,}216$ pour les cinq magasins.
