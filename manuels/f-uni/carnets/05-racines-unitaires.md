<!-- script: racines -->
# Racines unitaires et tests ADF, PP, KPSS, en {langage}

Carnet du volume **F-UNI**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/05-racines-unitaires.html).

## Le problème

Un choc fait monter les prix à Alger. S'efface-t-il avec le temps, ou reste-t-il pour toujours ?

## La théorie

**Dickey et Fuller** : $\Delta y_t = \rho y_{t-1} + \varepsilon_t$. Si $\rho = 0$, il n'y a aucune force de rappel : c'est une racine unitaire. Le $t$ ne suit pas une loi normale ; avec une constante, le seuil à 5 % est environ $-2{,}9$.

**ADF** ajoute des variations passées. **PP** corrige le $t$. **KPSS** suppose le contraire, la stationnarité, et rejette quand $\frac{1}{n^2}\sum S_t^2/\hat\lambda^2$ est grand.

## À la main

Série 4, 2, 2, 0. $\hat\rho = -12/24 = -0{,}5$, résidus $0, 1, -1$, $s^2 = 1$, $t = -0{,}5/0{,}204 = -2{,}45$. KPSS : écarts $2, 0, 0, -2$, sommes $2, 2, 2, 0$, donc $12/(16 \times 2) = 0{,}375$.

## La vérification

Exécutez la cellule suivante ; comptez une à deux minutes. `main` : le calcul ci-dessus. `loi276` et `loi97` : seuils simulés ; `df1_5` est le seuil à 5 % avec une constante, `df2_5` avec une tendance. Puis cinq séries, avec statistiques et probabilités critiques. `puissance` : part des rejets selon la vraie valeur de $\varphi$. `fallacieuse` : faux effets entre deux marches sans lien.
<!-- code -->
## À vous

1. Pour quelle série les tests se contredisent-ils ?
2. Testez les prix sans tendance. La conclusion change-t-elle ?
3. Calculez la puissance avec $\varphi = 0{,}95$ et 400 dates.
4. Pourquoi le seuil avec tendance est-il plus éloigné de zéro ?
