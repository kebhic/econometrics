<!-- script: ruptures -->
# Ruptures structurelles et racines unitaires, en {langage}

Carnet du volume **F-UNI**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-uni/06-ruptures-structurelles.html).

## Le problème

La croissance de la monnaie M2 a ralenti en Algérie. Quand ? Et ce changement explique-t-il le désaccord entre les tests du chapitre 5 ?

## La théorie

**Date connue** : $F(k) = \frac{\text{SCR}_0 - \text{SCR}_1(k)}{\text{SCR}_1(k)/(n - 2)}$, avec $\text{SCR}_0 - \text{SCR}_1(k) = \frac{k(n - k)}{n}(\bar y_1 - \bar y_2)^2$. Seuil à 5 % : 3,84.

**Date cherchée** : on garde le plus grand $F$. Le seuil devient 8,36 pour 275 dates.

**Zivot et Andrews** : test de racine unitaire avec un saut et un changement de pente, à la date la plus défavorable.

## À la main

Série 1, 3, 2, 6, 8, 7. $\text{SCR}_0 = 41{,}5$. En coupant après la troisième valeur : moyennes 2 et 7, $\text{SCR}_1 = 4$, donc $F = 37{,}5/(4/4) = 37{,}5$.

## La vérification

Exécutez la cellule suivante ; comptez une à deux minutes. `main` : le calcul ci-dessus, pour chaque coupure. `loi` : seuils simulés du plus grand $F$. `monnaie` et `prix` : date (201204 veut dire avril 2012), moyennes, marge sur la date, KPSS avant et après la rupture. `deux` : deux ruptures. `zivot` : test de racine unitaire avec rupture. `saut` : l'effet d'un saut sur ADF.
<!-- code -->
## À vous

1. Quelle date choisit la version robuste, `dateW` ?
2. Écartez 10 % des dates à chaque bout au lieu de 15 %. Que devient le seuil ?
3. Doublez la taille de la rupture dans la simulation des dates. La marge diminue-t-elle ?
4. Pourquoi KPSS a-t-il un seuil plus bas quand on retire deux moyennes ?
