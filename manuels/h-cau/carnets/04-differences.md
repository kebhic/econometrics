<!-- script: evolutions -->
# Différences de différences, en {langage}

Carnet du volume **H-CAU**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/04-differences.html).

## Le problème

Une politique touche une région et pas une autre. Les deux régions étaient déjà différentes. Comment mesurer l'effet ?

## La théorie

**La double différence** : $\hat\delta = (\bar y_{11} - \bar y_{10}) - (\bar y_{01} - \bar y_{00})$.

**L'hypothèse** : sans la politique, les deux groupes auraient changé de la même quantité.

**Un nombre par groupe** : $\Delta_i = \bar y_{i,\text{après}} - \bar y_{i,\text{avant}}$. L'écart-type se calcule entre les groupes.

## À la main

La wilaya aidée passe de 40 à 52, l'autre de 50 à 57. L'effet est $12 - 7 = 5$ points.

## La vérification

Exécutez la cellule suivante. `main` : les petits exemples. `kentucky`, `michigan` : les arrêts de travail. `dons` : la Californie et 26 États. `sud`, `annee` : dix wilayas du Sud et 38 autres. `fausses_lois` : 2 000 lois inventées. `formation` : retour au chapitre 3.
<!-- code -->
## À vous

1. Pour le Sud, gardez seulement les années 2003 à 2013. Que devient l'effet ?
2. Changez le groupe : prenez dix wilayas des Hauts Plateaux. Voyez-vous aussi une chute en 2014 ?
3. Dans les fausses lois, passez de dix wilayas à une seule. Que devient l'écart-type par wilaya ?
4. Refaites les fausses lois avec les nombres de créations au lieu des logarithmes.
