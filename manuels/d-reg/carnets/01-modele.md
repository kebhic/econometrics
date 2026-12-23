<!-- script: conditionnelle -->
# Qu'est-ce qu'un modèle économétrique ? En {langage}

Carnet du volume **D-REG**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/01-modele.html).

## Le problème

Le taux d'analphabétisme $y_i$ varie beaucoup entre les 48 wilayas d'Algérie en 2008. Quelle part de cette dispersion la zone géographique explique-t-elle ?

## La théorie

On écrit $y = m(x) + u$ avec $m(x) = \mathbb E(y \mid x)$. L'estimateur de $m$ est la moyenne de chaque groupe. Avec la matrice $D$ des indicatrices :

$$\hat\mu = (D'D)^{-1}D'y, \qquad D'\hat e = 0, \qquad \text{SCT} = \text{SCE} + \text{SCI}.$$

## À la main

Sur huit communes construites pour l'exercice, avec les taux 20, 24, 28 (zone A), 14, 18 (zone B), 10, 12, 14 (zone C) :

$$\hat\mu = \begin{pmatrix} 72/3 \\ 32/2 \\ 36/3 \end{pmatrix} = \begin{pmatrix} 24 \\ 16 \\ 12 \end{pmatrix}, \qquad 270 = 222 + 48.$$

## La vérification, sur les 48 wilayas

Exécutez la cellule suivante. Source : ONS, RGPH 2008. Le regroupement en trois zones est celui du cours.
<!-- code -->
## À vous

1. Quelle zone a le taux moyen le plus élevé ? De combien dépasse-t-elle la moyenne ?
2. Pourquoi `moyenne` et `moyenne_pop` diffèrent-elles ?
3. Comparez `pente` et `pente_plateaux`. Que concluez-vous sur le choix des variables ?
4. Refaites le calcul à la main ci-dessus dans une nouvelle cellule.
