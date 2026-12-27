<!-- script: var -->
# Modèles VAR, en {langage}

Carnet du volume **F-MUL**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/01-modeles-var.html).

## Le problème

Le pétrole, la monnaie et les prix bougent ensemble en Algérie. Comment les étudier sans décider d'avance qui agit sur qui ?

## La théorie

**Le modèle** : $y_t = c + A_1y_{t-1} + \dots + A_py_{t-p} + u_t$. Chaque série dépend de son passé et du passé des autres.

**La stabilité** : les valeurs propres de la matrice compagne sont plus petites que 1.

**L'estimation** : une régression ordinaire par équation, $\hat B = (Z'Z)^{-1}Z'Y$.

## À la main

Avec $A = \begin{pmatrix} 0{,}5 & 0{,}2 \\ 0{,}1 & 0{,}4 \end{pmatrix}$, on part de $(1, 0)$. À la date 1 : $(0{,}5 ;\ 0{,}1)$. À la date 2 : $(0{,}27 ;\ 0{,}09)$. Les valeurs propres sont 0,6 et 0,3 : le système est stable.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `serie`, `ordre`, `eq` : l'Algérie. `robuste` : d'autres périodes. `surprise` : 10 % de plus sur le pétrole. `prevision` et `dehors` : les prévisions. `simulation` : le test des critères.
<!-- code -->
## À vous

1. Partez de $(0, 1)$ au lieu de $(1, 0)$ dans l'exemple. Quelle série bouge le plus ?
2. Estimez un VAR(1), puis un VAR(4). L'effet du pétrole change-t-il ?
3. Retirez les prix du modèle. La monnaie est-elle mieux prévue ?
4. Dans la simulation, prenez 200 trimestres. Que répond le BIC ?
