<!-- script: experience -->
# Expériences randomisées, en {langage}

Carnet du volume **H-CAU**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/02-experiences.html).

## Le problème

Des chômeurs formés gagnent 1 794 dollars de plus que les autres. Est-ce la formation, ou la chance du tirage ?

## La théorie

**L'écart** : $\hat\tau = \bar y_1 - \bar y_0$, avec la variance $\frac{S_1^2}{n_1} + \frac{S_0^2}{n_0}$.

**Le test de Fisher** : on refait le tirage. $P$ est la part des tirages aussi extrêmes que le vrai.

**La taille** : $\delta = 2{,}8\,\sigma/\sqrt{n\,p(1 - p)}$. Avec des groupes de $m$, on multiplie $n$ par $1 + (m - 1)\rho$.

## À la main

Traités : 9, 7, 8. Autres : 5, 6, 4. L'écart est de 3. Il y a 20 tirages possibles ; deux sont aussi extrêmes : $P = 0{,}10$.

## La vérification

Exécutez la cellule suivante. `main` : les calculs ci-dessus. `formation`, `equilibre` : 445 candidats. `assurance` : 1 410 riziculteurs. `suivi` : 5 786 élèves. `sim` : trois plans d'expérience. `taille` : puissance et exagération.
<!-- code -->
## À vous

1. Refaites le test de Fisher avec la médiane à la place de la moyenne.
2. Retirez la moitié des hameaux au hasard. L'effet des voisins est-il encore net ?
3. Pour les petites classes, calculez les bornes en séparant les écoles.
4. Dans la simulation, prenez une variable qui n'explique rien. Les paires sont-elles encore utiles ?
