<!-- script: structurel -->
# VAR structurels et identification, en {langage}

Carnet du volume **F-MUL**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/03-var-structurels.html).

## Le problème

Quand le pétrole chute sans prévenir, que devient la monnaie en Algérie, trimestre après trimestre ?

## La théorie

**L'idée** : les surprises d'un VAR sont des mélanges de chocs, $u_t = B\varepsilon_t$, avec $\Sigma = BB'$. Beaucoup de matrices $B$ donnent la même $\Sigma$. Il faut une hypothèse.

**La plus simple** : un ordre des séries. La première n'écoute personne à la même date. $B$ est alors un triangle.

**L'effet d'un choc** après $h$ dates est $\Theta_h = \Psi_h B$.

## À la main

Avec $\Sigma = \begin{pmatrix} 25 & 15 \\ 15 & 25 \end{pmatrix}$ et $x$ d'abord : $b_{11} = 5$, $b_{21} = 15/5 = 3$, $b_{22} = \sqrt{25 - 9} = 4$. Avec $z$ d'abord, le choc sur $x$ n'a aucun effet immédiat sur $z$. Les données sont les mêmes.

## La vérification

Exécutez la cellule suivante. `main`, `signes`, `long`, `courbe` : les exemples. `ordre`, `exogene`, `retards` : l'Algérie, avec plusieurs hypothèses. `effet` : les intervalles. `histoire` : les épisodes de 2008, 2014, 2020 et 2021. `simulation` : un cas où l'on connaît la vérité.
<!-- code -->
## À vous

1. Dans l'exemple à la main, mettez la covariance à 0. L'ordre compte-t-il encore ?
2. Affichez l'effet du pétrole après quatre ans au lieu de deux.
3. Dans la simulation, remplacez le $-2$ de la matrice par 0. L'ordre devient-il juste ?
4. Rendez l'instrument moins bon : multipliez son bruit par 5. Que devient l'intervalle ?
