<!-- script: triple -->
# Triple différence et études d'événement, en {langage}

Carnet du volume **H-CAU**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/06-triple-difference.html).

## Le problème

Une région reçoit une réforme, et change aussi pour d'autres raisons. Comment séparer les deux ?

## La théorie

**La triple différence** : la double différence de la catégorie visée, moins celle de la catégorie non visée.

**L'hypothèse** : sans la réforme, l'erreur de tendance est la même pour les deux catégories.

**Le point de rupture** : $M^* = |\hat\delta|/(hV)$, où $V$ est la plus grande secousse d'avant.

## À la main

Les jeunes : $12 - 3 = 9$. Les adultes : $7 - 2 = 5$. La triple différence est 4.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `nuit`, `jour`, `an`, `alcool` : l'âge légal dans 45 États américains. `emploi`, `sud` : la solidité des chapitres 5 et 4. `test` : le test préalable.
<!-- code -->
## À vous

1. Refaites la triple différence en niveau, et non en logarithme.
2. Retirez 1984 des années d'avant. Que devient l'effet ?
3. Dans la simulation, mettez une pente de 0,1. Le test rassure-t-il plus souvent ?
4. Remplacez les 21-24 ans par les décès de jour des 18-20 ans. Est-ce une bonne catégorie de comparaison ?
