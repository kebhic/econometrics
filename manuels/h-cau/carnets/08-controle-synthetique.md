<!-- script: jumeau -->
# Contrôle synthétique, en {langage}

Carnet du volume **H-CAU**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/08-controle-synthetique.html).

## Le problème

Un seul pays subit un choc. Comment savoir ce qu'il serait devenu sans lui ?

## La théorie

**Le jumeau** : une moyenne d'autres pays, avec des poids positifs dont la somme est 1.

**Les poids** : ceux qui suivent le mieux le pays touché avant le choc.

**Est-ce le hasard ?** On donne le choc à chaque autre pays, et on regarde le rang du vrai pays touché.

## À la main

Pays touché : 10, 12, puis 11. Donneur A : 8, 9, puis 12. Donneur B : 14, 18, puis 21. Avec deux tiers de A et un tiers de B, le jumeau vaut 10, 12, puis 15. L'effet est $-4$.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `tabac` : la Californie. `algerie` : le choc pétrolier de 1986. `large`, `etroite`, `stricte` : trois autres listes de donneurs. `sim` : le surajustement.
<!-- code -->
## À vous

1. Retirez la Corée du Sud et la Thaïlande de la liste. Que devient l'effet en Algérie ?
2. Placez le choc en 1983. Le jumeau s'écarte-t-il ?
3. Travaillez en dollars, et non en logarithme. Le résultat change-t-il ?
4. Dans la simulation, prenez 5 donneurs au lieu de 20. Le surajustement est-il plus faible ?
