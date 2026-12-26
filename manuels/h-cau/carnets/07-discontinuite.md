<!-- script: seuil -->
# Régression sur discontinuité, en {langage}

Carnet du volume **H-CAU**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/07-discontinuite.html).

## Le problème

Une aide va aux familles sous un seuil de revenu. Comment mesurer son effet, alors que les aidés sont plus pauvres ?

## La théorie

**L'idée** : juste au seuil, les gens se ressemblent. Un saut du résultat vient de l'aide.

**Le calcul** : une droite de chaque côté, dans une fenêtre $h$, avec des poids $1 - |x - c|/h$. L'effet est l'écart entre les deux droites, au seuil.

**La fenêtre** : le biais est proche de $-\frac{h^2}{20}\Delta$, la variance de $\frac{4{,}8\,S}{nfh}$.

## À la main

Quatre familles, seuil de 20. Revenus 16 et 18, dépenses 14 et 13 : au seuil, 12. Revenus 22 et 24, dépenses 8 et 7 : au seuil, 9. Le saut est 3.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `panes`, `densite` : une aide en Uruguay. `elus` : des élections serrées. `sim` : le choix de la fenêtre. `ruse` : des tricheurs.
<!-- code -->
## À vous

1. Dans le PANES, essayez la fenêtre 0,012. Que devient le saut ?
2. Remplacez les poids par 1. Le résultat change-t-il beaucoup ?
3. Dans la simulation, mettez une courbure de 1 au lieu de 6. Quelle est la meilleure fenêtre ?
4. Mettez 5 % de familles rusées. Le test de densité les voit-il encore ?
