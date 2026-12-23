<!-- script: sources -->
# Sources d'endogénéité, en {langage}

Carnet du volume **D-END**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/01-sources-endogeneite.html).

## Le problème

Une formation aide-t-elle à gagner plus ? Un tirage au sort répond oui. Une comparaison avec une enquête répond non. Les formés sont pourtant les mêmes.

## La théorie

Quand $x$ est liée à l'erreur $u$, la pente des moindres carrés tend vers $\beta + \operatorname{Cov}(x, u)/\operatorname{Var}(x)$. Pour un programme, l'écart observé est la somme de l'effet sur les participants et du biais de sélection, qui existait déjà sans le programme. Sur un marché, la pente de la quantité sur le prix est une moyenne pondérée de la pente de l'offre et de celle de la demande.

## À la main

Quatre jours de marché, construits pour l'exercice : les écarts de prix sont 0,5, 1,5, $-1{,}5$ et $-0{,}5$ ; les écarts de quantité 1,5, 0,5, $-0{,}5$ et $-1{,}5$. La pente vaut $3/5 = 0{,}6$, alors que la demande a une pente de $-1$.

## La vérification sur une vraie formation, puis sur un marché simulé

Exécutez la cellule suivante. Les données viennent du programme *National Supported Work*, distribuées avec le package R `causaldata`.
<!-- code -->
## À vous

1. Comparez `vrai`, `naif`, `profil` et `passe`. Quelle variable de contrôle change le plus la réponse ?
2. Que révèle `placebo_enq` ? Pourquoi `placebo_tirage` est-il proche de zéro ?
3. Changez les dispersions du marché simulé : 1 pour la demande, 2 pour l'offre. Que devient `marche` ? Vérifiez avec la formule (1.6).
4. Pourquoi `cor_residu` est-elle nulle, alors que `cor_erreur` est très forte ?
