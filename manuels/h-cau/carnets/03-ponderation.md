<!-- script: ponderation -->
# Appariement et pondération, en {langage}

Carnet du volume **H-CAU**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/03-ponderation.html).

## Le problème

Des chômeurs ont suivi une formation, sans tirage au sort. On les compare à une enquête ordinaire. Comment comparer des semblables ?

## La théorie

**Le score** : $e(x) = P(d = 1 \mid x)$.

**Les poids** : pour l'effet sur les traités, un non-traité pèse $\frac{e}{1 - e}$.

**La formule double** : on prédit avec une régression, puis on corrige ses erreurs avec les poids. Un seul des deux modèles juste suffit.

**Les personnes utiles** : $n_u = (\sum w_i)^2 / \sum w_i^2$.

## À la main

50 fermes aidées : 40 petites, 10 grandes. 50 non aidées : 10 petites, 40 grandes. Une petite ferme non aidée pèse $0{,}8/0{,}2 = 4$, une grande $0{,}25$. L'écart passe de $-1{,}2$ à $1{,}8$ tonne.

## La vérification

Exécutez la cellule suivante. `main` : les fermes. `formation`, `equilibre` : 185 formés et 15 992 hommes. `placebo`, `sans_formation` : deux effets qui devraient être nuls. `epargne`, `tous`, `tranche` : 9 275 ménages. `sim` : un modèle faux, puis deux.
<!-- code -->
## À vous

1. Retirez les revenus de 1974 et 1975 des variables. Que devient l'effet de la formation ?
2. Gardez seulement les hommes dont le score est entre 0,1 et 0,9. Combien en reste-t-il ?
3. Ajoutez l'âge au cube dans le score. Le résultat change-t-il ?
4. Dans la simulation, passez à 5 000 personnes. L'erreur des modèles faux disparaît-elle ?
