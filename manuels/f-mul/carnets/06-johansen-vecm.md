<!-- script: johansen -->
# Johansen et modèles VECM, en {langage}

Carnet du volume **F-MUL**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/06-johansen-vecm.html).

## Le problème

Plusieurs séries se promènent. Combien de liens durables y a-t-il entre elles, sans choisir une série de gauche ?

## La théorie

**Le modèle** : $\Delta y_t = \alpha\beta' y_{t-1} + \text{passé} + u_t$. Les colonnes de $\beta$ sont les cordes. Les colonnes de $\alpha$ disent qui se corrige.

**Compter** : chaque corde a une force $\lambda_i$, entre 0 et 1. La trace est $-T\sum \ln(1-\lambda_i)$. On s'arrête au premier nombre de cordes que l'on ne rejette pas.

**Le piège** : avec peu de dates et beaucoup de retards, le seuil de la table voit trop de cordes.

## À la main

Huit dates. Les forces sont $2/3$ et $1/9$. La trace vaut $8{,}79 + 0{,}94 = 9{,}73$, pour un seuil de 15,49. On ne peut pas conclure.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `petroles`, `danemark`, `algerie` : les données. `seuils` : les seuils retrouvés. `cordes` : des mondes où l'on connaît le nombre de cordes.
<!-- code -->
## À vous

1. Au Danemark, retirez les deux taux d'intérêt. Trouve-t-on encore une corde ?
2. En Algérie, prenez le cas 2 au lieu du cas 3. Que devient la réponse ?
3. Changez le nombre d'histoires rejouées, de 499 à 1 999. La probabilité change-t-elle ?
4. Fabriquez deux cordes qui perdent 10 % de leur écart par date. Combien en trouve-t-on avec 92 dates ?
