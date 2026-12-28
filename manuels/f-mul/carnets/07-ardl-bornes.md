<!-- script: ardl -->
# ARDL et test des bornes, en {langage}

Carnet du volume **F-MUL**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/f-mul/07-ardl-bornes.html).

## Le problème

On cherche un lien durable entre des séries, sans savoir si elles sont stationnaires. Peut-on quand même conclure ?

## La théorie

**Le modèle** : $\Delta y_t = c + \rho y_{t-1} + \delta x_{t-1} + \text{variations} + e_t$. Le long terme est $\beta = -\delta/\rho$.

**Le test** : $F$ teste $\rho = \delta = 0$. Il a deux bornes. Au-dessus de la borne haute, un lien. Sous la borne basse, pas de lien trouvé. Entre les deux, on ne sait pas.

**Les conditions** : le test $t$ sur $\rho$ doit passer aussi, et les erreurs ne doivent pas avoir de mémoire.

## À la main

Huit dates : $\hat\rho = -4/8 = -0{,}5$ et $\hat\delta = 8/8 = 1$, donc $\hat\beta = 2$. Puis $F = 5/0{,}4 = 12{,}5$ et $t = -2{,}24$. $F$ dit oui, $t$ dit non : on ne conclut pas.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `danemark`, `algerie` : les données. `chemin` : l'effet d'une hausse durable du pétrole. `bornes` : les seuils retrouvés. `monde` : des cas où l'on connaît la vérité.
<!-- code -->
## À vous

1. En Algérie, retirez la saison. Le résultat change-t-il ?
2. Au Danemark, retirez le taux des dépôts. Que deviennent les autres effets ?
3. Fabriquez des erreurs avec de la mémoire, sans aucun lien. Combien de fois $F$ dit-il « un lien » ?
4. Calculez $F$ pour l'Algérie avec cinq retards partout. Combien de dates reste-t-il ?
