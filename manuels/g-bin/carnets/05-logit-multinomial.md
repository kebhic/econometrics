<!-- script: choix -->
# Logit multinomial, conditionnel et emboîté, en {langage}

Carnet du volume **G-BIN**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/05-logit-multinomial.html).

## Le problème

Un train gagne deux heures. Combien de voyageurs gagne-t-il, et d'où viennent-ils : de l'avion, du bus ou de la voiture ?

## La théorie

**Utilité** : $U_{ij} = V_{ij} + \varepsilon_{ij}$ ; la personne prend la plus grande.

**Logit** : $P_{ij} = e^{V_{ij}}/\sum_ke^{V_{ik}}$. Le rapport de deux choix ne dépend pas des autres.

**Nid** : les choix semblables partagent un paramètre $\lambda$ entre 0 et 1. Avec $\lambda = 1$, on retrouve le logit.

## À la main

$V = -0{,}05 \times \text{prix} - 0{,}02 \times \text{minutes}$. Bus (20 ; 60) : $-2{,}2$. Voiture (50 ; 30) : $-3{,}1$. Train (30 ; 40) : $-2{,}3$. Probabilités : 0,433, 0,176 et 0,391. Une heure vaut $60 \times 0{,}02/0{,}05 = 24$.

## La vérification

Exécutez la cellule suivante. `main` : les calculs ci-dessus. `multinomial` : le revenu. `conditionnel`, `emboite`, `valeur` : prix, durée, attente et valeur du temps. `HM` : test de Hausman et McFadden. `train_rapide`, `avion_cher` : deux scénarios. `sim` : une simulation avec un nid.
<!-- code -->
## À vous

1. Le bus devient gratuit. Que prévoient les deux modèles ?
2. Refaites le test de Hausman et McFadden en retirant le bus au lieu de l'avion. La matrice est-elle encore positive ?
3. Retirez les constantes du logit conditionnel. Que deviennent les coefficients ?
4. Dans la simulation, prenez $\lambda = 0{,}9$. Le logit simple se trompe-t-il encore beaucoup ?
