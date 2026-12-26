<!-- script: ordonnes -->
# Modèles ordonnés, en {langage}

Carnet du volume **G-BIN**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/04-modeles-ordonnes.html).

## Le problème

« Peu, moyennement ou très satisfait ? » La réponse a un ordre, mais pas de distance. Comment l'expliquer sans inventer de notes ?

## La théorie

**Variable cachée** : $y_i^* = x_i'\beta + \varepsilon_i$, coupée par des seuils $\kappa_1 < \dots < \kappa_{J-1}$.

**Probabilité d'un niveau** : $P(y_i = j) = F(\kappa_j - x_i'\beta) - F(\kappa_{j-1} - x_i'\beta)$.

**Pentes parallèles** : le même $\beta$ pour chaque coupure. Le test de Brant compare les pentes de plusieurs logits simples.

## À la main

Seuils $-1$ et $1$, $x'\beta = 0$ : 0,269, 0,462 et 0,269. Avec $x'\beta = 1$ : 0,119, 0,381 et 0,500. Le milieu baisse.

## La vérification

Exécutez la cellule suivante. `main` : un tableau de deux groupes. `logement`, `effet`, `profil` : la satisfaction de 1 681 locataires. `sante`, `coupure`, `brant`, `depasser` : la santé de 3 307 adultes. `disperse` : deux villes de même moyenne. `sim` : garder ou réunir les niveaux.
<!-- code -->
## À vous

1. Calculez l'effet moyen d'un appartement, au lieu d'une tour, sur chaque niveau de satisfaction.
2. Dans le modèle de la santé, retirez les études. Que devient la pente du revenu, et pourquoi ?
3. Réunissez « mauvaise » et « passable ». Les pentes changent-elles beaucoup ? Le test de Brant rejette-t-il encore ?
4. Dans les deux villes, prenez les seuils $-1$ et 1. Que trouve le probit ordonné, et que cache-t-il ?
