<!-- script: gouts -->
# Probit multinomial et logit mixte, en {langage}

Carnet du volume **G-BIN**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/06-logit-mixte.html).

## Le problème

Un train plus rapide coûte plus cher. Quelle part des voyageurs paierait ce prix ? Tout le monde n'a pas les mêmes goûts.

## La théorie

**Probit multinomial** : $U_i = V_i + \varepsilon_i$, avec $\varepsilon_i \sim N(0, \Sigma)$. La ressemblance de deux choix est une corrélation. On calcule la probabilité avec des tirages (méthode GHK).

**Logit mixte** : $\beta_i = b + s \odot \eta_i$, avec $\eta_i \sim N(0, I)$. La probabilité est la moyenne des logits.

**Choix répétés** : le produit des choix d'une personne est à l'intérieur de la moyenne.

## À la main

Une voiture et deux bus de corrélation 0,5 : la vraie part de la voiture est $1/4 + \arcsin(0{,}75)/2\pi = 0{,}385$. Deux tirages de la méthode GHK donnent 0,415 et 0,307, soit 0,361 en moyenne.

## La vérification

Exécutez la cellule suivante ; elle demande une à trois minutes. `main` : les calculs ci-dessus. `probit` : les 210 voyages du chapitre 5. `logit`, `mixte`, `valeur`, `personne` : 235 voyageurs et 2 929 choix. `tirages` : effet du nombre de tirages. `rapide` : un train plus rapide de trente minutes. `sim` : une simulation.
<!-- code -->
## À vous

1. Prenez 1 000 tirages au lieu de 500. Les coefficients changent-ils de plus d'un écart-type ?
2. Fixez la dispersion du confort à zéro. La vraisemblance baisse-t-elle beaucoup ?
3. Quelle part des voyageurs paie 10 florins pour gagner 20 minutes ?
4. Dans la simulation, donnez un seul choix à chaque personne. La dispersion est-elle encore bien estimée ?
