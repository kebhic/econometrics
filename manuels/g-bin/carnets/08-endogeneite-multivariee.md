<!-- script: endogenes -->
# Endogénéité et réponses multivariées, en {langage}

Carnet du volume **G-BIN**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/08-endogeneite-multivariee.html).

## Le problème

Un troisième enfant fait-il quitter le travail ? Un enfant est une décision : la cause est choisie.

## La théorie

**Le lien caché** : $\rho$, la corrélation entre les erreurs de la réponse et de la cause.

**Une cause qui est un nombre** : on ajoute le résidu $\hat v$ de la première équation dans le probit.

**Deux réponses par oui ou non** : $P(y_i, d_i) = \Phi_2(s_ia_i, q_ib_i, s_iq_i\rho)$, avec $s_i = 2y_i - 1$ et $q_i = 2d_i - 1$.

**Sans instrument** : trois nombres dans les données, quatre inconnues.

## À la main

Deux questions à 50 % de oui, $\rho = 0{,}5$ : $\frac14 + \frac{\arcsin 0{,}5}{2\pi} = \frac13$ de personnes disent oui deux fois.

Les mères : $-0{,}93 / 6{,}75 = -0{,}138$.

## La vérification

Exécutez la cellule suivante. Elle demande une à deux minutes. `main` : les calculs ci-dessus. `mari`, `revenu` : 753 couples. `visite`, `assurance`, `ensemble`, `sans_instrument` : 4 406 personnes. `meres`, `enfant` : 254 654 mères. `sim` : deux simulations.
<!-- code -->
## À vous

1. Dans le modèle des mères, retirez le carré de l'âge. Que devient l'effet sans instrument ? Et avec ?
2. Estimez les effets séparément pour les mères de moins de 30 ans.
3. Dans la simulation, prenez un instrument deux fois plus faible. Que deviennent les dispersions ?
4. Simulez un modèle où l'instrument agit aussi directement sur la réponse. Quelle méthode résiste ?
