<!-- script: lineaire -->
# Probabilité linéaire, en {langage}

Carnet du volume **G-BIN**, chapitre 1. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/g-bin/01-probabilite-lineaire.html).

## Le problème

Une réponse est oui ou non. Peut-on l'expliquer avec une simple régression ?

## La théorie

Si $y$ vaut 0 ou 1, alors $\operatorname{E}(y \mid x) = P(y = 1 \mid x)$. La pente se lit donc en **points de probabilité**.

La variance des erreurs est $p(1 - p)$. Elle change avec $x$ : on utilise des écarts-types robustes.

## À la main

Vingt femmes sans jeune enfant, 16 travaillent : 0,80. Dix avec un jeune enfant, 5 travaillent : 0,50. Pente : $-0{,}30$. Variance robuste : $\frac{30}{28}\big(\frac{0{,}16}{20} + \frac{0{,}25}{10}\big) = 0{,}0354$, donc écart-type 0,188.

Quatre points $x = 0, 1, 2, 3$ et $y = 0, 0, 1, 1$ : la droite prévoit $-0{,}1$ et $1{,}1$ aux deux bouts.

## La vérification

Exécutez la cellule suivante. `main` : les calculs ci-dessus. `enfants`, `pente`, `robuste`, `activite` : 753 femmes. `credit` : 2 380 demandes de crédit, avec les refus observés et prévus par tranche. Les quatre derniers groupes : simulations avec une vraie courbe en S.
<!-- code -->
## À vous

1. Refaites la régression du crédit sans les cinq demandes dont les charges dépassent le revenu. Que devient la pente ?
2. Remplacez l'âge par trois indicatrices : moins de 40 ans, de 40 à 49, 50 et plus. Le nombre de prévisions impossibles baisse-t-il ?
3. Dans la simulation, mettez $a = -2$ avec la variable asymétrique. L'erreur est-elle plus grande ou plus petite ?
4. Classez en « oui » les femmes dont la probabilité dépasse 0,4 au lieu de 0,5. Que devient la part de bonnes réponses ?
