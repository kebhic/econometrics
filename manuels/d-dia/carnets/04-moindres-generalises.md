<!-- script: mcg -->
# Moindres carrés généralisés, en {langage}

Carnet du volume **D-DIA**, chapitre 4. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/04-moindres-generalises.html).

## Le problème

Certaines observations sont précises, d'autres sont floues. Comment donner plus de poids aux premières, et est-ce toujours une bonne idée ?

## La théorie

Si $\mathbb V(u \mid X) = \sigma^2\Omega$, l'estimateur $\tilde\beta = (X'\Omega^{-1}X)^{-1}X'\Omega^{-1}y$ est le plus précis des estimateurs linéaires et sans biais (Aitken). Pour des variances $v_i$, les poids sont $1/v_i$. Pour une erreur $u_t = \varphi u_{t-1} + \varepsilon_t$, on remplace $y_t$ par $y_t - \varphi y_{t-1}$, et de même pour chaque colonne de $X$.

## À la main

Quatre entreprises construites pour l'exercice : $x = (1,2,3,6)$, $y = (8,12,6,24)$, avec $v_i = x_i^2$. On régresse $y/x = (8,6,2,4)$ sur $1/x$ : la pente est 6 et la constante 2. La droite pondérée est donc $6 + 2x$, contre $3{,}07 + 3{,}14x$ pour les MCO.

## La vérification, sur trois jeux de données réelles

Exécutez la cellule suivante. Les données viennent de Koenker et Bassett (1982), de l'ONS (recensement de 2008) et de la Banque d'Algérie.
<!-- code -->
## À vous

1. Comparez `mco_hc3` et `mcp_hc3`, puis `mco_sans` et `mcp_sans`. Que gagne-t-on ?
2. Comparez `wil_mco_hc3` et `wil_mcp_hc3`. Pourquoi la population est-elle un mauvais poids ?
3. Essayez $v_i = x_i$ pour Engel. L'écart-type robuste est-il meilleur ou moins bon ?
4. Refaites le calcul à la main avec les quatre entreprises.
