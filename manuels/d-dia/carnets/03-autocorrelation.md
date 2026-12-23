<!-- script: autocorrelation -->
# Autocorrélation et variances HAC, en {langage}

Carnet du volume **D-DIA**, chapitre 3. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/03-autocorrelation.html).

## Le problème

En Algérie, de 2003 à 2024, la croissance de la monnaie est-elle liée à l'inflation ? Les 264 mois sont-ils 264 informations ?

## La théorie

Newey et West (1987) estiment la garniture du sandwich par $\hat S = \hat G_0 + \sum_{l=1}^L\big(1 - \frac{l}{L+1}\big)(\hat G_l + \hat G_l')$, où $\hat G_l = \sum_t z_tz_{t-l}'$ et $z_t = x_t\hat e_t$.

## À la main

Huit trimestres construits pour l'exercice : $x = (1,1,3,3,1,1,3,3)$, $y = (4,4,12,12,6,6,10,10)$. Les résidus sont $(-1,-1,1,1,1,1,-1,-1)$ et les contributions $z = (1,1,1,1,-1,-1,-1,-1)$. Pour $L = 1$, $\hat S = 8 + 5 = 13$ et la variance de la pente est $13/64$.

## La vérification, sur l'Algérie

Exécutez la cellule suivante. Les données viennent de la Banque d'Algérie : indice des prix à la consommation (ville d'Alger) et masse monétaire M2.
<!-- code -->
## À vous

1. Comparez `t_classique` et `t_nw12`. Que concluez-vous ?
2. Comparez `rho1` à $11/12$ et `rho6` à $1/2$. D'où vient la mémoire ?
3. Refaites la régression avec des variations sur un mois. Que devient la statistique de Durbin et Watson ?
4. Décalez la monnaie de douze mois. Le résultat change-t-il ?
