<!-- script: gaussmarkov -->
# Le théorème de Gauss-Markov, en {langage}

Carnet du volume **D-REG**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/05-gauss-markov.html).

## Le problème

Plusieurs règles donnent une pente sans se tromper en moyenne : les moindres carrés, joindre le premier et le dernier point, joindre deux moitiés. Laquelle varie le moins d'un échantillon à l'autre ?

## La théorie

Une pente linéaire s'écrit $\sum w_i y_i$. Elle est sans biais si $\sum w_i = 0$ et $\sum w_i x_i = 1$. Sa variance est $\sigma^2\sum w_i^2$. Avec $d = w - \hat w$, où $\hat w$ est la liste des poids des moindres carrés :

$$\sum w_i^2 = \sum \hat w_i^2 + \sum d_i^2 \;\geq\; \sum \hat w_i^2.$$

## À la main

Avec $x = (1,2,3,4)$ : les poids des moindres carrés sont $(-0{,}3;\,-0{,}1;\,0{,}1;\,0{,}3)$ et $\sum \hat w_i^2 = 0{,}2$. Ceux des deux moitiés sont $(-\tfrac14;\,-\tfrac14;\,\tfrac14;\,\tfrac14)$ et $\sum w_i^2 = 0{,}25$. L'écart a pour carré $0{,}05$, et $0{,}20 + 0{,}05 = 0{,}25$.

## La vérification, sur 235 ménages réels

Exécutez la cellule suivante. Les données viennent de Koenker et Bassett (1982).
<!-- code -->
## À vous

1. Pourquoi `pythagore` vaut-il 1 ?
2. Construisez une quatrième règle : joindre le premier et le dernier *tiers* des ménages. Est-elle plus précise que les deux moitiés ?
3. Refaites le calcul à la main ci-dessus en remplaçant les données par $x = (1,2,3,4)$ et $y = (3,4,8,9)$.
4. Remplacez la variance proportionnelle à $x_i^2$ par une variance proportionnelle à $x_i$. Que devient `rapport_mco_mcp` ?
