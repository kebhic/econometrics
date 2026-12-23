<!-- script: prevision -->
# Forme fonctionnelle et prévision, en {langage}

Carnet du volume **D-REG**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-reg/08-prevision.html).

## Le problème

Quelle forme donner à la relation entre la consommation et le PIB par habitant de 175 pays ? Et quelle consommation prévoir pour un pays donné, avec quelle marge d'erreur ?

## La théorie

Dans $\ln y = \beta_0 + \beta_1\ln x + u$, $\beta_1$ est une élasticité. L'intervalle de prévision d'une observation est $x_0'\hat\beta \pm c\,s\sqrt{1 + x_0'(X'X)^{-1}x_0}$. L'erreur de prévision de $y_i$ sans l'observation $i$ est $\hat e_i/(1 - h_{ii})$.

## À la main

Quatre entreprises construites pour l'exercice : $x = (1,2,4,8)$, $y = (2,4,4,8)$. En base 2, $\log_2x = (0,1,2,3)$ et $\log_2y = (1,2,2,3)$, donc $\hat\beta_1 = 3/5 = 0{,}6$. Les leviers sont $(0{,}7;\,0{,}3;\,0{,}3;\,0{,}7)$.

## La vérification, sur 175 pays

Exécutez la cellule suivante. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015).
<!-- code -->
## À vous

1. Comparez `pente` et `pente_163`, puis `elasticite` et `elasticite_163`. Que concluez-vous ?
2. Pourquoi `eqm_qua` est-il le plus petit, alors que `rel_log` est meilleur que `rel_qua` ?
3. Ajoutez le modèle $\ln y = \beta_0 + \beta_1\ln x + \beta_2(\ln x)^2$. Prévoit-il mieux ?
4. Refaites le calcul à la main avec les quatre entreprises.
