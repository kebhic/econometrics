<!-- script: selection -->
# Sélection de modèles et inférence après sélection, en {langage}

Carnet du volume **D-DIA**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/08-selection-de-modeles.html).

## Le problème

Les pays pauvres rattrapent-ils les riches ? Nous avons 90 pays et 60 variables de contrôle possibles. Que valent nos tests quand on a cherché le bon modèle ?

## La théorie

Avec $m$ tests indépendants à 5 %, la probabilité d'au moins une fausse alarme est $1 - 0{,}95^m$. Le lasso minimise $\frac{1}{2n}\sum(y_i - x_i'b)^2 + \lambda\sum|b_j|$ et met beaucoup de coefficients à zéro. Pour estimer l'effet d'une variable $d$, on choisit les contrôles qui expliquent $y$, puis ceux qui expliquent $d$, et l'on garde les deux listes.

## À la main

Cinq p-valeurs construites pour l'exercice : 0,004, 0,011, 0,020, 0,038 et 0,30. À 5 %, Bonferroni garde un résultat, Holm deux, Benjamini et Hochberg quatre. Pour le lasso avec $\lambda = 0{,}3$, une pente de 0,8 devient 0,5 et une pente de 0,2 devient 0.

## La vérification sur 90 pays, puis sur du bruit pur

Exécutez la cellule suivante ; elle prend quelques secondes. Les données viennent de Barro et Lee (1994), distribuées avec le package R `hdm`.
<!-- code -->
## À vous

1. Comparez `court`, `double` et `tout`. Pourquoi les trois réponses sont-elles si différentes ?
2. Pourquoi `lasso_y` vaut-il 0 et `lasso_x` 7 ? Que se passerait-il sans la deuxième étape ?
3. Que mesurent `bruit_meilleure` et `bruit_moitie` ?
4. Affichez les noms des sept variables choisies. Certaines sont-elles de mauvais contrôles ?
