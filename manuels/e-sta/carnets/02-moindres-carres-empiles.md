<!-- script: empiles -->
# Moindres carrés empilés, en {langage}

Carnet du volume **E-STA**, chapitre 2. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/02-moindres-carres-empiles.html).

## Le problème

De combien la production par travailleur augmente-t-elle avec le capital par travailleur ? On met ensemble 143 pays et trente ans, soit 4 290 lignes. Que valent la pente et son écart-type ?

## La théorie

**Modèle** : $y_{it} = \mu + \beta x_{it} + \alpha_i + u_{it}$. La régression empilée oublie $\alpha_i$.

**Biais** : la pente tend vers $\beta + \operatorname{Cov}(x_{it}, \alpha_i)/\operatorname{Var}(x_{it})$.

**Facteur** : la variance classique est à multiplier par $1 + (T\theta - 1)\rho$, où $\theta$ est la part inter de $x$ et $\rho$ la corrélation des erreurs d'un même individu.

## À la main

Trois pays, $x = 1, 2, 3$ et $y = 1, 5, 3$, puis les mêmes valeurs l'année suivante. Pente : 1. Résidus : $-1, 2, -1$. Écart-type avec une année : $\sqrt{6/2} = 1{,}73$. Avec les six lignes : $\sqrt{3/4} = 0{,}87$. Par grappes : $\sqrt{1{,}875 \times 8/16} = 0{,}97$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `avec_ven` : la régression avec le Venezuela, écarté ensuite car sa production est mal mesurée. `simple`, `humain`, `annees` : trois régressions empilées. `facteur` : le facteur prévu et le facteur observé. `LM` : le test de Breusch et Pagan. `effets` : résidu moyen de quelques pays. `sim` : mille panels où la vraie pente est nulle.
<!-- code -->
## À vous

1. Gardez une année sur cinq. L'écart-type par grappes augmente-t-il beaucoup ?
2. Remplacez le capital par le taux d'investissement, colonne `invest`. Que devient $\theta$ ? Et le facteur ?
3. Dans la simulation, mettez $\theta$ à 0,1. Le test classique se trompe-t-il encore ?
4. Quel pays a le plus grand résidu moyen ? Que peut-on en dire ?
