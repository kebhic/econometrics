<!-- script: systeme -->
# Équations simultanées, en {langage}

Carnet du volume **D-END**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/06-equations-simultanees.html).

## Le problème

Qui paie une taxe : l'acheteur ou le vendeur ? Il faut connaître l'offre **et** la demande. Et si l'État dépense un milliard, de combien augmente la production ?

## La théorie

**Forme structurelle** $By = \Gamma x + u$ : le comportement de chacun. **Forme réduite** $y = \Pi x + v$, avec $\Pi = B^{-1}\Gamma$ : ce que les moindres carrés estiment correctement.

**Remonter.** Une variable absente de la demande, mais présente dans l'offre, révèle la demande : $-a = \pi_{qw}/\pi_{pw}$. La part de la taxe payée par l'acheteur est $c/(a + c)$.

**Consommation.** Avec $C = \alpha + \beta Y + u$ et $Y = C + D$, si $\hat m$ est la pente de $C$ sur $D$, alors $\hat\beta = \hat m/(1 + \hat m)$ et le multiplicateur est $1 + \hat m$.

## À la main

Demande $q = 20 - p + 6f$, offre $q = 2 + 2p - 3z$. On résout : $p = 6 + 2f + z$ et $q = 14 + 4f - z$. La tempête donne $-1/1 = -1$ : la demande. La fête donne $4/2 = 2$ : l'offre. L'acheteur paie $2/3$ d'une taxe.

## La vérification

Exécutez la cellule suivante. `main` : le calcul à la main. `reduite`, `demande`, `offre`, `inverse` : le marché de Fulton. `ens` : ensembles robustes pour $1/c$ et part minimale payée par l'acheteur. `conso` : consommation américaine, 1921 à 1941 ; `mco` et `iv` sont les pentes, `k` les multiplicateurs.
<!-- code -->
## À vous

1. Vérifiez que `demande_pente` est égal à `reduite_vagues_q` divisé par `reduite_vagues_p`.
2. Pourquoi l'offre est-elle mal connue ? Regardez `reduite_F_jours_p`.
3. Comparez `offre_pente` et l'inverse de `inverse_pente`. Que devrait-on trouver si les instruments étaient forts ?
4. Remplacez $D$ par la seule dépense publique. Que devient le multiplicateur ?
