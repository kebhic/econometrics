<!-- script: sensibilite -->
# Analyse de sensibilité, en {langage}

Carnet du volume **H-CAU**, chapitre 10. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/10-sensibilite.html).

## Le problème

Il manque peut-être une cause dans votre étude. Quelle force devrait-elle avoir pour changer la conclusion ?

## La théorie

**La taille du biais** : $\widehat{\text{se}}\sqrt{\nu\,R^2_y\,R^2_d/(1 - R^2_d)}$. Il faut un lien avec le résultat **et** un lien avec la cause étudiée.

**La valeur de robustesse** : $\frac12\big(\sqrt{f^4 + 4f^2} - f^2\big)$, avec $f = |t|/\sqrt\nu$.

## À la main

Effet 10, écart-type 2, 100 degrés de liberté. $f = 0{,}5$, donc la valeur de robustesse est 39 %.

## La vérification

Exécutez la cellule suivante. `main` et `paires` : les exemples. `epargne` et `oster` : le plan d'épargne. `wilayas` et `littoral` : l'Algérie. `sim` : une cause cachée que l'on connaît.
<!-- code -->
## À vous

1. Pour le plan d'épargne, retirez le revenu des contrôles. Que devient la valeur de robustesse ?
2. Pour les wilayas, comparez avec une cause trois fois plus forte que l'urbanisation. Le calcul est-il encore possible ?
3. Pour 60 paires, combien de succès faut-il pour résister à $\Gamma = 2$ ?
4. Dans la simulation, mettez 1 200 personnes au lieu de 300. La règle prudente devient-elle meilleure ?
