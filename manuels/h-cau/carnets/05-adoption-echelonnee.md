<!-- script: echelonnee -->
# Adoption échelonnée, en {langage}

Carnet du volume **H-CAU**, chapitre 5. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/h-cau/05-adoption-echelonnee.html).

## Le problème

Une réforme arrive région après région. Le modèle à deux effets fixes compare parfois une région nouvelle à une région déjà touchée. Que faire ?

## La théorie

**Trois dates** : le modèle donne la moitié d'une bonne comparaison, et la moitié d'une comparaison interdite.

**La réparation** : $\hat\tau(g, t) = (\bar y_{g,t} - \bar y_{g,g-1}) - (\bar y_{\infty,t} - \bar y_{\infty,g-1})$, puis une moyenne que l'on choisit.

## À la main

Le groupe tôt passe par 0, 2, 8 et le groupe tard par 0, 0, 2. Bonne comparaison : 2. Interdite : $-4$. Le modèle répond $-1$, alors que l'effet moyen est 4.

## La vérification

Exécutez la cellule suivante. `main` : l'exemple. `emploi` : 500 comtés et le salaire minimum. `sans_jamais` : les mêmes, sans les comtés jamais touchés. `tramway` : six wilayas. `constant`, `croissant` : deux simulations.
<!-- code -->
## À vous

1. Pour l'emploi, retirez les 20 comtés de 2004. Que devient l'effet ?
2. Dans la simulation, passez de 10 à 2 régions jamais touchées. Quelle méthode souffre le plus ?
3. Pour les tramways, retirez Alger. L'effet change-t-il ?
4. Écrivez (5.6) avec les régions pas encore touchées à la place des jamais touchées.
