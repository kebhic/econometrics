<!-- script: biais -->
# Variables omises et erreurs de mesure, en {langage}

Carnet du volume **D-DIA**, chapitre 6. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-dia/06-variables-omises.html).

## Le problème

Un an après la maternelle, les élèves pauvres ont une note plus basse. Progressent-ils moins, ou étaient-ils déjà derrière ? Le niveau de départ n'est connu que par des tests imparfaits.

## La théorie

Oublier $z$ crée un biais $\gamma\delta$. La mesurer avec une erreur tire sa pente vers zéro : $\gamma\lambda$, avec $\lambda = \frac{\mathbb V(z)}{\mathbb V(z) + \mathbb V(e)}$. Un contrôle mal mesuré laisse une part du biais, $\gamma\delta(1 - \theta)$. Avec deux mesures dont les erreurs sont indépendantes, $\frac{\operatorname{Cov}(x_2, y)}{\operatorname{Cov}(x_2, x_1)}$ redonne $\gamma$.

## À la main

Quatre élèves construits pour l'exercice : vrai niveau $(8, 8, 12, 12)$, test 1 $(6, 10, 10, 14)$, test 2 $(10, 6, 10, 14)$, note finale $(14, 14, 26, 26)$. La vraie pente est 3, le test 1 donne 1,5, et la correction par le test 2 redonne $48/16 = 3$.

## La vérification sur l'expérience STAR

Exécutez la cellule suivante. Les données viennent du fichier public du projet STAR (Achilles et coll., 2008).
<!-- code -->
## À vous

1. Comparez `biais` et `biais_formule`. Pourquoi sont-ils égaux ?
2. Divisez `niv_lec` par `niv_corr`. Que mesure ce rapport ?
3. Pourquoi `petite` et `petite_cant` sont-ils si proches, alors que `petite_lec` est différent ?
4. Échangez les rôles de la lecture et des mathématiques. Le résultat corrigé change-t-il beaucoup ?
