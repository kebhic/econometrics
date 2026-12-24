<!-- script: local -->
# Effet local moyen du traitement, en {langage}

Carnet du volume **D-END**, chapitre 8. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/d-end/08-effet-local.html).

## Le problème

Un troisième enfant réduit-il le travail de la mère ? L'instrument est le sexe des deux premiers enfants : s'ils sont du même sexe, les parents essaient plus souvent une troisième fois. De quelles mères mesure-t-on l'effet ?

## La théorie

**Quatre types.** Toujours, jamais, conformes, rebelles. Sans rebelles, l'instrument mesure l'effet moyen chez les **conformes** : $\tau_C = \frac{\mathbb E(y|z=1) - \mathbb E(y|z=0)}{\mathbb E(d|z=1) - \mathbb E(d|z=0)}$.

**Compter.** $A = \mathbb E(d|z=0)$, $N = 1 - \mathbb E(d|z=1)$, $C = 1 - A - N$.

**Décrire.** La part d'un groupe parmi les conformes est sa part dans la population, multipliée par $C_x/C$.

## À la main

Avec lettre, 70 % des gens se forment et le salaire moyen est 7,8. Sans lettre, 30 % et 6,2. Il y a 40 % de conformes, et l'effet local est $1{,}6/0{,}4 = 4$.

## La vérification

Exécutez la cellule suivante. `types` : parts et semaines de travail des types. `mco`, `reduite`, `effet`, `controles` : moindres carrés, forme réduite, instrument, instrument avec contrôles. `garcons`, `filles`, `deux` : les deux instruments, séparément puis ensemble. `age` : résultats par groupe d'âge.
<!-- code -->
## À vous

1. Vérifiez que `effet_b` est égal à `reduite_y` divisé par `reduite_d`.
2. Vérifiez que `types_y1_conf` moins `types_y0_conf` donne le même nombre.
3. Les conformes sont-elles plus jeunes ou plus âgées que l'ensemble ? Comparez `part` et `part_conf`.
4. Remplacez les semaines de travail par une variable égale à 1 si la mère a travaillé. Que devient l'effet ?
