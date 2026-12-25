<!-- script: multiniveaux -->
# Modèles multiniveaux, en {langage}

Carnet du volume **E-STA**, chapitre 7. Le chapitre complet est [en ligne](https://kebhic.github.io/econometrics/lecture/e-sta/07-modeles-multiniveaux.html).

## Le problème

L'effet d'une variable change-t-il d'un pays à l'autre ? Et peut-on croire la pente estimée avec un seul pays ?

## La théorie

Chaque pays donne une pente $\hat\beta_i$ et sa variance $v_i$. La diversité des vraies pentes est $\tau^2$.

**Diversité** : $\hat\tau^2$ = variance des pentes, moins la moyenne des $v_i$.

**Confiance** : $p_i = \tau^2/(\tau^2 + v_i)$.

**Pente rapprochée** : $p_i\hat\beta_i + (1 - p_i)\hat\beta$.

## À la main

Pentes : 0,2 ; 0,2 ; 0,5 ; 1,1. Variances : 0,04 ; 0,04 ; 0,04 ; 0,12. Donc $\hat\tau^2 = 0{,}18 - 0{,}06 = 0{,}12$. Les confiances sont 0,75 et 0,50. La moyenne est $4{,}9/11 = 0{,}445$. La pente de 1,1 devient $0{,}5 \times 1{,}1 + 0{,}5 \times 0{,}445 = 0{,}77$.

## La vérification

Exécutez la cellule suivante. `main` : le calcul ci-dessus. `niveaux` : parts de la variance entre continents, entre pays et dans le temps. `pentes`, `pays` : 143 pentes, avant et après. `education` : la pente dépend-elle de l'éducation ? `emploi` : rôle de l'emploi dans les rapports par travailleur. `prevision` : erreurs sur des années nouvelles. `sim` : 500 panels simulés.
<!-- code -->
## À vous

1. Dans la simulation « cinq_groupes », passez à 10 puis 20 groupes. Quand la pente rapprochée devient-elle utile ?
2. Coupez les années en 2010 au lieu de 2005. La pente commune gagne-t-elle encore ?
3. Ajoutez la Tunisie et l'Égypte à la liste des pays. Quelle confiance reçoivent-elles ?
4. Refaites les pentes en niveau, sans les variations annuelles. Pourquoi la plupart des confiances deviennent-elles proches de 1 ? (Indice : chapitre 6.)
