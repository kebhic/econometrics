/* Quel modèle pour votre réponse ? Guide du volume G-BIN : trois listes, un modèle, un chapitre, une commande R, une erreur à éviter. Rien n'est envoyé ni enregistré. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const f = document.querySelector("[data-guide-modele]"); if (!f) return;
  const [A, B, C] = f.querySelectorAll("select"), sortie = f.querySelector(".resultat");
  const CH = { 1: ["01-probabilite-lineaire", "Chapitre 1"], 2: ["02-logit-probit", "Chapitre 2"], 3: ["03-effets-ajustement", "Chapitre 3"], 4: ["04-modeles-ordonnes", "Chapitre 4"], 5: ["05-logit-multinomial", "Chapitre 5"], 6: ["06-logit-mixte", "Chapitre 6"], 7: ["07-comptages-ppml", "Chapitre 7"], 8: ["08-endogeneite-multivariee", "Chapitre 8"] };
  /* précision : [texte, modèle, chapitre, commande R, ce que l'on montre, erreur à éviter] */
  const G = [
    ["un oui ou un non", [
      ["je veux un effet moyen, simple à lire", "La droite de probabilité, avec des écarts-types robustes.", 1, "lm(y ~ x, data = d)", "L'effet en points de probabilité.", "Donner l'écart-type classique : il est faux, car la variance change avec x."],
      ["le oui est rare, ou je veux une probabilité par personne", "Un logit.", 2, "glm(y ~ x, family = binomial, data = d)", "Des effets moyens en points, et non les coefficients (chapitre 3).", "Lire un rapport de cotes comme un rapport de probabilités."],
      ["je veux prévoir et décider", "Un logit, avec un seuil choisi selon les coûts.", 3, "glm(y ~ x, family = binomial, data = d)", "L'aire sous la courbe, et les erreurs au seuil choisi, sur des données non utilisées pour estimer.", "Garder le seuil de 50\u00a0% sans réfléchir."]]],
    ["un niveau, avec un ordre", [
      ["de trois à dix niveaux", "Un logit ordonné.", 4, "MASS::polr(factor(y) ~ x, data = d, Hess = TRUE)", "L'effet sur chaque niveau, en points.", "Oublier de vérifier que le même coefficient convient à chaque coupure."],
      ["une note de 0 à 100, par exemple", "Une régression ordinaire.", 1, "lm(y ~ x, data = d)", "L'effet moyen sur la note.", "Utiliser un modèle ordonné avec cent niveaux."]]],
    ["un choix, sans ordre", [
      ["je connais les personnes, pas les prix des solutions", "Un logit multinomial.", 5, "nnet::multinom(y ~ x, data = d)", "L'effet sur la probabilité de chaque choix.", "Lire un coefficient sans dire quelle est la solution de référence."],
      ["je connais le prix ou la durée de chaque solution", "Un logit conditionnel.", 5, "mlogit::mlogit(choix ~ prix + duree, data = d)", "La valeur du temps, et les parts après un changement de prix.", "Oublier que deux solutions semblables, comme deux bus, partagent les mêmes clients."],
      ["les goûts changent beaucoup d'une personne à l'autre", "Un logit mixte.", 6, "mlogit::mlogit(choix ~ prix + duree, data = d, rpar = c(duree = \"n\"), R = 500)", "La moyenne et la dispersion des goûts.", "Prendre trop peu de tirages, ou un seul point de départ."]]],
    ["un nombre d'événements : 0, 1, 2, 3", [
      ["je veux un effet sur la moyenne", "Une régression de Poisson, avec des écarts-types robustes.", 7, "glm(y ~ x, family = quasipoisson, data = d)", "L'effet en pourcentage de la moyenne.", "Donner les écarts-types simples de Poisson : ils sont souvent trop petits."],
      ["je veux la probabilité de chaque nombre", "Un binomial négatif.", 7, "MASS::glm.nb(y ~ x, data = d)", "La part observée et la part prévue de 0, 1, 2 et 3.", "Prendre un modèle à excès de zéros seulement parce qu'il y a des zéros."],
      ["passer de 0 à 1 est une décision à part", "Un modèle à haie : un logit, puis un comptage positif.", 7, "pscl::hurdle(y ~ x, data = d, dist = \"negbin\")", "Les deux effets : passer la haie, puis le nombre.", "Ne donner qu'un seul des deux effets."]]],
    ["un montant positif, avec des zéros", [
      ["du commerce entre pays", "Un PPML, avec un effet par vendeur et par acheteur.", 7, "fixest::fepois(flux ~ log(distance) + accord | vendeur + acheteur, data = d)", "L'effet en pourcentage, avec des écarts-types groupés par paire de pays.", "Écrire ln(y + 1) : le résultat change avec l'unité."],
      ["une dépense ou une vente", "Un PPML, avec des écarts-types robustes.", 7, "glm(y ~ x, family = quasipoisson, data = d)", "L'effet en pourcentage de la moyenne.", "Retirer les zéros pour prendre le logarithme."]]],
    ["deux réponses par oui ou non, pour la même personne", [
      ["je veux savoir si elles sont liées", "Un probit bivarié.", 8, "", "Le lien rho, et la probabilité de chacun des quatre cas.", "Lire le lien rho comme un effet de l'une sur l'autre."]]]
  ];
  const CAUSE = [["n'est pas choisie : âge, tirage au sort, règle", null], ["est choisie, et j'ai un instrument", "Commencez par les doubles moindres carrés. Ajoutez ensuite le résidu de la première étape dans votre modèle si la cause est un nombre, ou un probit bivarié récursif si la cause et la réponse sont des oui ou non. Comparez les deux résultats."], ["est choisie, et je n'ai pas d'instrument", "Aucun modèle ne donnera l'effet. Présentez un lien, et dites-le. Cherchez une règle, une date ou un tirage au sort qui décide à la place des gens."]];
  const remplir = (s, L) => s.replaceChildren(...L.map((l, i) => new Option(l[0], i)));
  const bloc = (titre, texte, ch, code) => { const d = document.createElement("div"), h = document.createElement("h3"), p = document.createElement("p"); h.textContent = titre; p.textContent = texte.replace(/ ([:;?!])/g, "\u00a0$1") + " "; if (ch) { const a = document.createElement("a"); a.href = CH[ch][0] + ".html"; a.textContent = CH[ch][1]; p.append(a); } d.append(h, p); if (code) { const c = document.createElement("pre"), k = document.createElement("code"); c.tabIndex = 0; c.setAttribute("aria-label", "Commande R"); k.textContent = code; c.append(k); d.append(c); } return d; };
  function montre() {
    const [, modele, ch, code, dire, piege] = G[A.value][1][B.value], c = CAUSE[C.value][1];
    sortie.replaceChildren(bloc("Le modèle", modele, ch), code ? bloc("Pour commencer en R", code.includes("::") ? "Le nom avant « :: » est le package à installer." : "Avec R de base.", 0, code) : bloc("Pour commencer en R", "Utilisez le programme du chapitre : il ne demande aucun package.", ch), bloc("Ce que l'on montre", dire), bloc("L'erreur à éviter", piege), ...(c ? [bloc("Votre cause est choisie", c, 8)] : []));
    f.dataset.choix = `${A.value}-${B.value}-${C.value}`;
  }
  remplir(A, G); remplir(C, CAUSE); remplir(B, G[0][1]); A.addEventListener("change", () => { remplir(B, G[A.value][1]); montre(); }); B.addEventListener("change", montre); C.addEventListener("change", montre); f.addEventListener("submit", e => e.preventDefault()); montre();
});
