/* Pages de chapitre. Sans JavaScript, tout reste visible : ce script ne fait qu'ajouter du confort.
   1. Chaque corrigé se déplie à la demande, et chaque exercice mène à son corrigé.
   2. Le quiz répond tout de suite, avec une explication, et compte les bonnes réponses. Rien n'est enregistré.
   3. À l'impression, les corrigés sont ouverts. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  document.querySelectorAll("form.quiz").forEach(f => {
    const F = [...f.querySelectorAll("fieldset")], raisons = [...f.querySelectorAll(".pourquoi")], score = f.querySelector(".score"), essais = F.map(() => null);
    f.addEventListener("submit", e => e.preventDefault());
    const b = document.createElement("button"); b.type = "button"; b.className = "bouton second"; b.textContent = "Recommencer"; b.hidden = true; score.after(b);
    F.forEach((x, i) => x.addEventListener("change", e => {
      const juste = e.target.value === x.dataset.bonne, r = x.querySelector(".retour");
      if (essais[i] === null) essais[i] = juste;                     // seul le premier essai compte
      x.classList.toggle("juste", juste); x.classList.toggle("faux", !juste);
      r.replaceChildren(Object.assign(document.createElement("strong"), { textContent: juste ? "Juste. " : "Pas encore. " }));
      if (juste) r.append(...[...raisons[i].childNodes].map(n => n.cloneNode(true))); else r.append("Relisez la question et essayez une autre réponse.");
      const faits = essais.filter(v => v !== null).length;
      if (faits === F.length) { score.textContent = `Bonnes réponses au premier essai : ${essais.filter(Boolean).length} sur ${F.length}.`; b.hidden = false; }
    }));
    b.addEventListener("click", () => { f.reset(); essais.fill(null); score.textContent = ""; b.hidden = true; F.forEach(x => { x.classList.remove("juste", "faux"); x.querySelector(".retour").replaceChildren(); }); F[0].querySelector("input").focus(); });
  });
});
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const S = document.querySelector('section[id^="sec-"][id$="-corriges"]');
  if (!S) return;
  let bloc = null;
  [...S.children].forEach(e => {
    const a = e.matches("p") && e.firstElementChild && e.firstElementChild.matches("strong") && e.firstElementChild.querySelector('a[href*="#exr-"]');
    if (a) {
      const id = a.hash.slice(1), titre = a.textContent;
      bloc = document.createElement("details"); bloc.className = "corrige"; bloc.id = "corrige-" + id;
      const s = document.createElement("summary"); s.textContent = titre + " : corrigé"; bloc.append(s);
      S.insertBefore(bloc, e);
      const x = document.getElementById(id);
      if (x) {
        const p = document.createElement("p"), l = document.createElement("a"); p.className = "vers-corrige";
        l.href = "#" + bloc.id; l.textContent = "Voir le corrigé"; l.setAttribute("aria-label", "Voir le corrigé de l'" + titre.toLowerCase()); p.append(l); x.append(p);
        const cible = bloc; l.addEventListener("click", () => { cible.open = true; });
      }
    }
    if (bloc && e.tagName !== "H2") bloc.append(e);
  });
  const ouvre = () => { const c = location.hash && document.getElementById(decodeURIComponent(location.hash.slice(1))); if (c && c.matches("details.corrige")) { c.open = true; c.scrollIntoView(); } };
  ouvre(); addEventListener("hashchange", ouvre);
  addEventListener("beforeprint", () => document.querySelectorAll("details.corrige").forEach(d => { d.open = true; }));
});
/* « Quel écart-type choisir ? » : la liste complète reste lisible sans JavaScript ; avec lui, on répond et une seule ligne s'affiche */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  document.querySelectorAll("[data-choisir]").forEach(boite => {
    const lignes = [...boite.querySelectorAll("li[data-cle]")], ul = boite.querySelector("ul"), f = document.createElement("form"), rep = { type: "coupe", passe: "non", forme: "non" };
    const question = (nom, titre, choix) => {
      const s = document.createElement("fieldset"), l = document.createElement("legend"); l.textContent = titre; s.append(l);
      choix.forEach(([v, t]) => {
        const e = document.createElement("label"), i = document.createElement("input"); i.type = "radio"; i.name = "choisir-" + nom; i.value = v; i.checked = rep[nom] === v;
        i.addEventListener("change", () => { rep[nom] = v; maj(); }); e.append(i, " " + t); s.append(e);
      });
      f.append(s); return s;
    };
    question("type", "Que contiennent vos données ?", [["coupe", "Des unités différentes, à une seule date"], ["serie", "Une série dans le temps"], ["groupes", "Des personnes réunies en groupes"]]);
    const Q2 = question("passe", "Le modèle contient-il la valeur passée de y ?", [["non", "Non"], ["oui", "Oui"]]);
    const Q3 = question("forme", "Avez-vous une forme plausible pour la dispersion ou la mémoire des erreurs ?", [["non", "Non, ou je ne sais pas"], ["oui", "Oui"]]);
    f.addEventListener("submit", e => e.preventDefault());
    const maj = () => {
      const passe = rep.type === "serie" && rep.passe === "oui", cle = rep.type === "groupes" ? "groupes" : passe ? "serie-passe" : rep.type + "-" + rep.forme;
      Q2.hidden = rep.type !== "serie"; Q3.hidden = rep.type === "groupes" || passe;
      lignes.forEach(l => { l.hidden = l.dataset.cle !== cle; });
    };
    boite.insertBefore(f, ul); boite.classList.add("actif"); ul.setAttribute("aria-live", "polite"); maj();
  });
});
