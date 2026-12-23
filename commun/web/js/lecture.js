/* Pages de chapitre. Sans JavaScript, tout reste visible : ce script ne fait qu'ajouter du confort.
   1. Chaque corrigé se déplie à la demande, et chaque exercice mène à son corrigé.
   2. À l'impression, les corrigés sont ouverts. */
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
