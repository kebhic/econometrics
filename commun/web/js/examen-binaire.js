/* Examiner une réponse par oui ou non : droite de probabilité, écart-type robuste, prévisions impossibles, parts par tranche (G-BIN, chapitre 1).
   Tout est calculé dans la page ; rien n'est envoyé ni enregistré. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const f = document.querySelector("[data-binaire-examen]"); if (!f) return;
  const zone = f.querySelector("textarea"), apres = f.querySelector(".apres"), dit_copie = f.querySelector(".note-copie"), sortie = f.querySelector(".resultat"), ici = document.querySelector('script[src*="examen-binaire.js"]').src;
  const fr = (x, d) => x.toLocaleString("fr-FR", { minimumFractionDigits: d, maximumFractionDigits: d }).replace("-", "\u2212"), nombre = t => { const v = t.trim().replace(/[\s\u202f\u00a0]/g, "").replace(",", ".").replace("\u2212", "-"); return v === "" ? NaN : Number(v); };
  const signif = x => { const a = Math.abs(x); return fr(x, a >= 100 || a === 0 ? 0 : Math.min(8, Math.max(0, 2 - Math.floor(Math.log10(a))))); }, pc = x => fr(100 * x, 0) + "\u00a0%", som = v => v.reduce((s, a) => s + a, 0), brut = x => x.toLocaleString("fr-FR", { maximumSignificantDigits: 4 }).replace("-", "\u2212");
  const refus = t => { const p = document.createElement("p"); p.className = "note"; p.textContent = t; sortie.replaceChildren(p); apres.hidden = true; delete f.dataset.brut; };
  function bloc(titre, texte, u, t) { const d = document.createElement("div"), h = document.createElement("h3"), p = document.createElement("p"); h.textContent = titre; p.textContent = texte.replace(/ ([:;?!])/g, "\u00a0$1") + " "; if (u) { const a = document.createElement("a"); a.href = u; a.textContent = t; p.append(a); } d.append(h, p); sortie.append(d); return d; }
  const OUI = new Set(["1", "oui", "yes", "vrai", "true"]), NON = new Set(["0", "non", "no", "faux", "false"]);
  function lire() {
    const L = zone.value.split(/\r?\n/).filter(l => l.trim()); if (!L.length) throw "Collez d'abord un tableau, ou choisissez un exemple."; if (L.length > 50000) throw "Le tableau dépasse 50 000 lignes : c'est trop pour cette page.";
    const sep = L[0].includes("\t") ? "\t" : L[0].includes(";") ? ";" : /\s+/, D = [];
    for (let i = 0; i < L.length; i++) {
      const c = L[i].trim().split(sep); if (c.length !== 2) throw `Ligne ${i + 1} : ${c.length} colonne${c.length > 1 ? "s" : ""} au lieu de 2.`;
      const m = c[0].trim().toLowerCase(), v = nombre(c[0]), y = OUI.has(m) || v === 1 ? 1 : NON.has(m) || v === 0 ? 0 : NaN, x = nombre(c[1]); if (i === 0 && Number.isNaN(y) && Number.isNaN(x)) continue;
      if (Number.isNaN(y)) throw `Ligne ${i + 1} : « ${c[0].slice(0, 30)} » n'est ni oui (1), ni non (0).`; if (!Number.isFinite(x)) throw `Ligne ${i + 1} : « ${c[1].slice(0, 30)} » n'est pas un nombre. Retirez les lignes incomplètes.`; D.push([y, x]);
    }
    return D;
  }
  function examiner() {
    sortie.replaceChildren(); dit_copie.textContent = ""; let D; try { D = lire(); } catch (e) { if (typeof e !== "string") throw e; return refus(e); }
    const n = D.length; if (n < 20) return refus(`Il y a ${n} ligne${n > 1 ? "s" : ""}. Il en faut au moins 20.`);
    const oui = som(D.map(r => r[0])), my = oui / n, mx = som(D.map(r => r[1])) / n, S = som(D.map(r => (r[1] - mx) ** 2)); if (oui === 0 || oui === n) return refus("Toutes les réponses sont les mêmes : il n'y a rien à expliquer."); if (S < 1e-12 * (1 + n * mx * mx)) return refus("La variable x ne change jamais : il n'y a rien à comparer.");
    /* droite (1.3), écart-type robuste (1.5) */
    const b = som(D.map(r => (r[1] - mx) * r[0])) / S, a = my - b * mx, P = D.map(r => a + b * r[1]), E = D.map((r, i) => r[0] - P[i]), rob = Math.sqrt(n / (n - 2) * som(D.map((r, i) => ((r[1] - mx) * E[i]) ** 2))) / S, cl = Math.sqrt(som(E.map(e => e * e)) / (n - 2) / S), t = b / rob, min = P.reduce((p, q) => Math.min(p, q)), max = P.reduce((p, q) => Math.max(p, q)), bas = P.filter(p => p < -1e-12).length, haut = P.filter(p => p > 1 + 1e-12).length, vals = [...new Set(D.map(r => r[1]))].sort((p, q) => p - q);
    bloc("1. Vos réponses", `${fr(n, 0)} lignes, ${fr(oui, 0)} oui et ${fr(n - oui, 0)} non : ${fr(100 * my, 1)}\u00a0% de oui. ` + (Math.min(my, 1 - my) < 0.1 ? "Une des deux réponses est rare : la droite sera fragile." : "Les deux réponses sont assez fréquentes."), "01-probabilite-lineaire.html", "Chapitre 1");
    bloc("2. La droite", `Quand x augmente de 1, la probabilité change de ${signif(100 * b)} points. Écart-type robuste : ${signif(100 * rob)} points, donc t = ${fr(t, 1)}. ` + (Math.abs(t) > 1.96 ? "Le lien est net. " : "Le lien ne se distingue pas du hasard. ") + (cl < 0.9 * rob ? `L'écart-type classique est ${fr(100 * (1 - cl / rob), 0)}\u00a0% trop petit : ne l'utilisez pas.` : cl > 1.1 * rob ? `L'écart-type classique est ${fr(100 * (cl / rob - 1), 0)}\u00a0% trop grand.` : "L'écart-type classique est proche."), "01-probabilite-lineaire.html", "Chapitre 1");
    bloc("3. Prévisions impossibles", `La droite prévoit entre ${pc(min)} et ${pc(max)}. ` + (bas + haut === 0 ? "Aucune prévision ne sort de l'intervalle de 0 à 100\u00a0%." : `${fr(bas, 0)} prévision${bas > 1 ? "s" : ""} sous 0 et ${fr(haut, 0)} au-dessus de 1, soit ${fr(100 * (bas + haut) / n, 1)}\u00a0% des lignes. ` + ((bas + haut) / n > 0.1 ? "C'est beaucoup : il faut une courbe." : "C'est peu. La pente reste un bon résumé, mais n'annoncez pas la probabilité d'une personne précise.")), "01-probabilite-lineaire.html", "Chapitre 1");
    /* tranches : une par valeur de x s'il y en a au plus six, sinon cinq groupes de même taille ; les valeurs égales restent ensemble */
    let G; if (vals.length <= 6) G = vals.map(v => D.map((r, i) => i).filter(i => D[i][1] === v)); else { const o = D.map((r, i) => i).sort((p, q) => D[p][1] - D[q][1]), q = [1, 2, 3, 4].map(k => D[o[Math.floor(k * n / 5)]][1]); G = [0, 1, 2, 3, 4].map(k => o.filter(i => (k === 0 || D[i][1] >= q[k - 1]) && (k === 4 || D[i][1] < q[k]))).filter(g => g.length); }
    const T = G.map(g => { const v = g.map(i => D[i][1]), c = g.length, ob = som(g.map(i => D[i][0])) / c, pr = som(g.map(i => P[i])) / c, q = Math.min(1 - 0.5 / c, Math.max(0.5 / c, ob)); return { de: Math.min(...v), a: Math.max(...v), c, ob, pr, net: Math.abs(ob - pr) > 2.8 * Math.sqrt(q * (1 - q) / c) }; }), rates = T.filter(r => r.net).length;
    const d = bloc("4. La droite ressemble-t-elle aux données ?", vals.length === 2 ? "La variable x n'a que deux valeurs : la droite est exacte." : rates ? `Dans ${rates} tranche${rates > 1 ? "s" : ""} sur ${T.length}, la droite est loin des réponses observées, plus que le hasard ne l'explique. Une courbe ou des indicatrices seraient meilleures.` : "Dans chaque tranche, la droite est proche des réponses observées.", "01-probabilite-lineaire.html", "Chapitre 1");
    const tb = document.createElement("table"), cap = document.createElement("caption"), th = document.createElement("thead"), bd = document.createElement("tbody"), ligne = (p, l, k) => { const tr = document.createElement("tr"); l.forEach((s, i) => { const c = document.createElement(k); if (k === "th") c.scope = "col"; else if (s === "loin") c.className = "loin"; c.textContent = s; tr.append(c); }); p.append(tr); }; cap.textContent = "Oui observés et oui prévus, par tranche de x"; ligne(th, ["Valeurs de x", "Lignes", "Observés", "Prévus", "Avis"], "th"); T.forEach(r => ligne(bd, [r.de === r.a ? brut(r.de) : `${brut(r.de)} à ${brut(r.a)}`, fr(r.c, 0), pc(r.ob), pc(r.pr), r.net ? "loin" : "proche"], "td")); tb.append(cap, th, bd); const w = document.createElement("div"); w.className = "tableau"; w.append(tb); d.append(w);
    apres.hidden = false; f.dataset.brut = JSON.stringify({ n, my, a, b, rob, cl, min, max, bas, haut, T });
  }
  function exemple(nom) { const [y, x, t] = window.BINAIRE[nom]; zone.value = t + "\n" + y.map((v, i) => `${v};${String(x[i]).replace(".", ",")}`).join("\n"); examiner(); }
  f.querySelector("[data-copier]").addEventListener("click", async () => {
    const t = [...sortie.children].map(b => b.querySelector("h3").textContent + "\n" + b.querySelector("p").childNodes[0].textContent.trim() + (b.querySelector("table") ? "\n" + [...b.querySelectorAll("tr")].map(r => [...r.children].map(c => c.textContent).join("\t")).join("\n") : "")).join("\n\n") + "\n\nCalculs : ECONOMETRICS, volume G-BIN, " + location.origin + location.pathname;
    try { await navigator.clipboard.writeText(t); dit_copie.textContent = "Résultats copiés."; } catch (e) { const s = getSelection(), r = document.createRange(); r.selectNodeContents(sortie); s.removeAllRanges(); s.addRange(r); dit_copie.textContent = "Copie refusée par le navigateur : le texte est sélectionné, copiez-le avec le clavier."; }
  });
  f.addEventListener("submit", e => { e.preventDefault(); examiner(); });
  f.querySelectorAll("[data-exemple]").forEach(b => b.addEventListener("click", () => {
    if (window.BINAIRE) return exemple(b.dataset.exemple); const s = document.createElement("script"); s.src = ici.replace(/examen-binaire\.js.*$/, "binaire.js"); s.addEventListener("load", () => exemple(b.dataset.exemple)); s.addEventListener("error", () => refus("L'exemple n'a pas pu être chargé.")); document.head.append(s);
  }));
});
