/* Simuler un marché : parts de deux à huit solutions, avec un goût commun (5.3) ou une loi des goûts (6.4) (G-BIN, chapitres 5 et 6).
   Tout est calculé dans la page ; rien n'est envoyé ni enregistré. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const f = document.querySelector("[data-marche]"); if (!f) return;
  const zone = f.querySelector("textarea"), sortie = f.querySelector(".resultat"), ch = k => f.querySelector("#ma-" + k), ici = document.querySelector('script[src*="marche.js"]').src;
  const fr = (x, d) => x.toLocaleString("fr-FR", { minimumFractionDigits: d, maximumFractionDigits: d }).replace("-", "\u2212"), nombre = t => { const v = String(t).trim().replace(/[\s\u202f\u00a0]/g, "").replace(",", ".").replace("\u2212", "-"); return v === "" ? NaN : Number(v); };
  const pc = x => fr(100 * x, 1) + "\u00a0%", sg = x => { const t = fr(Math.abs(100 * x), 1); return (/[1-9]/.test(t) ? (x > 0 ? "+" : "\u2212") : "") + t; };
  const EX = { trains: ["train rapide;60;90\ntrain lent;40;150\nbus;25;180", "14", "16", "1,5", "10"], bus: ["bus rouge;20;60\nbus bleu;20;60\nvoiture;34;0", "14", "25", "1,5", "5"] };
  function lire() {
    const L = zone.value.split(/\r?\n/).filter(l => l.trim()), sep = L.length && L[0].includes("\t") ? "\t" : ";", D = [];
    L.forEach((l, i) => { const c = l.split(sep).map(s => s.trim()); if (c.length < 3 || c.length > 4) throw `Ligne ${i + 1} : ${c.length} colonne${c.length > 1 ? "s" : ""} au lieu de 3 ou 4.`; const v = c.slice(1).map(nombre); if (i === 0 && Number.isNaN(v[0]) && Number.isNaN(v[1])) return; if (v.some(x => !Number.isFinite(x))) throw `Ligne ${i + 1} : le prix, la durée et l'attrait doivent être des nombres.`; if (v[1] < 0) throw `Ligne ${i + 1} : la durée est négative.`; D.push({ nom: c[0].slice(0, 40) || `solution ${i + 1}`, prix: v[0], h: v[1] / 60, a: v[2] || 0 }); });
    if (D.length < 2 || D.length > 8) throw "Il faut de deux à huit solutions."; return D;
  }
  /* moyenne des logits sur la loi normale des goûts : méthode de Simpson de -8 à 8 écarts-types */
  function parts(D, m, s, g) {
    const P = D.map(() => 0), n = s > 0 ? 1600 : 0; let T = 0;
    for (let i = 0; i <= n; i++) { const z = n ? -8 + 16 * i / n : 0, q = n ? (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * Math.exp(-z * z / 2) : 1, u = D.map(d => -g / 10 * (d.prix - d.a + (m + s * z) * d.h)), h = Math.max(...u), e = u.map(v => Math.exp(v - h)), S = e.reduce((a, b) => a + b, 0); T += q; e.forEach((v, j) => { P[j] += q * v / S; }); }
    return P.map(p => p / T);
  }
  function tableau(titre, tete, lignes) { const t = document.createElement("table"), c = document.createElement("caption"), h = document.createElement("thead"), b = document.createElement("tbody"), w = document.createElement("div"); c.textContent = titre; const l = (p, L, k) => { const r = document.createElement("tr"); L.forEach(s => { const e = document.createElement(k); if (k === "th") e.scope = "col"; e.textContent = s; r.append(e); }); p.append(r); }; l(h, tete, "th"); lignes.forEach(L => l(b, L, "td")); t.append(c, h, b); w.className = "tableau"; w.append(t); return w; }
  function bloc(titre, texte, u, t) { const d = document.createElement("div"), h = document.createElement("h3"), p = document.createElement("p"); h.textContent = titre; p.textContent = texte.replace(/ ([:;?!])/g, "\u00a0$1") + " "; if (u) { const a = document.createElement("a"); a.href = new URL("../../../lecture/g-bin/" + u, ici).href; a.textContent = t; p.append(a); } d.append(h, p); sortie.append(d); return d; }
  function calculer() {
    sortie.replaceChildren(); delete f.dataset.parts;
    try {
      const D = lire(), [m, s, g, c] = ["valeur", "ecart", "prix", "hausse"].map(k => nombre(ch(k).value)); if (![m, s, g, c].every(Number.isFinite)) throw "Les quatre cases doivent contenir des nombres."; if (s < 0) throw "La dispersion ne peut pas être négative."; if (g <= 0) throw "L'effet du prix doit être un nombre positif : une hausse de prix fait perdre de l'utilité.";
      const E = D.map((d, j) => j ? d : { ...d, prix: d.prix + c }), A = parts(D, m, 0, g), B = parts(D, m, s, g), A2 = parts(E, m, 0, g), B2 = parts(E, m, s, g), T = ["Solution", "Même goût", "Goûts différents"];
      bloc("1. Les parts", `Une heure vaut ${fr(m, 1)} en moyenne` + (s > 0 ? `, et la plupart des clients sont entre ${fr(m - s, 1)} et ${fr(m + s, 1)}.` : ", pour tous les clients.") + " La colonne de droite tient compte de ces différences.", "06-logit-mixte.html", "Chapitre 6").append(tableau("Part de chaque solution", T, D.map((d, j) => [d.nom, pc(A[j]), pc(B[j])])));
      if (c !== 0) {
        /* où vont les clients : la solution qui change le plus, relativement à sa part, avec des goûts différents */
        const r = B2.map((p, j) => j && B[j] > 0 ? (p - B[j]) / B[j] : 0), k = r.reduce((q, v, j) => j && Math.abs(v) > Math.abs(r[q]) ? j : q, 1), meme = r.slice(1).every(v => Math.abs(v - r[1]) < 1e-4);
        bloc(`2. « ${D[0].nom} » ${c > 0 ? "augmente" : "baisse"} son prix de ${fr(Math.abs(c), Number.isInteger(c) ? 0 : 1)}`, D.length < 3 ? "Avec deux solutions, ce que l'une perd, l'autre le gagne." : "Avec le même goût pour tous, les autres solutions changent toutes du même pourcentage. " + (s === 0 || meme ? "Ici, les deux colonnes donnent la même règle." : `Avec des goûts différents, non : « ${D[k].nom} » change le plus, de ${sg(r[k])}\u00a0% de sa part. Elle attire des clients qui ressemblent à ceux de « ${D[0].nom} ».`), "05-logit-multinomial.html", "Chapitre 5").append(tableau("Changement de chaque part, en points", T, D.map((d, j) => [d.nom, sg(A2[j] - A[j]), sg(B2[j] - B[j])])));
      }
      f.dataset.parts = JSON.stringify({ A, B, A2, B2 });
    } catch (e) { if (typeof e !== "string") throw e; const p = document.createElement("p"); p.className = "note"; p.textContent = e; sortie.replaceChildren(p); }
  }
  f.addEventListener("submit", e => { e.preventDefault(); calculer(); });
  f.querySelectorAll("[data-exemple]").forEach(b => b.addEventListener("click", () => { const [t, ...v] = EX[b.dataset.exemple]; zone.value = t; ["valeur", "ecart", "prix", "hausse"].forEach((k, i) => { ch(k).value = v[i]; }); calculer(); }));
});
