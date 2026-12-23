/* Catalogue : recherche et filtres. Les entrées viennent de catalogue-donnees.js, produit depuis le registre. */
(function () {
  "use strict";
  const $ = i => document.getElementById(i), R = $("resultats"); if (!R) return;
  const N = s => s.normalize("NFD").replace(/[\u0300-\u036f]/g, "").toLowerCase().replace(/['\u2019-]/g, " ");
  const D = window.CATALOGUE, S = window.SYNONYMES.map(g => g.map(N)), F = ["discipline", "niveau", "type", "langage", "difficulte", "statut"], PAS = 30;
  D.forEach(e => { e.titreN = N(e.titre); e.x = N([e.id, e.titre, e.texte, e.type].join(" ")); });
  /* un terme trouvé dans un groupe de synonymes est cherché dans les deux langues */
  const variantes = q => { const v = new Set([q]); S.forEach(g => { if (q.length > 2 && g.some(t => t === q || (q.length > 4 && t.startsWith(q)))) g.forEach(t => v.add(t)); }); return [...v]; };
  let max = PAS;
  function lire() { const p = new URLSearchParams(location.search); ["q", ...F].forEach(k => { if (p.has(k) && $(k)) $(k).value = p.get(k); }); }
  function rendre() {
    const q = N($("q").value.trim()), V = q ? variantes(q) : [], mots = q.split(/\s+/).filter(Boolean);
    const T = D.map((e, i) => {
      if (!F.every(k => { const v = $(k).value; return !v || [].concat(e[k]).includes(v); })) return null;
      if (!q) return [e.disponible ? 0 : 1, i, e];
      const s = V.some(v => e.titreN.includes(v)) ? 0 : V.some(v => e.x.includes(v)) ? 1 : mots.every(m => e.x.includes(m)) ? 2 : -1;
      return s < 0 ? null : [s * 2 + (e.disponible ? 0 : 1), i, e];
    }).filter(Boolean).sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    R.replaceChildren(...T.slice(0, max).map(([, , e]) => {
      const li = document.createElement("li"), a = document.createElement("a"), p = document.createElement("p"), u = document.createElement("ul");
      a.className = "t"; a.href = e.url; a.textContent = e.titre; p.className = "d"; p.textContent = e.resume; u.className = "etiquettes";
      [e.type, e.id, ...e.niveau.map(n => window.NIVEAUX[n]), ...e.langage, e.statut].filter(Boolean).forEach((t, k, L) => { const b = document.createElement("li"); b.className = "badge-e" + (t === e.statut && k === L.length - 1 ? (e.disponible ? " statut-actif" : " statut-plan") : ""); b.textContent = t; u.appendChild(b); });
      li.append(a, p, u); return li;
    }));
    $("nb").textContent = T.length + (T.length > 1 ? " résultats" : " résultat") + (T.length > max ? `, ${max} affichés` : "");
    $("plus").hidden = T.length <= max; $("vide").hidden = T.length > 0;
    const p = new URLSearchParams(); ["q", ...F].forEach(k => { if ($(k).value) p.set(k, $(k).value); });
    history.replaceState(null, "", p.size ? "?" + p : location.pathname);
  }
  lire(); rendre();
  let id; $("q").addEventListener("input", () => { clearTimeout(id); id = setTimeout(() => { max = PAS; rendre(); }, 120); });
  F.forEach(k => $(k).addEventListener("change", () => { max = PAS; rendre(); }));
  $("plus").addEventListener("click", () => { const k = R.children.length; max += PAS; rendre(); const a = R.children[k] && R.children[k].querySelector("a"); if (a) a.focus(); });
  document.querySelectorAll("[data-effacer]").forEach(b => b.addEventListener("click", () => { ["q", ...F].forEach(k => { $(k).value = ""; }); max = PAS; rendre(); $("q").focus(); }));
})();
