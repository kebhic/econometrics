/* Lire votre graphe causal : chemins, portes arrière, ensembles minimaux de contrôles, contrôles interdits (H-CAU, chapitre 1).
   Tout est calculé dans la page ; rien n'est envoyé ni enregistré. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const f = document.querySelector("[data-graphe-causal]"); if (!f) return;
  const zone = f.querySelector("textarea"), [cC, cE] = f.querySelectorAll(".champs input"), sortie = f.querySelector(".resultat"), NS = "http://www.w3.org/2000/svg";
  const EX = {
    formation: ["revenu passé -> formation, revenu\nâge -> formation, revenu passé, revenu\nmotivation* -> formation, revenu\nformation -> revenu", "formation", "revenu"],
    credit: ["région -> microcrédit, revenu\ngoût du risque* -> microcrédit\nmicrocrédit -> stock -> revenu\ndistance à la banque -> microcrédit", "microcrédit", "revenu"],
    berkeley: ["femme -> département -> admission\npréparation* -> département, admission", "femme", "admission"],
    m: ["a* -> d, x\nb* -> x, y\nd -> y", "d", "y"]
  };
  const cle = s => s.trim().toLowerCase().replace(/\s+/g, " ").replace(/\u2019/g, "'"), q = s => `« ${s} »`, liste = L => L.length < 2 ? L.join("") : L.slice(0, -1).join(", ") + " et " + L[L.length - 1];
  function lire() {
    const N = [], id = new Map(), E = new Set(), noeud = t => { const cache = /\*\s*$/.test(t), nom = t.replace(/\*\s*$/, "").trim(), k = cle(nom); if (!k) throw null; if (k.length > 40) throw `Le nom ${q(nom.slice(0, 20) + "…")} est trop long : 40 caractères au plus.`; if (!id.has(k)) { id.set(k, N.length); N.push({ nom, cache: false }); } const i = id.get(k); if (cache) N[i].cache = true; return i; };
    const L = zone.value.split(/\r?\n|;/).filter(l => l.trim()); if (!L.length) throw "Écrivez d'abord vos flèches, ou choisissez un exemple.";
    L.forEach((l, i) => {
      const bouts = l.replace(/\u2192|=>|-->/g, "->").split("->"); if (bouts.length < 2) throw `Ligne ${i + 1} : il manque une flèche. Écrivez par exemple : âge -> salaire.`;
      let G; try { G = bouts.map(b => b.split(",").map(noeud)); } catch (e) { if (e === null) throw `Ligne ${i + 1} : il manque un nom de variable.`; throw e; }
      for (let k = 0; k + 1 < G.length; k++) G[k].forEach(a => G[k + 1].forEach(b => { if (a === b) throw `Ligne ${i + 1} : ${q(N[a].nom)} ne peut pas être sa propre cause.`; E.add(a * 100 + b); }));
    });
    if (N.length > 12) throw `Il y a ${N.length} variables. La page en accepte douze au plus.`;
    const A = [...E].map(e => [Math.floor(e / 100), e % 100]), n = N.length, fils = N.map(() => []), peres = N.map(() => []); A.forEach(([a, b]) => { fils[a].push(b); peres[b].push(a); });
    /* rang : plus long chemin depuis une racine ; une boucle empêche de finir */
    const deg = peres.map(p => p.length), rang = N.map(() => 0), file = N.map((_, i) => i).filter(i => !deg[i]); let vus = 0; while (file.length) { const a = file.shift(); vus++; fils[a].forEach(b => { rang[b] = Math.max(rang[b], rang[a] + 1); if (--deg[b] === 0) file.push(b); }); }
    if (vus < n) throw `Le graphe contient une boucle, autour de ${liste(N.filter((_, i) => deg[i] > 0).map(x => q(x.nom)))}. Une cause vient avant son effet : retirez une flèche.`;
    const trouve = (c, quoi) => { const k = cle(c.value.replace(/\*\s*$/, "")); if (!k) throw `Indiquez ${quoi}.`; if (!id.has(k)) throw `${quoi[0].toUpperCase() + quoi.slice(1)}, ${q(c.value.trim())}, n'est pas dans vos flèches.`; return id.get(k); }, D = trouve(cC, "la cause étudiée"), Y = trouve(cE, "le résultat"); if (D === Y) throw "La cause et le résultat doivent être deux variables différentes."; [D, Y].forEach(i => { if (N[i].cache) throw `${q(N[i].nom)} est cachée : on ne peut pas l'étudier sans la mesurer.`; });
    return { N, A, n, fils, peres, rang, D, Y, a: (i, j) => E.has(i * 100 + j) };
  }
  const descend = (G, i) => { const S = new Set(), va = k => G.fils[k].forEach(j => { if (!S.has(j)) { S.add(j); va(j); } }); va(i); return S; };
  /* tous les chemins sans répétition entre D et Y, dans les deux sens des flèches */
  function chemins(G) { const R = [], va = (P, S) => { const k = P[P.length - 1]; if (k === G.Y) { if (R.length >= 20000) throw "Ce graphe a trop de chemins pour cette page. Retirez des flèches."; R.push([...P]); return; } [...G.fils[k], ...G.peres[k]].forEach(j => { if (!S.has(j)) { S.add(j); P.push(j); va(P, S); P.pop(); S.delete(j); } }); }; va([G.D], new Set([G.D])); return R; }
  /* ouvert : aucune étape contrôlée hors collision, et chaque collision contrôlée, elle ou une conséquence */
  const ouvert = (G, De, P, Z) => { for (let k = 1; k + 1 < P.length; k++) { const c = G.a(P[k - 1], P[k]) && G.a(P[k + 1], P[k]); if (c ? !(Z.has(P[k]) || [...Z].some(z => De[P[k]].has(z))) : Z.has(P[k])) return false; } return true; };
  function analyse(G) {
    const De = G.N.map((_, i) => descend(G, i)), P = chemins(G), causal = p => p.every((x, k) => !k || G.a(p[k - 1], x)), C = P.filter(causal), B = P.filter(p => !causal(p)), vide = new Set(), cand = G.N.map((_, i) => i).filter(i => i !== G.D && i !== G.Y && !G.N[i].cache && !De[G.D].has(i)), bons = [];
    const ferme = Z => B.every(p => !ouvert(G, De, p, Z)), M = Array.from({ length: 2 ** cand.length }, (_, m) => m).sort((a, b) => a.toString(2).replace(/0/g, "").length - b.toString(2).replace(/0/g, "").length || a - b);
    for (const m of M) { if (bons.some(b => (b & m) === b)) continue; if (ferme(new Set(cand.filter((_, k) => m >> k & 1)))) bons.push(m); }
    const sets = bons.map(m => cand.filter((_, k) => m >> k & 1)), base = new Set(sets[0] || []);
    const surC = new Set(C.flat().filter(i => i !== G.D && i !== G.Y)), consq = [...De[G.D]].filter(i => i !== G.Y && !G.N[i].cache), pieges = sets.length ? cand.filter(i => !base.has(i) && !ferme(new Set([...base, i]))) : [];
    return { De, C, B, ouverts: B.filter(p => ouvert(G, De, p, vide)), sets, surC, consq, pieges };
  }
  const dit = (G, p) => p.map((x, k) => (k ? (G.a(p[k - 1], x) ? " → " : " ← ") : "") + G.N[x].nom).join("");
  function dessin(G, R) {
    const W = 640, cols = Math.max(...G.rang) + 1, L = Array.from({ length: cols }, (_, r) => G.N.map((_, i) => i).filter(i => G.rang[i] === r)), h = Math.max(...L.map(l => l.length)), H = Math.max(150, 74 * h + 30), s = document.createElementNS(NS, "svg"), el = (n, a, p) => { const e = document.createElementNS(NS, n); Object.entries(a).forEach(([k, v]) => e.setAttribute(k, v)); p.append(e); return e; };
    s.setAttribute("viewBox", `0 0 ${W} ${H}`); s.setAttribute("role", "img"); s.setAttribute("aria-label", "Votre graphe : " + G.A.map(([a, b]) => `${G.N[a].nom} vers ${G.N[b].nom}`).join(", ")); s.setAttribute("class", "graphe-causal");
    const m = el("marker", { id: "gc-pointe", viewBox: "0 0 10 10", refX: 9, refY: 5, markerWidth: 7, markerHeight: 7, orient: "auto-start-reverse" }, el("defs", {}, s)); el("path", { d: "M0 0L10 5L0 10z", class: "pointe" }, m);
    const larg = Math.min(150, (W - 20) / cols - 22), pos = []; L.forEach((l, r) => l.forEach((i, k) => { pos[i] = [10 + larg / 2 + (cols > 1 ? r * (W - 20 - larg) / (cols - 1) : 0), H / 2 + (k - (l.length - 1) / 2) * 74 + (r % 2 && l.length < h ? 14 : 0)]; }));
    const bord = ([x, y], [u, v]) => { const dx = u - x, dy = v - y, t = Math.min(larg / 2 / Math.abs(dx || 1e-9), 19 / Math.abs(dy || 1e-9)); return [x + dx * t, y + dy * t]; }, base = new Set(R.sets[0] || []);
    G.A.forEach(([a, b]) => { const long = G.rang[b] - G.rang[a] > 1, A = pos[a], B = pos[b], mi = [(A[0] + B[0]) / 2, (A[1] + B[1]) / 2 + (long ? (A[1] + B[1] > H ? 1 : -1) * Math.min(56, H / 2 - 24) : 0)], p = bord(A, mi), z = bord(B, mi); el("path", { d: long ? `M${p}Q${mi} ${z}` : `M${bord(A, B)}L${bord(B, A)}`, class: "fleche" + (G.N[a].cache || G.N[b].cache ? " cachee" : ""), "marker-end": "url(#gc-pointe)" }, s); });
    G.N.forEach((n, i) => { const [x, y] = pos[i]; el("rect", { x: x - larg / 2, y: y - 19, width: larg, height: 38, rx: 6, class: "noeud" + (i === G.D || i === G.Y ? " cle" : n.cache ? " cache" : base.has(i) ? " controle" : "") }, s); const t = el("text", { x, y: y + 5, "text-anchor": "middle", class: i === G.D || i === G.Y ? "cle" : "" }, s), max = Math.floor(larg / 7.4); t.textContent = n.nom.length > max ? n.nom.slice(0, max - 1) + "…" : n.nom; });
    return s;
  }
  const bloc = (titre, texte, L) => { const d = document.createElement("div"), h = document.createElement("h3"), p = document.createElement("p"); h.textContent = titre; p.textContent = texte.replace(/ ([:;?!»])/g, "\u00a0$1").replace(/« /g, "«\u00a0"); d.append(h, p); if (L && L.length) { const u = document.createElement("ul"); L.forEach(t => { const l = document.createElement("li"); l.textContent = t; u.append(l); }); d.append(u); } sortie.append(d); return d; };
  function calculer() {
    sortie.replaceChildren(); delete f.dataset.graphe;
    try {
      const G = lire(), R = analyse(G), nom = i => q(G.N[i].nom), D = nom(G.D), Y = nom(G.Y), s = n => n > 1 ? "s" : "";
      bloc("1. Votre graphe", `${G.n} variables et ${G.A.length} flèche${s(G.A.length)}. Cadre plein : la cause et le résultat. Cadre pointillé : une variable cachée.` + (R.sets.length && R.sets[0].length ? " Fond coloré : à contrôler." : "")).append((() => { const w = document.createElement("div"); w.className = "defile"; w.tabIndex = 0; w.setAttribute("role", "group"); w.setAttribute("aria-label", "Dessin du graphe"); w.append(dessin(G, R)); return w; })());
      bloc("2. L'effet cherché", R.C.length ? `L'effet de ${D} sur ${Y} passe par ${R.C.length} chemin${s(R.C.length)} :` : `Aucun chemin de flèches ne va de ${D} à ${Y}. Selon votre graphe, il n'y a pas d'effet : tout lien observé vient d'ailleurs.`, R.C.slice(0, 8).map(p => dit(G, p)));
      bloc("3. Les liens qui ne sont pas un effet", R.ouverts.length ? `${R.ouverts.length} chemin${s(R.ouverts.length)} ouvert${s(R.ouverts.length)} crée${R.ouverts.length > 1 ? "nt" : ""} un lien trompeur${R.ouverts.length > 8 ? ". Voici les huit premiers" : ""} :` : "Aucun chemin trompeur n'est ouvert. Un simple écart mesure l'effet.", R.ouverts.slice(0, 8).map(p => dit(G, p)));
      if (!R.sets.length) { const c = [...new Set(R.ouverts.flat())].filter(i => G.N[i].cache).map(nom); bloc("4. Que contrôler ?", `Aucun ensemble de variables mesurées ne suffit. ` + (c.length ? `Le problème vient de ${liste(c)}. ` : "") + "Il faut mesurer cette cause, ou changer de méthode : tirage au sort, instrument, comparaison avant et après."); }
      else if (!R.sets[0].length) bloc("4. Que contrôler ?", "Rien n'est nécessaire. Une cause du résultat, mesurée avant le traitement, peut rendre la réponse plus précise.");
      else bloc("4. Que contrôler ?", R.sets.length === 1 ? `Contrôlez ${liste(R.sets[0].map(nom))}. Cela suffit, et rien de moins ne suffit.` : `${R.sets.length} choix sont possibles, chacun aussi petit que possible${R.sets.length > 6 ? ". Voici les six premiers" : ""} :`, R.sets.length > 1 ? R.sets.slice(0, 6).map(z => liste(z.map(i => G.N[i].nom))) : null);
      const K = R.consq.map(i => `${G.N[i].nom} : ${R.surC.has(i) ? "sur le chemin de l'effet" : "conséquence de la cause"}`).concat(R.pieges.map(i => `${G.N[i].nom} : collision, elle ouvrirait un chemin`));
      bloc("5. Ce qu'il ne faut pas contrôler", K.length ? "Pour l'effet total, laissez de côté :" : "Rien de dangereux parmi les variables mesurées.", K);
      f.dataset.graphe = JSON.stringify({ noms: G.N.map(n => n.nom), sets: R.sets, ouverts: R.ouverts.length, causaux: R.C.length, pieges: R.pieges });
    } catch (e) { if (typeof e !== "string") throw e; const p = document.createElement("p"); p.className = "note"; p.textContent = e; sortie.replaceChildren(p); }
  }
  const exemple = k => { [zone.value, cC.value, cE.value] = EX[k]; }; exemple("formation");
  f.addEventListener("submit", e => { e.preventDefault(); calculer(); });
  f.querySelectorAll("[data-exemple]").forEach(b => b.addEventListener("click", () => { exemple(b.dataset.exemple); calculer(); }));
});
