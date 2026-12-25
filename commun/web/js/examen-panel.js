/* Examiner un panel : trous, partage de la variance et trois pentes (E-STA, chapitre 1), régression empilée et grappes (chapitre 2), effets fixes (chapitre 3).
   Panel équilibré ou non. Tout est calculé dans la page ; rien n'est envoyé ni enregistré. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const f = document.querySelector("[data-panel-examen]"); if (!f) return;
  const zone = f.querySelector("textarea"), log = f.querySelector("input"), sortie = f.querySelector(".resultat"), ici = document.querySelector('script[src*="examen-panel.js"]').src;
  const fr = (x, d) => x.toLocaleString("fr-FR", { minimumFractionDigits: d, maximumFractionDigits: d }).replace("-", "\u2212"), nombre = t => { const v = t.trim().replace(/[\s\u202f\u00a0]/g, "").replace(",", ".").replace("\u2212", "-"); return v === "" ? NaN : Number(v); };
  const signif = x => { const a = Math.abs(x); return fr(x, a >= 100 || a === 0 ? 0 : Math.min(8, Math.max(0, 2 - Math.floor(Math.log10(a))))); };
  /* quantile de Student à 97,5 %, développement en 1/nu ; exact à 0,01 près dès 4 degrés de liberté */
  const student = n => { const z = 1.959964, g = [(z ** 3 + z) / 4, (5 * z ** 5 + 16 * z ** 3 + 3 * z) / 96, (3 * z ** 7 + 19 * z ** 5 + 17 * z ** 3 - 15 * z) / 384]; return z + g[0] / n + g[1] / n ** 2 + g[2] / n ** 3; };
  const refus = t => { const p = document.createElement("p"); p.className = "note"; p.textContent = t; sortie.replaceChildren(p); delete f.dataset.brut; };
  function bloc(titre, texte, u, t) { const d = document.createElement("div"), h = document.createElement("h3"), p = document.createElement("p"), a = document.createElement("a"); h.textContent = titre; p.textContent = texte.replace(/ ([:;?!])/g, "\u00a0$1") + " "; a.href = u; a.textContent = t; p.append(a); d.append(h, p); sortie.append(d); }
  function lire() {
    const L = zone.value.split(/\r?\n/).filter(l => l.trim()); if (!L.length) throw "Collez d'abord un tableau, ou choisissez un exemple."; if (L.length > 50000) throw "Le tableau dépasse 50 000 lignes : c'est trop pour cette page.";
    const sep = L[0].includes("\t") ? "\t" : L[0].includes(";") ? ";" : /\s+/, D = [], vus = new Set();
    for (let i = 0; i < L.length; i++) {
      const c = L[i].trim().split(sep); if (c.length !== 4) throw `Ligne ${i + 1} : ${c.length} colonne${c.length > 1 ? "s" : ""} au lieu de 4.`;
      let y = nombre(c[2]), x = nombre(c[3]); if (i === 0 && Number.isNaN(y) && Number.isNaN(x)) continue; if (!Number.isFinite(y) || !Number.isFinite(x)) throw `Ligne ${i + 1} : « ${(Number.isFinite(y) ? c[3] : c[2]).slice(0, 30)} » n'est pas un nombre. Retirez les lignes incomplètes.`;
      const k = c[0].trim(), t = c[1].trim(), cle = k + "\u0000" + t; if (vus.has(cle)) throw `Ligne ${i + 1} : l'individu « ${k.slice(0, 30)} » a déjà une ligne pour la date ${t.slice(0, 20)}. Il faut une seule ligne par individu et par date.`; vus.add(cle);
      if (log.checked) { if (y <= 0 || x <= 0) throw `Ligne ${i + 1} : le logarithme demande des valeurs positives.`; y = Math.log(y); x = Math.log(x); } D.push([k, t, y, x]);
    }
    return D;
  }
  function examiner() {
    sortie.replaceChildren(); let D; try { D = lire(); } catch (e) { if (typeof e !== "string") throw e; return refus(e); }
    const G = new Map(), dates = new Set(); for (const r of D) { if (!G.has(r[0])) G.set(r[0], []); G.get(r[0]).push(r); dates.add(r[1]); }
    const g = [...G.values()], N = g.length, n = D.length, som = v => v.reduce((s, a) => s + a, 0), moy = (v, j) => som(v.map(r => r[j])) / v.length; if (N < 5) return refus(`Il y a ${N} individu${N > 1 ? "s" : ""}. Il en faut au moins 5.`); if (n < 2 * N) return refus("Il faut en moyenne au moins deux dates par individu.");
    const my = moy(D, 2), mx = moy(D, 3), T = g.map(v => v.length), ay = g.map(v => moy(v, 2)), ax = g.map(v => moy(v, 3)), Sxx = som(D.map(r => (r[3] - mx) ** 2)), Syy = som(D.map(r => (r[2] - my) ** 2)), Sxy = som(D.map(r => (r[3] - mx) * (r[2] - my))), Bxx = som(T.map((t, i) => t * (ax[i] - mx) ** 2)), Byy = som(T.map((t, i) => t * (ay[i] - my) ** 2)), Bxy = som(T.map((t, i) => t * (ax[i] - mx) * (ay[i] - my)));
    if (Sxx < 1e-12 * (1 + n * mx * mx) || Syy < 1e-12 * (1 + n * my * my)) return refus("Une des deux variables ne change jamais : il n'y a rien à comparer.");
    const plein = N * dates.size, trous = plein - n, q = Bxx / Sxx, qy = Byy / Syy, fixe = 1 - q < 1e-9, sans = q < 1e-9, b = Sxy / Sxx, bi = sans ? null : Bxy / Bxx, bw = fixe ? null : (Sxy - Bxy) / (Sxx - Bxx);
    bloc("1. Votre tableau", `${N} individus, ${dates.size} dates, ${fr(n, 0)} lignes. ` + (trous ? `Le panel n'est pas équilibré : il manque ${fr(trous, 0)} ligne${trous > 1 ? "s" : ""} sur ${fr(plein, 0)}. Cherchez pourquoi.` : "Le panel est équilibré : aucune ligne ne manque."), "01-structure-variance.html", "Chapitre 1");
    bloc("2. Où est la variance ?", `Entre les individus : ${fr(100 * qy, 1)}\u00a0% pour y, ${fr(100 * q, 1)}\u00a0% pour x. ` + (fixe ? "La variable x ne change pas dans le temps : on ne peut comparer que les individus entre eux." : q > 0.9 ? "Presque toute l'information sur x vient de la comparaison entre individus." : q < 0.3 ? "L'information sur x vient surtout des changements dans le temps." : "Les deux comparaisons apportent de l'information."), "01-structure-variance.html", "Chapitre 1");
    bloc("3. Trois pentes", `Toutes les lignes : ${signif(b)}. ` + (sans ? "" : `Entre les individus : ${signif(bi)}. `) + (fixe ? "" : `Dans chaque individu : ${signif(bw)}. `) + (fixe || sans ? "" : bi * bw < 0 ? "Les deux comparaisons n'ont pas le même signe : dites toujours laquelle vous faites." : Math.abs(bi - bw) > 0.25 * Math.max(Math.abs(bi), Math.abs(bw)) ? "Elles sont assez différentes. Un effet individuel est peut-être lié à x : voyez le point 5." : "Elles sont assez proches."), "01-structure-variance.html", "Chapitre 1");
    const a = my - b * mx, E = g.map(v => v.map(r => r[2] - a - b * r[3])), Q = som(E.flat().map(e => e * e)); if (Q < 1e-12 * Syy) return refus("Les points sont exactement sur une droite : il n'y a pas d'erreur à mesurer.");
    const s = Math.sqrt(Q / (n - 2) / Sxx), M = som(g.map((v, i) => som(v.map((r, j) => (r[3] - mx) * E[i][j])) ** 2)), c = Math.sqrt(N / (N - 1) * (n - 1) / (n - 2) * M) / Sxx, m = E.map(e => som(e) / e.length), B = som(m.map((v, i) => T[i] * v * v)) / (N - 1), W = (Q - B * (N - 1)) / (n - N), T0 = (n - som(T.map(t => t * t)) / n) / (N - 1), rho = (B - W) / (B + (T0 - 1) * W), tc = b / s, tg = b / c, crit = student(N - 1);
    bloc("4. Quelle précision ?", `Écart-type classique : ${signif(s)}, donc t = ${fr(tc, 1)}. Par grappes : ${signif(c)}, donc t = ${fr(tg, 1)}, pour un seuil de ${fr(crit, 2)}. ` + (c > 1.05 * s ? `La formule classique est ${fr(c / s, 1)} fois trop petite. ` : c < 0.95 * s ? "Ici, l'écart-type par grappes est plus petit que le classique. " : "Les deux sont proches. ") + `Deux erreurs d'un même individu ont une corrélation de ${fr(rho, 2)}. ` + (Math.abs(tc) > 1.96 && Math.abs(tg) <= crit ? "L'effet semblait net ; il ne se distingue plus du hasard. " : "") + (N < 40 ? `Attention : avec ${N} individus, même les grappes peuvent être trop optimistes.` : ""), "02-moindres-carres-empiles.html", "Chapitre 2");
    if (!fixe) {
      /* effets fixes : écarts aux moyennes (3.2), puis individus et dates par retraits successifs, valables aussi pour un panel non équilibré (3.10) */
      const pente = (vx, vy) => { const A = som(vx.flat().map(v => v * v)); if (A < 1e-10 * Sxx) return null; const p = som(vx.flat().map((v, i) => v * vy.flat()[i])) / A; return [p, Math.sqrt(N / (N - 1) * som(vx.map((l, i) => som(l.map((v, j) => v * (vy[i][j] - p * v))) ** 2))) / A]; };
      const cx = g.map((v, i) => v.map(r => r[3] - ax[i])), cy = g.map((v, i) => v.map(r => r[2] - ay[i])), rang = new Map([...dates].map((t, i) => [t, i])), J = g.map(v => v.map(r => rang.get(r[1]))), nb = new Array(dates.size).fill(0); J.flat().forEach(t => nb[t]++);
      const annees = V => { let v = V.map(l => l.slice()); for (let k = 0; k < 2000; k++) { const m = new Array(nb.length).fill(0); let e = 0; v.forEach((l, i) => l.forEach((a, j) => { m[J[i][j]] += a; })); m.forEach((a, t) => { m[t] = a / nb[t]; }); v = v.map((l, i) => { const w = l.map((a, j) => a - m[J[i][j]]), c = som(w) / w.length; e = Math.max(e, Math.abs(c)); return w.map(a => a - c); }); if (e < 1e-13 * Math.sqrt(Math.max(Sxx, Syy) / n)) break; } return v; };
      const f1 = pente(cx, cy), f2 = pente(annees(cx), annees(cy)), dit = p => `${signif(p[0])}, écart-type par grappes ${signif(p[1])}, t = ${fr(p[0] / p[1], 1)}`, net = p => Math.abs(p[0] / p[1]) > crit;
      bloc("5. Effets fixes", `Effets d'individu : ${dit(f1)}. ` + (f2 ? `Effets d'individu et de date : ${dit(f2)}. ` + (net(f1) && !net(f2) ? "Le lien n'est plus net quand on retire les dates : une tendance commune à tous pouvait le créer." : net(f1) && net(f2) && f1[0] * f2[0] < 0 ? "Le signe change quand on retire les dates : ne concluez pas sans comprendre pourquoi." : net(f2) ? "Le lien reste net quand on retire ce qui est commun à chaque date." : "Aucun lien net dans le temps.") : "Une fois les dates retirées, x ne change plus : on ne peut pas ajouter d'effets de date.") + (1 - q < 0.1 ? ` Prudence : seulement ${fr(100 * (1 - q), 1)}\u00a0% de la variance de x est utilisée, donc une petite erreur de mesure compte beaucoup.` : ""), "03-effets-fixes.html", "Chapitre 3");
      f.dataset.fixe = JSON.stringify({ f1, f2 });
    }
    f.dataset.brut = JSON.stringify({ N, n, trous, q, qy, b, bi, bw, s, c, rho, crit });
  }
  function exemple(noms) { const [v, w] = noms.split(","), P = window.PANEL, L = ["pays;année;y;x"]; P.codes.forEach((k, i) => { if (v !== "travail" || k !== "VEN") P[v][i].forEach((y, t) => L.push(`${k};${1990 + t};${String(y).replace(".", ",")};${String(P[w][i][t]).replace(".", ",")}`)); }); zone.value = L.join("\n"); log.checked = true; examiner(); }
  f.addEventListener("submit", e => { e.preventDefault(); examiner(); });
  f.querySelectorAll("[data-exemple]").forEach(b => b.addEventListener("click", () => {
    if (window.PANEL) return exemple(b.dataset.exemple); const s = document.createElement("script"); s.src = ici.replace(/examen-panel\.js.*$/, "panel.js"); s.addEventListener("load", () => exemple(b.dataset.exemple)); s.addEventListener("error", () => refus("L'exemple n'a pas pu être chargé.")); document.head.append(s);
  }));
});
