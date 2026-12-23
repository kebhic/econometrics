/* Illustrations interactives. Chaque figure est calculée à partir de sa formule ; aucune n'est décorative.
   Une figure = <figure class="demo" data-demo="nom">. Tout se règle au clavier par des curseurs.
   Le mouvement ne démarre que sur demande, sauf sur l'accueil, et jamais si l'utilisateur a demandé moins d'animations. */
(function () {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const calme = matchMedia("(prefers-reduced-motion: reduce)");
  const fr = (x, d) => x.toLocaleString("fr-FR", { minimumFractionDigits: d, maximumFractionDigits: d });
  const el = (n, a, p) => { const e = document.createElementNS(NS, n); for (const k in a) e.setAttribute(k, a[k]); if (p) p.appendChild(e); return e; };
  const txt = (p, x, y, s, a) => { const e = el("text", Object.assign({ x, y }, a || {}), p); e.textContent = s; return e; };
  const chemin = pts => pts.map((p, i) => (i ? "L" : "M") + p[0].toFixed(1) + " " + p[1].toFixed(1)).join("");

  function cadre(fig, W, H, titre) {
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": titre });
    fig.insertBefore(svg, fig.firstChild);
    return svg;
  }
  function commandes(fig) {
    const d = document.createElement("div"); d.className = "demo-commandes";
    fig.insertBefore(d, fig.querySelector("figcaption")); return d;
  }
  function curseur(d, nom, min, max, pas, val, dec, f) {
    const l = document.createElement("label"), s = document.createElement("span"), i = document.createElement("input");
    s.textContent = nom + " : " + fr(val, dec);
    Object.assign(i, { type: "range", min, max, step: pas, value: val });
    i.addEventListener("input", () => { s.textContent = nom + " : " + fr(+i.value, dec); f(+i.value, true); });
    l.append(s, i); d.appendChild(l);
    return v => { i.value = v; s.textContent = nom + " : " + fr(v, dec); };
  }
  function bouton(d, nom, f) {
    const b = document.createElement("button"); b.type = "button"; b.className = "bouton second"; b.textContent = nom;
    b.addEventListener("click", f); d.appendChild(b); return b;
  }
  function sortie(d) { const o = document.createElement("output"); d.appendChild(o); return o; }
  /* anime(durée, étape) : étape reçoit t de 0 à 1 ; rend une fonction d'arrêt */
  function anime(ms, etape) {
    if (calme.matches) { etape(1); return () => {}; }
    let t0, id = requestAnimationFrame(function b(t) { t0 = t0 || t; const u = Math.min(1, (t - t0) / ms); etape(u); if (u < 1) id = requestAnimationFrame(b); });
    return () => cancelAnimationFrame(id);
  }
  const douce = t => 1 - Math.pow(1 - t, 3);

  const DEMOS = {
    /* y = b0 + b1 x sur les 235 ménages d'Engel ; la droite pivote autour du point moyen */
    regression(fig) {
      const P = window.ENGEL, W = 560, H = 380, g = 60, b = 44, X = 3000, Y = 2100;
      const px = x => g + x / X * (W - g - 26), py = y => H - b - y / Y * (H - b - 14);
      const n = P.length, mx = P.reduce((s, p) => s + p[0], 0) / n, my = P.reduce((s, p) => s + p[1], 0) / n;
      let sxx = 0, sxy = 0, syy = 0;
      P.forEach(p => { sxx += (p[0] - mx) ** 2; sxy += (p[0] - mx) * (p[1] - my); syy += (p[1] - my) ** 2; });
      const best = sxy / sxx;
      const svg = cadre(fig, W, H, "Nuage de 235 ménages, revenu en abscisse et dépense alimentaire en ordonnée, avec une droite dont on règle la pente");
      for (let k = 0; k <= 3; k++) { el("line", { x1: px(k * 1000), x2: px(k * 1000), y1: 14, y2: H - b, class: "grille" }, svg); txt(svg, px(k * 1000), H - b + 16, k ? k + " 000" : "0", { "text-anchor": "middle" }); }
      for (let k = 1; k <= 2; k++) { el("line", { x1: g, x2: W - 26, y1: py(k * 1000), y2: py(k * 1000), class: "grille" }, svg); txt(svg, g - 6, py(k * 1000) + 4, k + " 000", { "text-anchor": "end" }); }
      txt(svg, W - 26, H - 6, "revenu (francs belges)", { "text-anchor": "end" }); txt(svg, g + 6, 24, "dépense alimentaire");
      const V = P.filter(p => p[0] <= X && p[1] <= Y), res = el("g", { class: "residus" }, svg), pts = el("g", { class: "points" }, svg);
      const R = V.filter((p, i) => i % 3 === 0).map(p => [p, el("line", { x1: px(p[0]), x2: px(p[0]), y1: py(p[1]) }, res)]);
      V.forEach(p => el("circle", { cx: px(p[0]).toFixed(1), cy: py(p[1]).toFixed(1), r: 2.7 }, pts));
      const clip = el("clipPath", { id: "cadre-reg-" + Math.random().toString(36).slice(2) }, svg); el("rect", { x: g, y: 14, width: W - g - 26, height: H - b - 14 }, clip);
      const droite = el("line", { class: "droite", "clip-path": `url(#${clip.id})` }, svg);
      const d = commandes(fig); let fin = () => {};
      const pose = curseur(d, "Pente", 0, 1, 0.005, 0, 3, v => { fin(); trace(v); });
      const lancer = () => { fin(); fin = anime(2600, t => { const v = best * douce(t); pose(v); trace(v); }); };
      bouton(d, "Trouver la meilleure droite", lancer);
      const o = sortie(d);
      function trace(v) {
        const f = x => my + v * (x - mx);
        droite.setAttribute("x1", px(0)); droite.setAttribute("x2", px(X)); droite.setAttribute("y1", py(f(0))); droite.setAttribute("y2", py(f(X)));
        R.forEach(([p, l]) => l.setAttribute("y2", py(f(p[0]))));
        const r2 = (2 * v * sxy - v * v * sxx) / syy;
        o.textContent = "Part de la dispersion expliquée : " + fr(100 * r2, 1) + " %";
      }
      if (fig.dataset.auto !== undefined) { trace(0); lancer(); } else { pose(0.2); trace(0.2); }
    },

    /* f(x) = exp(-(x-m)²/2s²) / (s racine(2 pi)) */
    normale(fig) {
      const W = 560, H = 300, b = 34, A = 6;
      const px = x => (x + A) / (2 * A) * W, py = y => H - b - y / 0.85 * (H - b - 12), f = (x, m, s) => Math.exp(-((x - m) ** 2) / (2 * s * s)) / (s * Math.sqrt(2 * Math.PI));
      const svg = cadre(fig, W, H, "Densité de la loi normale, comparée à la loi centrée réduite");
      const xs = Array.from({ length: 241 }, (_, i) => -A + i * 2 * A / 240);
      const aire = el("path", { class: "aire" }, svg);
      el("path", { class: "reference", d: chemin(xs.map(x => [px(x), py(f(x, 0, 1))])) }, svg);
      const c = el("path", { class: "courbe" }, svg);
      el("line", { x1: 0, x2: W, y1: H - b, y2: H - b, class: "axe" }, svg);
      for (let k = -5; k <= 5; k++) txt(svg, px(k), H - b + 18, String(k).replace("-", "\u2212"), { "text-anchor": "middle" });
      const d = commandes(fig); let m = 0, s = 1;
      curseur(d, "Moyenne μ", -3, 3, 0.1, 0, 1, v => { m = v; trace(); });
      curseur(d, "Écart-type σ", 0.5, 2.5, 0.05, 1, 2, v => { s = v; trace(); });
      const o = sortie(d);
      function trace() {
        c.setAttribute("d", chemin(xs.map(x => [px(x), py(f(x, m, s))])));
        const z = Array.from({ length: 61 }, (_, i) => m - s + i * 2 * s / 60);
        aire.setAttribute("d", chemin([[px(m - s), py(0)]].concat(z.map(x => [px(x), py(f(x, m, s))]), [[px(m + s), py(0)]])) + "Z");
        o.textContent = `68,3 % de la probabilité est entre ${fr(m - s, 2)} et ${fr(m + s, 2)} (zone colorée)`;
      }
      trace();
    },

    /* t(k+1) = t(k) - a f'(t(k)), avec f(t) = (t-2)² */
    gradient(fig) {
      const W = 560, H = 300, b = 34, px = x => (x + 3) / 10 * W, py = y => H - b - y / 26 * (H - b - 12), f = t => (t - 2) ** 2;
      const svg = cadre(fig, W, H, "Fonction (t moins 2) au carré et itérations de la descente de gradient depuis t égal à moins 2,5");
      el("path", { class: "reference", d: chemin(Array.from({ length: 121 }, (_, i) => -3 + i / 12).map(x => [px(x), py(f(x))])) }, svg);
      el("line", { x1: 0, x2: W, y1: H - b, y2: H - b, class: "axe" }, svg);
      for (let k = -2; k <= 6; k += 2) txt(svg, px(k), H - b + 18, String(k).replace("-", "\u2212"), { "text-anchor": "middle" });
      const trajet = el("path", { class: "trajet" }, svg), G = el("g", { class: "points" }, svg);
      const d = commandes(fig); let a = 0.1, fin = () => {};
      curseur(d, "Pas α", 0.02, 1.1, 0.01, 0.1, 2, v => { a = v; fin(); trace(20); });
      bouton(d, "Rejouer", () => { fin(); fin = anime(2600, t => trace(Math.max(1, Math.round(20 * t)))); });
      const o = sortie(d);
      function trace(K) {
        const T = [-2.5]; for (let k = 0; k < K; k++) T.push(T[k] - a * 2 * (T[k] - 2));
        const vus = T.filter(t => t >= -3 && t <= 7);
        G.replaceChildren(); vus.forEach((t, i) => el("circle", { cx: px(t), cy: py(f(t)), r: i === vus.length - 1 ? 6 : 3.5 }, G));
        trajet.setAttribute("d", chemin(vus.map(t => [px(t), py(f(t))])));
        const q = Math.abs(1 - 2 * a), der = T[T.length - 1];
        o.textContent = q < 1 - 1e-9 ? `Après ${K} pas : t = ${fr(der, 3)}. L'écart à 2 est multiplié par ${fr(q, 2)} à chaque pas` : (Math.abs(q - 1) < 1e-9 ? "Le pas est trop grand : la suite oscille sans converger" : "Le pas est trop grand : la suite diverge");
      }
      trace(20);
    },

    /* y(t) = phi y(t-1) + e(t), mêmes tirages e(t) pour toutes les valeurs de phi */
    ar1(fig) {
      const W = 560, H = 300, N = 200; let g = 20261223;
      const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; };
      const e = Array.from({ length: N }, () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()));
      const svg = cadre(fig, W, H, "Série simulée de 200 dates suivant un processus autorégressif d'ordre un");
      const zero = el("line", { x1: 0, x2: W, class: "axe" }, svg), c = el("path", { class: "courbe" }, svg);
      const d = commandes(fig);
      curseur(d, "Coefficient φ", 0, 1, 0.01, 0.6, 2, trace);
      const o = sortie(d);
      function trace(phi) {
        const y = []; e.forEach((v, t) => y.push((t ? phi * y[t - 1] : 0) + v));
        const M = Math.max(6, ...y.map(Math.abs)) * 1.05, py = v => H / 2 - v / M * (H / 2 - 8);
        zero.setAttribute("y1", H / 2); zero.setAttribute("y2", H / 2);
        c.setAttribute("d", chemin(y.map((v, t) => [t / (N - 1) * W, py(v)])));
        o.textContent = phi >= 1 ? "Racine unitaire : un choc ne s'efface jamais, la variance croît avec le temps"
          : phi === 0 ? "Bruit blanc : aucune mémoire" : `Un choc perd la moitié de son effet en ${fr(Math.log(0.5) / Math.log(phi), 1)} périodes. Échelle verticale : ± ${fr(M, 0)}`;
      }
      trace(0.6);
    },

    /* pente = somme w_i y_i ; trois listes de poids sans biais, appliquées aux mêmes tirages */
    regles(fig) {
      const x = window.ENGEL.map(p => p[0]).sort((a, b) => a - b), n = x.length, h = Math.floor(n / 2), S = 114.1, B = 0.4852, A = 147.48;
      const som = v => v.reduce((s, t) => s + t, 0), mx = som(x) / n, sxx = x.reduce((s, t) => s + (t - mx) ** 2, 0), dg = som(x.slice(n - h)) - som(x.slice(0, h));
      const REGLES = [["Moindres carrés", x.map(t => (t - mx) / sxx)], ["Deux moitiés", x.map((t, i) => i < h ? -1 / dg : i >= n - h ? 1 / dg : 0)],
        ["Le plus pauvre et le plus riche", x.map((t, i) => (i === n - 1 ? 1 : i === 0 ? -1 : 0) / (x[n - 1] - x[0]))]];
      const W = 560, H = 400, b = 34, lo = 0.365, hi = 0.605, K = 48, L = (H - b) / 3, px = v => (v - lo) / (hi - lo) * W;
      const svg = cadre(fig, W, H, "Trois histogrammes superposés des pentes estimées, un par règle, autour de la vraie pente 0,485");
      const G = REGLES.map(([nom], r) => { const g = el("g", { class: "barres b" + r }, svg); el("line", { x1: 0, x2: W, y1: L * (r + 1), y2: L * (r + 1), class: "axe" }, svg); txt(svg, 4, L * r + 20, nom); return g; });
      el("line", { x1: px(B), x2: px(B), y1: 4, y2: H - b, class: "vrai" }, svg);
      for (let v = 0.4; v < 0.6; v += 0.05) txt(svg, px(v), H - b + 20, fr(v, 2), { "text-anchor": "middle" });
      const d = commandes(fig); let g, z, C, sm, sq, N, fin = () => {};
      const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; };
      const vide = () => { g = 20261223; C = REGLES.map(() => new Array(K).fill(0)); sm = [0, 0, 0]; sq = [0, 0, 0]; N = 0; };
      const tire = m => { for (; m > 0; m--) { const y = x.map(t => A + B * t + S * Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())); N++;
        REGLES.forEach(([, w], r) => { let e = 0; for (let i = 0; i < n; i++) e += w[i] * y[i]; sm[r] += e; sq[r] += e * e; const k = Math.floor((e - lo) / (hi - lo) * K); if (k >= 0 && k < K) C[r][k]++; }); } };
      const lance = (m, ms) => { fin(); let faits = 0; fin = anime(ms, t => { const v = Math.round(m * t); tire(v - faits); faits = v; trace(); }); };
      bouton(d, "Tirer 10 échantillons", () => lance(10, 700));
      bouton(d, "Tirer 500 échantillons", () => lance(500, 1800));
      bouton(d, "Recommencer", () => { fin(); vide(); tire(200); trace(); });
      const o = sortie(d);
      function trace() {
        const M = Math.max(4, ...C[0]) * 1.12;
        C.forEach((c, r) => { G[r].replaceChildren(); c.forEach((v, k) => { if (v) { const q = v / M * (L - 26); el("rect", { x: (k * W / K + 0.7).toFixed(1), width: (W / K - 1.4).toFixed(1), y: (L * (r + 1) - q).toFixed(1), height: q.toFixed(1) }, G[r]); } }); });
        o.textContent = `${N.toLocaleString("fr-FR")} échantillons. ` + REGLES.map(([nom], r) => `${nom} : moyenne ${fr(sm[r] / N, 3)}, écart-type ${fr(Math.sqrt(Math.max(0, sq[r] / N - (sm[r] / N) ** 2)), 3)}`).join(" ; ") + ".";
      }
      vide(); tire(200); trace();
    }
  };
  document.querySelectorAll("figure.demo").forEach(f => { if (DEMOS[f.dataset.demo]) { try { DEMOS[f.dataset.demo](f); f.classList.add("prete"); } catch (x) { console.error(x); } } });
})();
