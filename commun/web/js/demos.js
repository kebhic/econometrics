/* Illustrations interactives. Chaque figure est calculée à partir de sa formule ; aucune n'est décorative.
   Une figure = <figure class="demo" data-demo="nom">. Tout se règle au clavier par des curseurs.
   Le mouvement ne démarre que sur demande, sauf sur l'accueil, et jamais si l'utilisateur a demandé moins d'animations. */
(function () {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const calme = matchMedia("(prefers-reduced-motion: reduce)");
  const fr = (x, d) => x.toLocaleString("fr-FR", { minimumFractionDigits: d, maximumFractionDigits: d }).replace("-", "\u2212");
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
  /* champ numérique : accepte la virgule ou le point */
  function champ(d, nom, val, f) {
    const l = document.createElement("label"), s = document.createElement("span"), i = document.createElement("input");
    l.className = "champ"; s.textContent = nom;
    Object.assign(i, { type: "text", inputMode: "decimal", value: val, autocomplete: "off" });
    i.addEventListener("input", () => f(lireNombre(i.value)));
    l.append(s, i); d.appendChild(l); return lireNombre(val);
  }
  const lireNombre = t => { const v = String(t).trim().replace(/\s/g, "").replace(",", ".").replace("\u2212", "-"); return v === "" ? NaN : Number(v); };
  /* P(F(q, nu) > f) : rapport de deux aires, méthode de Simpson ; Student bilatéral si q = 1 et f = t² */
  function queue(f, q, nu) {
    const g = t => Math.pow(Math.sin(t), q - 1) * Math.pow(Math.abs(Math.cos(t)), nu - 1);
    const aire = (a, b) => { const n = 1200, h = (b - a) / n; let s = g(a) + g(b); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * g(a + i * h); return s * h / 3; };
    const fin = Math.min(Math.PI / 2, 12 / Math.sqrt(nu)), a = Math.atan(Math.sqrt(q * f / nu));
    return a >= fin ? 0 : Math.min(1, aire(a, fin) / aire(0, fin));
  }
  function critique(alpha, q, nu) { let a = 0, b = 1e5; for (let i = 0; i < 70; i++) { const c = (a + b) / 2; if (queue(c, q, nu) > alpha) a = c; else b = c; } return (a + b) / 2; }
  const pv = p => p < 0.0001 ? "p < 0,0001" : "p = " + fr(p, 4);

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

  /* régression simple : coefficients, leviers, résidus studentisés, distances de Cook, pentes sans chaque point */
  function diagnostics(P) {
    const n = P.length, mx = P.reduce((s, p) => s + p[0], 0) / n, my = P.reduce((s, p) => s + p[1], 0) / n, S = P.reduce((s, p) => s + (p[0] - mx) ** 2, 0), b = P.reduce((s, p) => s + (p[0] - mx) * (p[1] - my), 0) / S, a = my - b * mx;
    const e = P.map(p => p[1] - a - b * p[0]), h = P.map(p => 1 / n + (p[0] - mx) ** 2 / S), Q = e.reduce((s, v) => s + v * v, 0), s2 = Q / (n - 2);
    return { a, b, e, h, t: e.map((v, i) => { const r = (Q - v * v / (1 - h[i])) / (n - 3); return Math.abs(v) < 1e-12 ? 0 : r > 1e-12 * Q ? v / Math.sqrt(r * (1 - h[i])) : Infinity; }), c: e.map((v, i) => Q ? v * v * h[i] / (2 * s2 * (1 - h[i]) ** 2) : 0), sans: e.map((v, i) => b - (P[i][0] - mx) / S * v / (1 - h[i])) };
  }
  function theilSen(P) {
    const med = v => { v.sort((x, y) => x - y); const k = v.length >> 1; return v.length % 2 ? v[k] : (v[k - 1] + v[k]) / 2; }, p = [];
    for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) if (P[i][0] !== P[j][0]) p.push((P[j][1] - P[i][1]) / (P[j][0] - P[i][0]));
    const b = med(p); return [med(P.map(q => q[1] - b * q[0])), b];
  }

  /* hausse mensuelle des prix à Alger et de M2, février 2002 à décembre 2024, en 100 fois la variation du logarithme */
  const SPECTRE = { prix: [.412,-.216,-.59,-.723,-.668,.748,.416,.306,.315,.647,-.293,-.609,1.932,-.436,.475,.952,1.755,.169,.981,.186,.712,.055,-.758,1.089,-.073,1.06,.227,-.5,-.484,.137,-.229,1.96,.332,-.773,-.579,1.496,.553,.461,.327,-1.368,-.314,-.675,-.344,-.091,.48,-.072,.765,.902,-.312,.985,1.01,-.192,-.404,-.741,.891,.743,.963,-.597,.52,-.52,.597,.748,-.421,-.457,1.501,.721,.481,1.726,.511,-.702,.504,-.778,.852,1.763,.024,-.154,-.92,-.739,2.385,1.817,.008,.315,.173,-.197,1.508,1.226,.237,-2.297,.32,1.54,1.645,1.171,.201,.246,-.007,-.768,.553,.764,-.936,1.356,.162,-.501,1.641,-.262,.53,.837,-.685,.051,.462,.724,.121,.725,-.021,.966,2.111,-.821,.849,.322,-.46,2.285,2.129,1.438,.891,-1.093,-.3,.533,1.167,.594,1.925,-1.334,.411,1.161,-.15,.511,-.411,-.714,.695,-.4,.936,-.479,-.1,-.802,.896,.684,-.254,.81,-.593,.303,1.758,.109,.357,.699,1.979,-.555,-.178,.113,.643,.709,-.333,.421,.454,-.676,1.088,2.259,-.414,-.724,.73,.758,-.203,1.847,.944,.679,1.344,-.48,.416,.376,-.662,1.517,.191,1.794,-.581,1.153,.362,-.373,.285,-1.432,1.773,1.082,.529,-.036,.258,.49,-.581,.747,.576,1.803,1.079,-1.937,.454,.32,1.187,-.448,-1.024,.384,-.487,.933,.015,.982,-.281,-.701,1.045,1.216,-.105,-.619,.024,-.116,-.584,1.232,.282,.964,.161,-1.101,.114,1.128,1.663,-.39,.102,.575,.42,1.787,1.507,-.111,-.465,.709,1.413,1.975,1.239,-.259,-.645,1.078,.575,1.882,2.135,-.532,.705,-.6,1.836,.878,.717,-.177,.389,1.095,1.083,2.083,1.96,-.317,-.207,-.382,2.154,.681,-.496,.507,-.616,-.309,-.581,1.59,.274,.144,1.321,.826,1.018,.077,-.094,-.597,-.728], monnaie: [2.098,.281,2.326,1.67,.963,1.822,1.955,2.057,1.292,.832,-3.41,3.02,5.036,-1.311,-3.222,1.64,2.939,.419,1.826,2.134,-.13,1.126,1.027,2.623,1.306,-1.108,1.459,.945,1.769,1.058,1.821,.594,1.149,1.447,-2.233,4.34,3.365,-2.486,1.896,.787,-1.576,3.773,.124,1.047,1.255,-.711,-1.176,1.87,3.606,-2.309,1.634,.992,.005,2.019,.186,.11,4.534,3.02,1.451,2.745,-1.037,.262,2.503,2.059,2.604,.173,2.397,1.246,1.571,3.541,1.413,2.532,2.023,-.081,2.617,1.368,1.193,.222,-.77,1.054,1.866,2.174,.677,-1.076,-.776,.452,1.47,-1.181,-.023,-.381,1.467,.769,.705,.138,1.509,1.814,1.439,1.428,.176,1.342,1.573,.848,1.048,2.066,1.675,.232,.717,2.149,1.057,2.533,2.1,1.638,-.985,2.763,2.938,-.318,1.615,2.154,.51,1.94,1.778,2.088,-.849,.459,1.368,1.476,-.331,1.808,1.775,.218,-1.351,1.656,.822,.403,-.925,.007,.248,2.198,1.066,1.071,.558,.746,.224,2.107,.862,2.128,.13,1.241,.93,2.571,.925,.495,1.322,1.4,-.471,.57,-2.147,.523,.275,.433,.215,.827,-.146,.258,-.008,.202,-.874,3.118,-.922,-.054,.648,.127,-1.591,.043,1.336,.032,-.28,.133,-1.777,1.806,.52,1.165,-1.229,.132,1.787,1.516,.589,-.948,.842,2.286,-.415,3.353,1.621,-.637,.722,.432,1.104,1.531,.083,-.596,.691,3.623,-1.402,2.529,.235,1.238,.123,-.467,-1.859,.074,-1.835,-.192,-.294,-.399,.062,.927,1.162,1.371,1.141,.179,-.018,-.05,-.024,.117,.186,.937,.823,-.003,1.424,.925,.81,2.051,.2,2.34,.499,1.021,1.483,1.254,.707,.371,1.381,1.12,.9,.905,2.139,1.644,.911,.681,.181,.651,2.67,1.364,.836,2.569,-2.032,.708,.828,.132,2.263,-.734,.061,-.058,-.157,1.976,-.618,1.509,.299,3.608,-1.091,1.713,1.088,1.063,-1.107,.922,-.714] };

  /* 144 pays, 1990 à 2019 : fichier chargé seulement par les figures qui en ont besoin */
  /* réponses par oui ou non : fichier chargé seulement par les figures qui en ont besoin */
  function binaire(suite) {
    if (window.BINAIRE) return suite(); const s = document.createElement("script"); s.src = document.querySelector('script[src*="demos.js"]').src.replace(/demos\.js.*$/, "binaire.js"); s.addEventListener("load", suite); document.head.append(s);
  }
  /* pentes par pays sur les variations annuelles a à b (logarithmes, moins la moyenne de l'année), sans le Venezuela */
  function pentesPays(a, b) {
    const codes = PANEL.codes.filter(c => c !== "VEN"), var1 = M => { const D = M.filter((_, i) => PANEL.codes[i] !== "VEN").map(l => Array.from({ length: b - a }, (_, t) => Math.log(l[a + t + 1] / l[a + t]))), m = D[0].map((_, t) => D.reduce((s, l) => s + l[t], 0) / D.length); return D.map(l => { const z = l.map((v, t) => v - m[t]), c = z.reduce((s, v) => s + v, 0) / z.length; return z.map(v => v - c); }); };
    const X = var1(PANEL.capital), Y = var1(PANEL.travail), p = (u, v) => u.reduce((s, q, t) => s + q * v[t], 0), xx = X.map(l => p(l, l)), xy = X.map((l, i) => p(l, Y[i])), yy = Y.map(l => p(l, l)), B = xy.map((v, i) => v / xx[i]); return { codes, xx, xy, yy, b: B, v: B.map((q, i) => (yy[i] - q * xy[i]) / (b - a - 2) / xx[i]) };
  }
  /* vraisemblance restreinte : zéro de la dérivée par dichotomie */
  function reml(b, v) {
    const som = l => l.reduce((s, a) => s + a, 0), z = t => { const w = v.map(a => 1 / (t + a)), W = som(w), m = som(b.map((a, i) => w[i] * a)) / W; return [W - som(w.map(a => a * a)) / W - som(b.map((a, i) => (w[i] * (a - m)) ** 2)), m]; }, c = som(b) / b.length; let bas = 0, haut = 10 * som(b.map(a => (a - c) ** 2)) / (b.length - 1); if (z(0)[0] >= 0) haut = 0;
    for (let k = 0; haut > 0 && k < 80; k++) { const m = (bas + haut) / 2; if (z(m)[0] < 0) bas = m; else haut = m; } const t = (bas + haut) / 2; return { t, m: z(t)[1] };
  }
  function panel(suite) {
    if (window.PANEL) return suite(); const u = document.querySelector('script[src*="demos.js"]').src.replace(/demos\.js.*$/, "panel.js"); let s = document.querySelector("script[data-panel]"); if (!s) { s = document.createElement("script"); s.src = u; s.dataset.panel = ""; document.head.append(s); } s.addEventListener("load", suite);
  }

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
    },

    /* 144 pays, deux groupes, trois modèles emboîtés */
    groupes(fig) {
      const P = window.PAYS, W = 560, H = 370, g = 40, b = 44, x0 = 0.6, x1 = 7.2, y0 = -0.8, y1 = 6, px = x => g + (x - x0) / (x1 - x0) * (W - g - 8), py = y => H - b - (y - y0) / (y1 - y0) * (H - b - 10);
      const svg = cadre(fig, W, H, "Nuage de 144 pays, logarithme du capital par travailleur en abscisse, logarithme de la production par travailleur en ordonnée, avec une ou deux droites");
      for (let k = 1; k <= 7; k++) { el("line", { x1: px(k), x2: px(k), y1: 10, y2: H - b, class: "grille" }, svg); txt(svg, px(k), H - b + 18, String(k), { "text-anchor": "middle" }); }
      for (let k = 0; k <= 6; k += 2) { el("line", { x1: g, x2: W - 8, y1: py(k), y2: py(k), class: "grille" }, svg); txt(svg, g - 6, py(k) + 4, String(k), { "text-anchor": "end" }); }
      txt(svg, W - 8, H - 6, "ln(capital par travailleur)", { "text-anchor": "end" }); txt(svg, g + 6, 22, "ln(production par travailleur)");
      [0, 1].forEach(a => { const G = el("g", { class: "groupe" + a }, svg); P.filter(p => p[2] === a).forEach(p => el("circle", { cx: px(p[0]).toFixed(1), cy: py(p[1]).toFixed(1), r: a ? 4 : 3.2 }, G)); });
      const L = [0, 1].map(a => el("line", { class: "d" + a }, svg));
      const moy = Q => { const n = Q.length, mx = Q.reduce((s, p) => s + p[0], 0) / n, my = Q.reduce((s, p) => s + p[1], 0) / n; let xx = 0, xy = 0, yy = 0; Q.forEach(p => { xx += (p[0] - mx) ** 2; xy += (p[0] - mx) * (p[1] - my); yy += (p[1] - my) ** 2; }); return { mx, my, xx, xy, yy, a: Math.min(...Q.map(p => p[0])), z: Math.max(...Q.map(p => p[0])) }; };
      const T = moy(P), R = [0, 1].map(a => moy(P.filter(p => p[2] === a))), n = P.length;
      const scr = [T.yy - T.xy ** 2 / T.xx, R[0].yy + R[1].yy - (R[0].xy + R[1].xy) ** 2 / (R[0].xx + R[1].xx), R[0].yy - R[0].xy ** 2 / R[0].xx + R[1].yy - R[1].xy ** 2 / R[1].xx];
      const com = (R[0].xy + R[1].xy) / (R[0].xx + R[1].xx), M = [[T.xy / T.xx, T.xy / T.xx], [com, com], [R[0].xy / R[0].xx, R[1].xy / R[1].xx]];
      const d = commandes(fig), B = ["Une seule droite", "Droites parallèles", "Droites libres"].map((nom, m) => bouton(d, nom, () => trace(m))), o = sortie(d);
      function trace(m) {
        B.forEach((q, i) => q.setAttribute("aria-pressed", i === m));
        L.forEach((l, a) => { const c = m ? R[a] : T, f = x => c.my + M[m][a] * (x - c.mx), u = R[a].a, w = R[a].z; Object.entries({ x1: px(u), x2: px(w), y1: py(f(u)), y2: py(f(w)) }).forEach(([k, v]) => l.setAttribute(k, v)); });
        const base = `Somme des carrés des résidus : ${fr(scr[m], 2)}. `;
        if (m === 0) o.textContent = base + `Pente commune : ${fr(M[0][0], 3)}.`;
        else {
          const q = m, nu = n - 2 - q, F = (scr[0] - scr[m]) / q / (scr[m] / nu);
          o.textContent = base + (m === 1 ? `Pente ${fr(com, 3)} ; écart de l'Afrique à capital égal : ${fr(R[1].my - com * R[1].mx - R[0].my + com * R[0].mx, 3)}. ` : `Pentes : ${fr(M[2][1], 3)} en Afrique, ${fr(M[2][0], 3)} ailleurs. `) + `Test contre une seule droite : F = ${fr(F, 2)}, ${pv(queue(F, q, nu))}.`;
        }
      }
      trace(2);
    },

    /* marché : offre q = c p + uo et demande q = 10 - a p + ud ; la pente estimée est la moyenne pondérée (1.6) */
    marche(fig) {
      const W = 560, H = 400, g = 40, b = 48, h0 = 34, A = 10, px = v => g + v / A * (W - g - 14), py = v => H - b - v / A * (H - b - h0);
      const svg = cadre(fig, W, H, "Points d'équilibre d'un marché, avec l'offre moyenne, la demande moyenne et la droite estimée");
      for (let k = 0; k <= A; k += 2) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); el("line", { x1: g, x2: W - 14, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); if (k) txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 14, H - 9, "prix", { "text-anchor": "end" }); txt(svg, g + 6, 20, "quantité");
      const coupe = el("clipPath", { id: "coupe-marche" }, svg); el("rect", { x: g, y: h0, width: W - g - 14, height: H - b - h0 }, coupe);
      const Z = el("g", { "clip-path": "url(#coupe-marche)" }, svg), G = el("g", { class: "points" }, Z), D = el("line", { class: "vrai" }, Z), O = el("line", { class: "reference" }, Z), c = el("line", { class: "droite" }, Z), tD = txt(svg, 0, 0, "demande", { "text-anchor": "end" }), tO = txt(svg, 0, 0, "offre", { "text-anchor": "end" });
      let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u());
      const n = 200, T = Array.from({ length: n }, () => [z(), z()]), C = T.map(() => el("circle", { r: 2.6 }, G)), d = commandes(fig); let sd = 1.5, so = 0.5, a = 1, k = 1;
      curseur(d, "Chocs de demande", 0, 2, 0.1, 1.5, 1, v => { sd = v; trace(); });
      curseur(d, "Chocs d'offre", 0, 2, 0.1, 0.5, 1, v => { so = v; trace(); });
      curseur(d, "Baisse de la demande si le prix monte de 1", 0.2, 2, 0.1, 1, 1, v => { a = v; trace(); });
      const o = sortie(d);
      function trait(l, f) { Object.entries({ x1: px(0), y1: py(f(0)), x2: px(A), y2: py(f(A)) }).forEach(([q, v]) => l.setAttribute(q, v)); }
      function trace() {
        const X = T.map(([e, f]) => 5 + (sd * e - so * f) / (a + k)), Y = T.map(([e, f]) => 5 + (k * sd * e + a * so * f) / (a + k)), mx = X.reduce((s, v) => s + v, 0) / n, my = Y.reduce((s, v) => s + v, 0) / n;
        let xx = 0, xy = 0; X.forEach((v, i) => { xx += (v - mx) ** 2; xy += (v - mx) * (Y[i] - my); C[i].setAttribute("cx", px(v).toFixed(1)); C[i].setAttribute("cy", py(Y[i]).toFixed(1)); });
        const fD = p => 5 - a * (p - 5), fO = p => 5 + k * (p - 5); trait(D, fD); trait(O, fO);
        const xD = Math.min(9.7, 5 + 4.2 / a); tD.setAttribute("x", px(xD) - 14); tD.setAttribute("y", Math.min(H - b - 6, py(fD(xD)) + (a < 0.6 ? 20 : 4))); tO.setAttribute("x", px(9.2) - 14); tO.setAttribute("y", py(fO(9.2)) + 4);
        if (sd + so === 0) { c.setAttribute("display", "none"); o.textContent = "Sans aucun choc, tous les jours se ressemblent : un seul point, et aucune droite à estimer."; return; }
        c.removeAttribute("display"); const m = xy / xx, t = (k * sd * sd - a * so * so) / (sd * sd + so * so); trait(c, p => my + m * (p - mx));
        o.textContent = `Vraie demande : pente ${fr(-a, 1)}. Vraie offre : pente ${fr(k, 1)}. Pente estimée sur 200 jours : ${fr(m, 2)}. Valeur donnée par la formule : ${fr(t, 2)}. ${so === 0 ? "Seule la demande bouge : les points dessinent l'offre." : sd === 0 ? "Seule l'offre bouge : les points dessinent la demande." : "La droite n'est ni l'offre, ni la demande."}`;
      }
      trace();
    },

    /* histoires : 40 trajectoires d'un AR(1) parti de zéro, bande à 95 %, formules (1.6) et (1.7) */
    histoires(fig) {
      const W = 560, H = 330, g = 40, b = 50, h0 = 34, n = 100, A = 25, px = t => g + t / n * (W - g - 16), py = v => H - b - (v + A) / (2 * A) * (H - b - h0), svg = cadre(fig, W, H, "Quarante histoires possibles d'un même processus sur cent dates");
      for (let k = 0; k <= n; k += 25) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": k === n ? "end" : "middle" }); } for (let k = -20; k <= 20; k += 10) { el("line", { x1: g, x2: W - 16, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 16, H - 9, "date", { "text-anchor": "end" }); txt(svg, g + 4, 20, "valeur de la série");
      const cp = el("clipPath", { id: "coupe-histoires" }, svg); el("rect", { x: g, y: h0, width: W - g - 16, height: H - b - h0 }, cp); const Z = el("g", { "clip-path": "url(#coupe-histoires)" }, svg), aire = el("path", { class: "aire" }, Z);
      let h = 20261225; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); };
      const E = Array.from({ length: 40 }, () => Array.from({ length: n }, z)), L = E.map((_, i) => el("path", { class: i ? "histoire" : "droite" }, Z)); Z.appendChild(L[0]); const d = commandes(fig); let f = 1;
      curseur(d, "Part du passé conservée, φ", 0, 1, 0.01, 1, 2, v => { f = v; trace(); }); const o = sortie(d);
      function trace() {
        const s = [0]; for (let t = 1; t <= n; t++) s.push(f * f * s[t - 1] + 1); const S = s.map(Math.sqrt); aire.setAttribute("d", chemin(S.map((v, t) => [px(t), py(1.96 * v)])) + chemin(S.map((v, t) => [px(t), py(-1.96 * v)]).reverse()).replace("M", "L") + "Z");
        E.forEach((e, i) => { let y = 0; const p = [[px(0), py(0)]]; e.forEach((v, t) => { y = f * y + v; p.push([px(t + 1), py(y)]); }); L[i].setAttribute("d", chemin(p)); });
        o.textContent = `Écart-type à la date 10 : ${fr(S[10], 2)} ; à la date 100 : ${fr(S[100], 2)}. ` + (f === 1 ? "Marche au hasard : l'éventail s'ouvre sans fin. Aucune variance ne décrit la série." : S[100] / S[10] > 1.02 ? "L'éventail s'ouvre encore longtemps, puis se stabilise. Sur une courte période, on croirait à une marche au hasard." : f === 0 ? "Bruit blanc : chaque date repart de zéro." : `L'éventail garde la même largeur : la série est stationnaire. Cent dates en valent ${fr(100 * (1 - f) / (1 + f), 0)}.`);
      }
      trace();
    },

    /* nonsens : deux marches au hasard sans lien, test de Student sur les niveaux puis sur les variations, (1.12) */
    nonsens(fig) {
      const W = 560, H = 270, g = 14, n = 100, svg = cadre(fig, W, H, "Deux marches au hasard sans lien, sur cent dates"), px = t => g + t / (n - 1) * (W - 2 * g); el("line", { x1: g, x2: W - g, y1: H - 26, y2: H - 26, class: "axe" }, svg); txt(svg, W - g, H - 8, "date", { "text-anchor": "end" });
      const A = el("path", { class: "droite" }, svg), B = el("path", { class: "courbe" }, svg), d = commandes(fig); let h = 20261226, N = 0, r = 0, q = 0;
      const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); }, cumul = e => { let s = 0; return e.map(v => s += v); };
      const corr = (x, y) => { const m = v => v.reduce((s, a) => s + a, 0) / v.length, a = m(x), c = m(y); let xx = 0, yy = 0, xy = 0; x.forEach((v, i) => { xx += (v - a) ** 2; yy += (y[i] - c) ** 2; xy += (v - a) * (y[i] - c); }); return xy / Math.sqrt(xx * yy); }, T = c => c * Math.sqrt((n - 2) / (1 - c * c));
      bouton(d, "Nouveau tirage", () => tirer(1)); bouton(d, "Cent tirages", () => tirer(100)); const o = sortie(d);
      function tirer(k) {
        let x, y, c, v; for (let i = 0; i < k; i++) { const a = Array.from({ length: n }, z), b = Array.from({ length: n }, z); x = cumul(a); y = cumul(b); c = corr(x, y); v = corr(a, b); N++; r += Math.abs(T(c)) > 1.96; q += Math.abs(T(v)) > 1.96; }
        [[A, x], [B, y]].forEach(([p, s]) => { const lo = Math.min(...s), hi = Math.max(...s); p.setAttribute("d", chemin(s.map((w, t) => [px(t), 14 + (hi - w) / (hi - lo) * (H - 56)]))); });
        o.textContent = `Dernier tirage. Niveaux : corrélation ${fr(c, 2)}, t = ${fr(T(c), 1)}, ${Math.abs(T(c)) > 1.96 ? "lien « significatif », et pourtant faux" : "pas de lien annoncé"}. Variations : t\u00a0=\u00a0${fr(T(v), 1)}. Sur ${fr(N, 0)} tirage${N > 1 ? "s" : ""}, faux liens : ${fr(100 * r / N, 0)}\u00a0% avec les niveaux, ${fr(100 * q / N, 0)}\u00a0% avec les variations.`;
      }
      tirer(1);
    },

    /* signature : ACF et PACF théoriques d'un AR(1) ou d'un MA(1), récurrence (2.6) ; points : estimation sur 200 dates simulées */
    signature(fig) {
      const W = 560, H = 396, g = 44, m = 12, n = 200, B = 1.96 / Math.sqrt(n), px = l => g + (l - 0.35) / m * (W - g - 12), hauts = [104, 280], py = (k, v) => hauts[k] - v * 72, svg = cadre(fig, W, H, "Autocorrélations et autocorrélations partielles, retards 1 à 12"), V = [], O = [];
      hauts.forEach((c, k) => {
        el("rect", { x: g, width: W - g - 12, y: py(k, B), height: 144 * B, class: "zone-hasard" }, svg); el("line", { x1: g, x2: W - 12, y1: c, y2: c, class: "axe" }, svg); for (const v of [-1, 1]) { el("line", { x1: g, x2: W - 12, y1: py(k, v), y2: py(k, v), class: "grille" }, svg); txt(svg, g - 6, py(k, v) + 4, fr(v, 0), { "text-anchor": "end" }); }
        txt(svg, g, c - 82, k ? "Autocorrélations partielles" : "Autocorrélations"); V[k] = []; O[k] = []; for (let l = 1; l <= m; l++) { V[k].push(el("rect", { x: px(l) - 9, width: 18, class: "barre-acf" }, svg)); O[k].push(el("circle", { cx: px(l), r: 3.5, class: "point-est" }, svg)); if (k) txt(svg, px(l), H - 28, fr(l, 0), { "text-anchor": "middle" }); }
      });
      txt(svg, W - 12, H - 9, "retard", { "text-anchor": "end" }); let h = 20261228; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, e = Array.from({ length: n + 50 }, () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); });
      const partielles = r => { let f = [], P = []; r.forEach((x, k) => { let a = x, b = 1; f.forEach((c, j) => { a -= c * r[k - 1 - j]; b -= c * r[j]; }); const p = b > 1e-12 ? a / b : 0; f = f.map((c, j) => c - p * f[k - 1 - j]).concat(p); P.push(p); }); return P; };
      const d = commandes(fig); let type = 0, c = 0.7; const A = [bouton(d, "AR(1)", () => choisir(0)), bouton(d, "MA(1)", () => choisir(1))]; curseur(d, "Coefficient", -0.9, 0.9, 0.05, 0.7, 2, v => { c = v; trace(); }); const o = sortie(d);
      function choisir(k) { type = k; A.forEach((b, i) => b.setAttribute("aria-pressed", i === k)); trace(); }
      function trace() {
        const r = Array.from({ length: m }, (_, i) => type ? (i ? 0 : c / (1 + c * c)) : Math.pow(c, i + 1)), y = []; let p = 0; e.forEach((v, t) => { p = type ? v + c * (t ? e[t - 1] : 0) : c * p + v; if (t >= 50) y.push(p); });
        const M = y.reduce((s, v) => s + v, 0) / n, S = y.reduce((s, v) => s + (v - M) ** 2, 0), q = r.map((_, i) => { let s = 0; for (let t = i + 1; t < n; t++) s += (y[t] - M) * (y[t - i - 1] - M); return s / S; }), T = [[r, q], [partielles(r), partielles(q)]];
        T.forEach(([v, w], k) => v.forEach((x, i) => { V[k][i].setAttribute("y", py(k, Math.max(x, 0))); V[k][i].setAttribute("height", Math.abs(x) * 72); O[k][i].setAttribute("cy", py(k, w[i])); }));
        o.textContent = `Retard 1 : ${fr(r[0], 2)}. Retard 2 : autocorrélation ${fr(r[1], 2)}, partielle ${fr(T[1][0][1], 2)}. ` + (Math.abs(c) < 1e-9 ? "Coefficient nul : un pur hasard, sans aucune mémoire." : type ? "MA(1) : les autocorrélations s'arrêtent net après 1, les partielles s'effacent peu à peu." : "AR(1) : les autocorrélations s'effacent peu à peu, les partielles s'arrêtent net après 1.");
      }
      choisir(0);
    },

    /* barres : corrélogrammes de bruits blancs de 275 dates, bande (2.2), probabilité (2.9) */
    barres(fig) {
      const W = 560, H = 258, g = 44, m = 24, n = 275, B = 1.96 / Math.sqrt(n), px = l => g + (l - 0.4) / m * (W - g - 12), py = v => 118 - v * 380, svg = cadre(fig, W, H, "Corrélogramme d'une série sans mémoire, vingt-quatre retards");
      el("rect", { x: g, width: W - g - 12, y: py(B), height: 760 * B, class: "zone-hasard" }, svg); for (const v of [-0.2, 0, 0.2]) { el("line", { x1: g, x2: W - 12, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 1), { "text-anchor": "end" }); }
      for (const l of [1, 6, 12, 18, 24]) txt(svg, px(l), H - 32, fr(l, 0), { "text-anchor": "middle" }); txt(svg, W - 12, H - 10, "retard", { "text-anchor": "end" }); const V = Array.from({ length: m }, (_, i) => el("rect", { x: px(i + 1) - 6, width: 12 }, svg)), d = commandes(fig); let h = 20261229, N = 0, une = 0, tot = 0;
      const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); };
      bouton(d, "Nouveau tirage", () => tirer(1)); bouton(d, "Cent tirages", () => tirer(100)); const o = sortie(d);
      function tirer(k) {
        let r, s; for (let i = 0; i < k; i++) { const y = Array.from({ length: n }, z), M = y.reduce((a, v) => a + v, 0) / n, S = y.reduce((a, v) => a + (v - M) ** 2, 0); r = V.map((_, j) => { let a = 0; for (let t = j + 1; t < n; t++) a += (y[t] - M) * (y[t - j - 1] - M); return a / S; }); s = r.filter(v => Math.abs(v) > B).length; N++; une += s > 0; tot += s; }
        r.forEach((v, j) => { V[j].setAttribute("y", py(Math.max(v, 0))); V[j].setAttribute("height", Math.abs(v) * 380); V[j].setAttribute("class", Math.abs(v) > B ? "barre-acf alerte" : "barre-acf"); });
        o.textContent = `Dernier tirage : ${s === 0 ? "aucune barre hors de la bande" : s === 1 ? "1 barre hors de la bande" : fr(s, 0) + " barres hors de la bande"}. Sur ${fr(N, 0)} tirage${N > 1 ? "s" : ""} : au moins une barre dans ${fr(100 * une / N, 0)}\u00a0% des cas, ${fr(tot / N, 2)} en moyenne.`;
      }
      tirer(1);
    },

    /* choc : effet d'un choc unité dans un AR(2), poids (3.5), et triangle de stationnarité (3.4) */
    choc(fig) {
      const W = 560, H = 306, svg = cadre(fig, W, H, "À gauche, le triangle de stationnarité ; à droite, l'effet d'un choc pendant vingt dates"), tx = a => 118 + a * 48, ty = b => 150 - b * 84, g = 268, m = 20, px = j => g + 10 + j / m * (W - g - 26), py = v => 150 - v * 58;
      el("path", { d: `M${tx(-2)} ${ty(-1)}L${tx(2)} ${ty(-1)}L${tx(0)} ${ty(1)}Z`, class: "zone-hasard" }, svg); el("line", { x1: tx(-2.1), x2: tx(2.1), y1: ty(0), y2: ty(0), class: "axe" }, svg); el("line", { x1: tx(0), x2: tx(0), y1: ty(-1.1), y2: ty(1.15), class: "axe" }, svg);
      txt(svg, tx(2.1), ty(0) - 8, "φ₁", { "text-anchor": "end" }); txt(svg, tx(0) + 8, ty(1.12) + 4, "φ₂"); txt(svg, tx(0), ty(-1) + 24, "zone stationnaire", { "text-anchor": "middle" }); const P = el("circle", { r: 7, class: "point-est" }, svg);
      const cp = el("clipPath", { id: "coupe-choc" }, svg); el("rect", { x: g, y: 26, width: W - g - 8, height: 248 }, cp); const Z = el("g", { "clip-path": "url(#coupe-choc)" }, svg); for (const v of [-2, -1, 0, 1, 2]) { el("line", { x1: g, x2: W - 10, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } txt(svg, g, 22, "Effet d'un choc de 1"); txt(svg, W - 10, H - 12, "dates plus tard, de 0 à 20", { "text-anchor": "end" });
      const V = Array.from({ length: m + 1 }, (_, j) => el("rect", { x: px(j) - 4, width: 8, class: "barre-acf" }, Z)), d = commandes(fig); let a = 0.92, b = -0.23; curseur(d, "Coefficient φ₁", -2, 2, 0.01, a, 2, v => { a = v; trace(); }); curseur(d, "Coefficient φ₂", -1.1, 1.1, 0.01, b, 2, v => { b = v; trace(); }); const o = sortie(d);
      function trace() {
        const w = [1, a]; while (w.length <= 400) w.push(a * w[w.length - 1] + b * w[w.length - 2]); const e = 1e-9, ok = a + b < 1 - e && b - a < 1 - e && Math.abs(b) < 1 - e; P.setAttribute("cx", tx(a)); P.setAttribute("cy", ty(b));
        V.forEach((r, j) => { const v = Math.max(-9, Math.min(9, w[j])); r.setAttribute("y", py(Math.max(v, 0))); r.setAttribute("height", Math.abs(v) * 58); }); let k = 400; while (k > 0 && Math.abs(w[k]) < 0.1) k--; const onde = a * a + 4 * b < -e;
        o.textContent = ok ? `Stationnaire. Effet après 1 date : ${fr(w[1], 2)} ; après 5 dates : ${fr(w[5], 2)}. ` + (k >= 400 ? "Il faut des centaines de dates pour que l'effet descende sous 10 %." : `L'effet reste sous 10\u00a0% à partir de la date ${k + 1}.`) + (onde ? " Le retour se fait par vagues." : "") : "Hors du triangle : le choc ne s'efface pas. La série n'est pas stationnaire.";
      }
      trace();
    },

    /* attente : prévision du prix du poisson par l'AR(2) estimé sur le logarithme, (3.7) et (3.8) */
    attente(fig) {
      const W = 560, H = 310, g = 44, b = 46, m = 10, F1 = 0.9241939374, F2 = -0.2342685706, S = 0.2697526722, M = Math.log(0.7873188), px = h => g + h / m * (W - g - 16), py = v => H - b - Math.min(v, 4) / 4 * (H - b - 38), svg = cadre(fig, W, H, "Prix prévu du poisson pendant dix jours, avec un intervalle à 95 %");
      for (let v = 0; v <= 4; v++) { el("line", { x1: g, x2: W - 16, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (let h = 0; h <= m; h += 2) txt(svg, px(h), H - b + 18, fr(h, 0), { "text-anchor": h === m ? "end" : "middle" });
      txt(svg, W - 16, H - 9, "jours plus tard", { "text-anchor": "end" }); txt(svg, g, 24, "dollars par livre"); const A = el("path", { class: "aire" }, svg), C = el("path", { class: "courbe" }, svg), P = el("circle", { r: 6, class: "point-est" }, svg), d = commandes(fig); let u = 0.8, v = 1.5, h = 5;
      curseur(d, "Prix d'hier, en dollars", 0.3, 2, 0.05, u, 2, x => { u = x; trace(); }); curseur(d, "Prix d'aujourd'hui, en dollars", 0.3, 2, 0.05, v, 2, x => { v = x; trace(); }); curseur(d, "Jours d'attente", 1, 10, 1, h, 0, x => { h = x; trace(); }); const o = sortie(d);
      function trace() {
        const z = [Math.log(u) - M, Math.log(v) - M], w = [1, F1], s = [0]; while (z.length < m + 2) z.push(F1 * z[z.length - 1] + F2 * z[z.length - 2]); while (w.length < m) w.push(F1 * w[w.length - 1] + F2 * w[w.length - 2]); w.forEach((x, i) => s.push(s[i] + x * x)); const p = (k, q) => Math.exp(M + z[k + 1] + q * 1.96 * S * Math.sqrt(s[k])), K = Array.from({ length: m + 1 }, (_, k) => k);
        A.setAttribute("d", chemin(K.map(k => [px(k), py(p(k, 1))])) + chemin(K.map(k => [px(k), py(p(k, -1))]).reverse()).replace("M", "L") + "Z"); C.setAttribute("d", chemin(K.map(k => [px(k), py(p(k, 0))]))); P.setAttribute("cx", px(h)); P.setAttribute("cy", py(p(h, 0)));
        const e = 100 * (p(h, 0) / v - 1); o.textContent = `Dans ${fr(h, 0)} jour${h > 1 ? "s" : ""} : ${fr(p(h, 0), 2)} dollar${p(h, 0) >= 1.995 ? "s" : ""}, soit ${fr(Math.abs(e), 0)}\u00a0% de ${e < 0 ? "moins" : "plus"} qu'aujourd'hui. Intervalle : ${fr(p(h, -1), 2)} à ${fr(p(h, 1), 2)}. ` + (e < -10 ? "Attendre paraît utile, en moyenne." : e > 10 ? "Mieux vaut acheter aujourd'hui, en moyenne." : "Attendre ne change presque rien, en moyenne.");
      }
      trace();
    },

    /* saison : apprentissage de la saison (4.5) sur les hausses mensuelles des prix à Alger, 100 × variation du logarithme, février 2002 à décembre 2024 */
    saison(fig) {
      const X = [.4120,-.2156,-.5903,-.7230,-.6682,.7476,.4163,.3061,.3150,.6466,-.2934,-.6091,1.9323,-.4359,.4746,.9520,1.7550,.1691,.9809,.1858,.7119,.0553,-.7579,1.0889,-.0734,1.0598,.2269,-.4999,-.4841,.1373,-.2289,1.9603,.3320,-.7733,-.5794,1.4959,.5530,.4615,.3271,-1.3684,-.3136,-.6754,-.3440,-.0907,.4798,-.0723,.7653,.9018,-.3116,.9849,1.0102,-.1925,-.4037,-.7413,.8907,.7435,.9627,-.5973,.5196,-.5196,.5973,.7481,-.4207,-.4570,1.5011,.7210,.4806,1.7263,.5113,-.7016,.5040,-.7778,.8519,1.7633,.0243,-.1538,-.9198,-.7387,2.3850,1.8174,.0079,.3154,.1731,-.1967,1.5085,1.2259,.2373,-2.2966,.3202,1.5397,1.6449,1.1714,.2013,.2455,-.0074,-.7685,.5527,.7642,-.9357,1.3561,.1618,-.5010,1.6408,-.2619,.5304,.8370,-.6850,.0506,.4617,.7244,.1214,.7254,-.0213,.9663,2.1113,-.8212,.8487,.3224,-.4599,2.2853,2.1290,1.4378,.8915,-1.0928,-.2995,.5333,1.1673,.5945,1.9253,-1.3343,.4110,1.1606,-.1498,.5109,-.4110,-.7139,.6952,-.4003,.9356,-.4792,-.0999,-.8025,.8961,.6839,-.2544,.8104,-.5933,.3032,1.7579,.1092,.3572,.6986,1.9787,-.5546,-.1777,.1125,.6432,.7092,-.3335,.4211,.4541,-.6762,1.0878,2.2595,-.4138,-.7239,.7296,.7581,-.2031,1.8466,.9436,.6787,1.3438,-.4802,.4156,.3763,-.6622,1.5170,.1913,1.7945,-.5806,1.1526,.3623,-.3727,.2848,-1.4324,1.7731,1.0816,.5288,-.0355,.2584,.4896,-.5808,.7468,.5765,1.8030,1.0790,-1.9369,.4545,.3199,1.1868,-.4477,-1.0245,.3836,-.4871,.9328,.0147,.9821,-.2810,-.7011,1.0449,1.2158,-.1051,-.6187,.0241,-.1155,-.5844,1.2324,.2819,.9639,.1605,-1.1005,.1144,1.1275,1.6632,-.3900,.1023,.5745,.4195,1.7874,1.5070,-.1114,-.4646,.7094,1.4126,1.9748,1.2386,-.2593,-.6447,1.0778,.5746,1.8822,2.1352,-.5316,.7055,-.5997,1.8364,.8780,.7173,-.1769,.3887,1.0952,1.0833,2.0833,1.9598,-.3172,-.2071,-.3820,2.1543,.6814,-.4961,.5069,-.6159,-.3094,-.5813,1.5896,.2739,.1439,1.3209,.8265,1.0184,.0766,-.0940,-.5973,-.7278], N = ["janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août", "septembre", "octobre", "novembre", "décembre"], W = 560, H = 300, g = 44, svg = cadre(fig, W, H, "Hausse des prix d'un même mois, année par année, et saison apprise"), px = a => g + (a - 2001.4) / 24.4 * (W - g - 12), py = v => 146 - v * 38;
      for (let v = -3; v <= 3; v++) { el("line", { x1: g, x2: W - 12, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const a of [2005, 2010, 2015, 2020, 2025]) txt(svg, px(a), H - 16, String(a), { "text-anchor": "middle" }); txt(svg, g, 20, "hausse du mois, en %");
      const V = Array.from({ length: 23 }, () => el("rect", { width: 9, class: "barre-acf" }, svg)), C = el("path", { class: "droite" }, svg), P = el("circle", { r: 6, class: "point-est" }, svg), d = commandes(fig); let k = 8, l = 0.86; curseur(d, "Mois de l'année, de 1 à 12", 1, 12, 1, k, 0, v => { k = v; trace(); }); curseur(d, "Poids du passé λ", 0, 1, 0.02, l, 2, v => { l = v; trace(); }); const o = sortie(d);
      const serie = m => X.map((v, i) => [2002 + Math.floor((i + 1) / 12), v, (i + 1) % 12 + 1]).filter(t => t[2] === m), apprend = S => { const p = [NaN]; let a = 0, b = 0; S.forEach(t => { a = l * a + t[1]; b = l * b + 1; p.push(a / b); }); return p; };
      function trace() {
        const S = serie(k), p = apprend(S); V.forEach((r, i) => { r.style.display = i < S.length ? "" : "none"; if (i < S.length) { r.setAttribute("x", px(S[i][0]) - 4.5); r.setAttribute("y", py(Math.max(S[i][1], 0))); r.setAttribute("height", Math.abs(S[i][1]) * 38); } }); C.setAttribute("d", chemin(p.slice(1).map((v, i) => [px(S[0][0] + 1 + i), py(v)]))); P.setAttribute("cx", px(2025)); P.setAttribute("cy", py(p[p.length - 1]));
        let s = 0, n = 0; for (let m = 1; m <= 12; m++) { const T = serie(m), q = apprend(T); T.forEach((t, i) => { if (t[0] >= 2010) { s += (t[1] - q[i]) ** 2; n++; } }); }
        o.textContent = `Prévision pour ${N[k - 1]} 2025 : ${fr(p[p.length - 1], 2)}\u00a0%. Erreur typique, tous les mois de 2010 à 2024 : ${fr(Math.sqrt(s / n), 3)}. ` + (l === 0 ? "On recopie l'an dernier." : l === 1 ? "On fait la moyenne de toutes les années." : `La dernière année compte pour ${fr(100 * (1 - l) / (1 - Math.pow(l, S.length)), 0)}\u00a0%.`);
      }
      trace();
    },

    /* ramadan : calendrier musulman arithmétique (4.10), part du Ramadan (4.11) et effet sur la hausse mensuelle, avec le coefficient estimé */
    ramadan(fig) {
      const B = 0.8981549575, M = ["janv.", "févr.", "mars", "avr.", "mai", "juin", "juil.", "août", "sept.", "oct.", "nov.", "déc."], W = 560, H = 270, g = 44, svg = cadre(fig, W, H, "Effet du Ramadan sur la hausse des prix de chaque mois"), px = m => g + (m + 0.5) / 12 * (W - g - 12), py = v => 126 - v * 90;
      for (const v of [-1, -0.5, 0, 0.5, 1]) { el("line", { x1: g, x2: W - 12, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 1), { "text-anchor": "end" }); } M.forEach((m, i) => txt(svg, px(i), i % 2 ? H - 10 : H - 28, m, { "text-anchor": "middle" })); txt(svg, g, 20, "effet sur la hausse du mois, en points de %");
      const V = M.map((_, i) => el("rect", { x: px(i) - 13, width: 26 }, svg)), d = commandes(fig); let a = 2027; curseur(d, "Année", 2002, 2045, 1, a, 0, v => { a = v; trace(); }); const lab = d.querySelector("label span"), o = sortie(d); lab.textContent = "Année : 2027";
      const lune = (h, m) => 1 + Math.floor((59 * (m - 1) + 1) / 2) + 354 * (h - 1) + Math.floor((3 + 11 * h) / 30) + 1948439, jour = (y, m) => Date.UTC(y, m, 1) / 864e5 + 2440588, date = j => new Date((j - 2440588) * 864e5).toLocaleDateString("fr-FR", { day: "numeric", month: "long", year: "numeric", timeZone: "UTC" });
      function trace() {
        lab.textContent = "Année : " + a; const R = [], D = []; for (let m = -1; m < 12; m++) { let r = 0; for (let h = 1420; h < 1475; h++) { const i = lune(h, 9), j = lune(h, 10); r += Math.max(0, Math.min(jour(a, m + 1), j) - Math.max(jour(a, m), i)) / (j - i); } R.push(r); }
        for (let h = 1420; h < 1475; h++) { const i = lune(h, 9), j = lune(h, 10); if (i < jour(a + 1, 0) && j > jour(a, 0)) D.push(`du ${date(i)} au ${date(j - 1)}`); }
        const e = V.map((_, i) => B * (R[i + 1] - R[i])); V.forEach((r, i) => { r.setAttribute("y", py(Math.max(e[i], 0))); r.setAttribute("height", Math.abs(e[i]) * 90); r.setAttribute("class", e[i] < 0 ? "barre-acf" : "barre-acf alerte"); });
        const h = e.indexOf(Math.max(...e)), b = e.indexOf(Math.min(...e)), nom = ["janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août", "septembre", "octobre", "novembre", "décembre"]; o.textContent = `Ramadan calculé, à un jour près : ${D.join(", puis ")}. Plus forte poussée : ${nom[h]}, +${fr(e[h], 2)} point. Plus fort recul : ${nom[b]}, ${fr(e[b], 2)} point.`;
      }
      trace();
    },

    /* puissance : test de Dickey et Fuller avec constante sur 200 séries simulées, seuil à 5 % lu dans les simulations du chapitre 5 */
    puissance(fig) {
      const W = 560, H = 290, g = 40, svg = cadre(fig, W, H, "Une série simulée, et les deux cents valeurs du test"), q = 356, N = 200, C = -2.9; el("line", { x1: g, x2: 330, y1: 252, y2: 252, class: "axe" }, svg); txt(svg, g, 20, "une série parmi 200"); txt(svg, 330, 276, "date", { "text-anchor": "end" }); txt(svg, q, 20, "les 200 valeurs de t");
      const S = el("path", { class: "courbe" }, svg), M = el("line", { x1: g, x2: 330, class: "grille" }, svg), px = t => q + (t + 8) / 10 * (W - q - 8), zone = el("rect", { x: q, y: 34, width: px(C) - q, height: 218, class: "zone-hasard" }, svg); el("line", { x1: px(C), x2: px(C), y1: 34, y2: 252, class: "axe" }, svg); for (const t of [-8, -6, -4, -2, 0, 2]) txt(svg, px(t), 270, fr(t, 0), { "text-anchor": t === 2 ? "end" : "middle" }); el("line", { x1: q, x2: W - 8, y1: 252, y2: 252, class: "axe" }, svg);
      const P = Array.from({ length: 40 }, () => el("rect", { width: (W - q - 8) / 40 - 1, class: "barre-acf" }, svg)), d = commandes(fig); let f = 0.95, n = 100; curseur(d, "Vraie valeur de φ", 0.5, 1, 0.01, f, 2, v => { f = v; trace(); }); curseur(d, "Nombre de dates", 50, 400, 50, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() {
        let h = 20270101, r = 0; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); }, K = Array(40).fill(0);
        for (let k = 0; k < N; k++) {
          const y = [f < 1 ? z() / Math.sqrt(1 - f * f) : z()]; for (let t = 1; t < n; t++) y.push(f * y[t - 1] + z()); const m = n - 1; let a = 0, b = 0; for (let t = 0; t < m; t++) { a += y[t]; b += y[t + 1] - y[t]; } a /= m; b /= m; let aa = 0, ab = 0, bb = 0; for (let t = 0; t < m; t++) { const p = y[t] - a, e = y[t + 1] - y[t] - b; aa += p * p; ab += p * e; bb += e * e; }
          const c = ab / aa, T = c / Math.sqrt((bb - c * ab) / (m - 2) / aa); r += T < C; K[Math.max(0, Math.min(39, Math.floor((T + 8) / 10 * 40)))]++; if (k === 0) { const l = Math.min(...y), H1 = Math.max(...y); S.setAttribute("d", chemin(y.map((v, t) => [g + t / (n - 1) * (330 - g), 244 - (v - l) / (H1 - l) * 206]))); const s = y.reduce((p, v) => p + v, 0) / n, w = 244 - (s - l) / (H1 - l) * 206; M.setAttribute("y1", w); M.setAttribute("y2", w); }
        }
        const top = Math.max(...K); P.forEach((e, i) => { const v = K[i] / top * 210; e.setAttribute("x", q + i * (W - q - 8) / 40); e.setAttribute("y", 252 - v); e.setAttribute("height", v); });
        o.textContent = `Le test rejette la racine unitaire ${r} fois sur 200, soit ${fr(r / 2, 0)}\u00a0%. ` + (f === 1 ? "Il y a pourtant une racine unitaire : ce sont des erreurs, environ 5\u00a0%." : r < 100 ? "La série revient toujours, mais le test le voit moins d'une fois sur deux." : r < 190 ? "Le test voit souvent la force de rappel." : "Le test voit presque toujours la force de rappel.");
      }
      trace();
    },

    /* verdict : tests PP (5.8) et KPSS (5.10) sur les cinq séries du chapitre, sans leurs saisons, selon le nombre de retards */
    verdict(fig) {
      const D = { prix: [462.452,462.903,462.036,461.478,461.161,460.551,461.852,461.619,461.546,461.711,462.9,463.034,462.196,464.168,463.08,463.587,464.945,466.758,467.481,467.813,467.619,468.181,468.778,468.448,469.308,469.274,469.682,469.941,469.847,469.421,470.112,469.234,470.815,470.997,470.766,470.614,471.881,472.473,472.283,472.643,471.68,471.425,471.303,470.31,469.84,470.17,470.639,471.832,472.505,472.233,472.566,473.609,473.822,473.477,473.289,473.53,473.895,474.708,474.652,475.599,474.85,475.487,475.584,475.196,475.144,476.704,477.978,477.81,479.157,479.518,479.359,480.29,479.283,480.175,481.287,481.343,481.595,480.733,480.548,482.284,483.722,483.581,484.438,485.038,484.612,486.161,486.735,487.005,485.113,485.492,487.585,488.581,489.373,489.425,490.212,490.632,489.635,490.227,490.34,489.436,491.198,491.418,491.471,492.462,491.822,492.202,493.581,493.323,493.145,493.646,493.719,493.873,495.004,495.041,496.56,498.023,496.823,497.521,498.386,498.353,500.409,502.578,503.364,504.288,503.601,503.36,504.446,504.965,505.18,506.956,506.163,507.002,507.933,507.823,507.682,507.303,506.995,507.749,507.902,508.188,507.33,507.081,506.82,508.143,508.598,508.383,508.542,507.981,508.69,510.506,511.169,510.877,511.197,513.026,513.013,513.263,513.146,513.829,513.887,513.586,514.412,514.925,514.802,515.241,517.121,516.558,516.376,517.533,518.061,517.898,519.093,520.069,521.153,522.556,522.629,522.395,522.393,521.581,523.639,524.258,525.824,525.283,525.784,526.178,526.211,526.554,525.676,526.8,527.502,527.881,528.387,529.073,529.334,528.793,528.888,529.497,531.705,532.843,531.459,531.265,531.206,532.242,532.337,531.74,531.894,531.446,531.728,531.775,533.162,532.94,532.792,533.188,534.025,533.77,533.693,534.145,533.8,533.255,533.836,534.15,535.519,535.738,535.191,534.657,535.405,536.919,537.07,537.6,537.945,538.405,539.541,541.08,541.374,540.968,542.231,542.994,544.59,545.679,545.961,545.744,546.593,547.207,548.438,550.605,550.479,551.243,551.197,552.384,552.883,553.451,553.816,554.632,555.498,556.621,558.053,560.045,560.133,559.984,560.156,561.661,561.963,561.317,562.366,562.178,561.639,561.097,562.036,562.342,562.891,564.27,565.65,566.02,565.717,565.473,565.418,565.118], hausse: [.436,-.881,-.572,-.33,-.621,1.29,-.242,-.082,.157,1.182,.128,-.721,1.956,-1.102,.493,1.345,1.802,.712,.322,-.202,.554,.59,-.336,.977,-.049,.394,.245,-.107,-.437,.68,-.888,1.572,.174,-.238,-.158,1.384,.577,-.204,.346,-.976,-.267,-.133,-1.003,-.479,.322,.463,1.187,.79,-.288,.319,1.029,.2,-.357,-.199,.232,.356,.805,-.062,.941,-.631,.621,.082,-.402,-.064,1.548,1.264,-.178,1.338,.354,-.167,.926,-.889,.876,1.097,.043,.239,-.873,-.196,1.726,1.429,-.15,.85,.595,-.308,1.533,.56,.256,-1.904,.367,2.082,.986,.783,.044,.78,.414,-.88,.577,.098,-.917,1.749,.209,.042,.982,-.65,.373,1.372,-.263,-.061,.486,.059,.14,1.118,.026,1.509,1.453,-1.209,.691,.857,-.038,2.174,2.153,.772,.91,-.7,-.253,1.076,.509,.207,1.768,-.799,.833,1.049,-.126,-.155,-.392,-.321,.742,.142,.277,-.867,-.258,-.268,1.318,.572,-.23,.145,-.575,.696,1.805,.652,-.302,.311,1.821,-.02,.244,.001,.667,.043,-.315,.814,.501,-.133,.429,1.872,-.571,-.189,1.151,.647,-.179,1.181,.962,1.072,1.391,.063,-.243,-.012,-.82,2.052,.613,1.683,-.557,.487,.381,.02,.332,-.89,1.114,.694,.371,.499,.68,.378,-.557,.081,.595,2.196,1.126,-1.394,-.204,-.068,1.029,.087,-.603,.272,-.463,.267,.033,1.375,-.234,-.158,.386,.828,-.263,-.084,.446,-.227,-.56,.567,.3,1.357,.207,-.558,-.544,.74,1.506,.145,.524,.463,.444,1.122,1.526,.281,-.418,1.252,.754,1.587,1.081,.276,-.223,.966,.599,1.216,2.154,-.139,.752,-.057,1.178,.49,.56,.358,.81,.984,1.107,1.417,1.978,.076,-.16,.161,1.496,.294,-.654,1.042,-.194,-.421,-.557,.924,.292,.537,1.368,1.369,.36,-.311,-.252,-.062,-.306], monnaie: [785.3,787.127,787.704,790.285,791.857,793.085,794.476,796.406,798.636,799.836,800.362,797.866,800.207,804.972,803.957,800.989,802.532,805.736,805.725,807.525,809.832,809.611,810.43,812.37,814.314,815.348,814.537,816.25,817.097,819.132,819.758,821.554,822.321,823.377,824.518,823.199,826.859,829.952,827.763,829.913,830.602,829.292,832.634,832.733,833.954,835.116,834.099,833.836,835.026,838.36,836.348,838.236,839.13,839.4,840.989,841.149,841.432,845.874,848.587,850.952,853.018,851.709,852.268,855.025,856.986,859.855,859.597,861.969,863.388,864.867,868.102,870.429,872.281,874.033,874.248,877.12,878.39,879.848,879.639,878.843,880.071,881.844,883.712,885.302,883.547,882.499,883.248,884.973,883.693,883.936,883.124,884.565,885.508,886.121,885.953,888.376,889.51,890.678,892.403,892.833,894.078,895.916,896.334,897.357,899.596,901.179,901.105,902.736,904.205,904.99,907.82,910.174,911.715,910.995,913.327,916.24,916.095,917.619,919.467,920.89,922.151,923.657,926.041,925.447,925.808,927.442,928.487,928.131,930.112,931.795,931.707,931.27,932.246,932.797,933.496,932.826,932.735,933.248,935.016,936.056,937.301,937.767,938.207,939.344,940.772,941.363,943.787,944.171,945.315,946.51,948.651,949.55,950.219,951.449,952.543,952.985,952.876,950.458,951.278,951.807,952.143,952.623,953.02,952.848,953.279,953.179,953.075,953.115,955.554,954.36,954.602,955.504,955.534,954.208,953.82,955.131,955.336,954.964,954.791,953.927,955.054,955.303,956.764,955.789,955.823,957.875,958.961,959.524,958.75,959.5,961.479,961.978,964.652,966.001,965.66,966.637,966.971,968.34,969.441,969.498,969.076,969.675,972.992,972.504,974.354,974.317,975.852,976.229,975.664,974.07,973.714,971.853,971.834,971.448,970.743,971.719,971.966,972.857,974.524,975.919,976.001,976.248,975.768,975.718,976.009,976.103,976.734,978.471,977.789,978.941,980.163,981.227,983.181,983.647,985.556,986.03,987.225,988.615,989.562,991.183,990.875,991.985,993.401,994.556,995.363,997.768,998.98,999.865,1000.72,1000.809,1001.153,1004.737,1005.422,1005.986,1008.851,1007.074,1007.684,1008.777,1008.478,1010.716,1010.156,1010.125,1009.761,1010.518,1011.815,1010.925,1012.73,1013.284,1016.794,1015.968,1017.25,1018.313,1019.55,1018.35,1018.966,1019.166], croissance: [1.873,.621,2.622,1.61,1.264,1.424,1.96,2.258,1.226,.549,-2.475,1.975,4.811,-.971,-2.927,1.581,3.24,.022,1.831,2.336,-.196,.842,1.961,1.577,1.081,-.768,1.754,.886,2.07,.66,1.826,.795,1.082,1.163,-1.299,3.295,3.139,-2.146,2.191,.727,-1.275,3.376,.129,1.249,1.188,-.995,-.242,.825,3.38,-1.969,1.93,.932,.306,1.622,.191,.311,4.467,2.737,2.385,1.7,-1.263,.602,2.798,1.999,2.905,-.224,2.402,1.447,1.505,3.258,2.347,1.487,1.798,.259,2.913,1.308,1.494,-.176,-.765,1.256,1.799,1.891,1.611,-2.122,-1.001,.792,1.766,-1.241,.278,-.779,1.472,.971,.639,-.145,2.443,.768,1.214,1.768,.472,1.283,1.874,.451,1.053,2.267,1.609,-.051,1.651,1.104,.831,2.873,2.396,1.579,-.684,2.365,2.943,-.117,1.549,1.871,1.444,.895,1.553,2.428,-.553,.399,1.67,1.079,-.326,2.009,1.709,-.065,-.417,.611,.597,.743,-.63,-.052,.549,1.8,1.071,1.273,.492,.463,1.158,1.062,.637,2.468,.425,1.182,1.231,2.174,.93,.697,1.256,1.117,.463,-.475,-2.372,.863,.571,.374,.516,.43,-.141,.459,-.075,-.081,.06,2.073,-1.147,.286,.943,.068,-1.29,-.354,1.341,.233,-.347,-.15,-.843,.761,.295,1.505,-.934,.072,2.088,1.119,.594,-.746,.775,2.002,.519,2.308,1.396,-.298,1.017,.373,1.405,1.134,.088,-.394,.625,3.34,-.468,1.484,.01,1.578,.418,-.527,-1.558,-.323,-1.83,.009,-.361,-.682,.996,-.118,.937,1.711,1.436,.12,.283,-.447,-.019,.318,.12,.654,1.757,-1.048,1.199,1.265,1.106,1.992,.501,1.943,.504,1.223,1.416,.97,1.641,-.674,1.156,1.46,1.196,.845,2.441,1.246,.916,.883,.114,.368,3.604,.319,.61,2.909,-1.737,.649,1.129,-.266,2.268,-.532,-.005,-.341,.778,.931,-.844,1.849,.594,3.548,-.789,1.315,1.093,1.265,-1.174,.639,.22], poisson: [-.356,.005,.332,.574,-.19,-.117,-.233,-.076,-.357,.4,.456,.382,.275,.21,-.072,-.169,.242,.156,.113,.085,.223,-.06,-.474,-.757,-.738,-.722,-.549,-.618,-.536,-.432,-.968,-.356,.389,.353,.328,.475,.219,-.022,-.569,-.847,-1.237,-.881,-.797,-.644,-.806,-.224,.191,.238,.113,.057,-.26,-.245,-.512,-.826,-.479,-.235,-.312,-.373,-.469,-.583,-.043,.111,-.516,-.081,-.291,-.445,-.489,-.207,.164,.17,-.213,-.448,-.6,-.391,-.435,-.62,-.367,-.401,-.328,-.377,-.277,-.316,-.24,-.289,-.115,-.152,-.52,-.46,-.563,-.795,-.896,-1.163,-.845,-.097,.214,.223,.546] }, K = { prix: ["Prix, niveau", 2], hausse: ["Prix, hausse", 1], monnaie: ["Monnaie, niveau", 2], croissance: ["Monnaie, croissance", 1], poisson: ["Poisson", 1] }, seuil = { 276: [-2.88, -3.46, 0.44, 0.14], 97: [-2.92, -3.47, 0.44, 0.14] };
      const W = 560, H = 230, g = 14, svg = cadre(fig, W, H, "Série choisie, en 100 fois le logarithme, sans ses saisons"), S = el("path", { class: "courbe" }, svg), C = el("path", { class: "droite" }, svg), d = commandes(fig); el("line", { x1: g, x2: W - g, y1: H - 26, y2: H - 26, class: "axe" }, svg); txt(svg, W - g, H - 8, "date", { "text-anchor": "end" }); let nom = "prix", L = 5;
      const A = Object.keys(K).map(k => bouton(d, K[k][0], () => { nom = k; trace(); })); curseur(d, "Retards L", 0, 24, 1, L, 0, v => { L = v; trace(); }); const o = sortie(d), so = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
      const base = (n, k) => { const t = Array.from({ length: n }, (_, i) => i - (n - 1) / 2), s = Math.sqrt(so(t, t)); return [Array(n).fill(1 / Math.sqrt(n)), t.map(v => v / s)].slice(0, k); }, reste = (y, Q) => Q.reduce((e, q) => { const c = so(q, y); return e.map((v, i) => v - c * q[i]); }, y);
      const longue = e => { let s = so(e, e); for (let l = 1; l <= L; l++) { let c = 0; for (let t = l; t < e.length; t++) c += e[t] * e[t - l]; s += 2 * (1 - l / (L + 1)) * c; } return s / e.length; };
      function trace() {
        const y = D[nom], k = K[nom][1], n = y.length, c = seuil[n === 97 ? 97 : 276]; A.forEach((b, i) => b.setAttribute("aria-pressed", Object.keys(K)[i] === nom)); const lo = Math.min(...y), hi = Math.max(...y), px = t => g + t / (n - 1) * (W - 2 * g), py = v => 14 + (hi - v) / (hi - lo) * (H - 56); S.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)])));
        const e = reste(y, base(n, k)); C.setAttribute("d", chemin([0, n - 1].map(t => [px(t), py(y[t] - e[t])]))); let s = 0, q = 0; e.forEach(v => { s += v; q += s * s; }); const kp = q / n / n / longue(e);
        const m = n - 1, Q = base(m, k), a = reste(y.slice(0, m), Q), b = reste(y.slice(1).map((v, i) => v - y[i]), Q), aa = so(a, a), r = so(a, b) / aa, u = b.map((v, i) => v - r * a[i]), g0 = so(u, u) / m, s2 = so(u, u) / (m - 1 - k), l = longue(u), se = Math.sqrt(s2 / aa), Z = Math.sqrt(g0 / l) * r / se - (l - g0) * m * se / (2 * Math.sqrt(l * s2)), R1 = Z < c[k - 1], R2 = kp > c[k + 1];
        o.textContent = `PP : ${fr(Z, 2)} (seuil ${fr(c[k - 1], 2)}), ${R1 ? "rejette la racine unitaire" : "ne rejette pas"}. KPSS : ${fr(kp, 2)} (seuil ${fr(c[k + 1], 2)}), ${R2 ? "rejette la stationnarité" : "ne rejette pas"}. Verdict : ${R1 ? R2 ? "désaccord, chercher une rupture." : "stationnaire." : R2 ? "racine unitaire." : "on ne peut pas conclure."}`;
      }
      trace();
    },

    /* rupture : statistique de Chow (6.3) à chaque date, sur la hausse mensuelle sans saisons ; seuil 8,36 lu dans les simulations du chapitre 6 */
    rupture(fig) {
      const D = { monnaie: [1.873,.621,2.622,1.61,1.264,1.424,1.96,2.258,1.226,.549,-2.475,1.975,4.811,-.971,-2.927,1.581,3.24,.022,1.831,2.336,-.196,.842,1.961,1.577,1.081,-.768,1.754,.886,2.07,.66,1.826,.795,1.082,1.163,-1.299,3.295,3.139,-2.146,2.191,.727,-1.275,3.376,.129,1.249,1.188,-.995,-.242,.825,3.38,-1.969,1.93,.932,.306,1.622,.191,.311,4.467,2.737,2.385,1.7,-1.263,.602,2.798,1.999,2.905,-.224,2.402,1.447,1.505,3.258,2.347,1.487,1.798,.259,2.913,1.308,1.494,-.176,-.765,1.256,1.799,1.891,1.611,-2.122,-1.001,.792,1.766,-1.241,.278,-.779,1.472,.971,.639,-.145,2.443,.768,1.214,1.768,.472,1.283,1.874,.451,1.053,2.267,1.609,-.051,1.651,1.104,.831,2.873,2.396,1.579,-.684,2.365,2.943,-.117,1.549,1.871,1.444,.895,1.553,2.428,-.553,.399,1.67,1.079,-.326,2.009,1.709,-.065,-.417,.611,.597,.743,-.63,-.052,.549,1.8,1.071,1.273,.492,.463,1.158,1.062,.637,2.468,.425,1.182,1.231,2.174,.93,.697,1.256,1.117,.463,-.475,-2.372,.863,.571,.374,.516,.43,-.141,.459,-.075,-.081,.06,2.073,-1.147,.286,.943,.068,-1.29,-.354,1.341,.233,-.347,-.15,-.843,.761,.295,1.505,-.934,.072,2.088,1.119,.594,-.746,.775,2.002,.519,2.308,1.396,-.298,1.017,.373,1.405,1.134,.088,-.394,.625,3.34,-.468,1.484,.01,1.578,.418,-.527,-1.558,-.323,-1.83,.009,-.361,-.682,.996,-.118,.937,1.711,1.436,.12,.283,-.447,-.019,.318,.12,.654,1.757,-1.048,1.199,1.265,1.106,1.992,.501,1.943,.504,1.223,1.416,.97,1.641,-.674,1.156,1.46,1.196,.845,2.441,1.246,.916,.883,.114,.368,3.604,.319,.61,2.909,-1.737,.649,1.129,-.266,2.268,-.532,-.005,-.341,.778,.931,-.844,1.849,.594,3.548,-.789,1.315,1.093,1.265,-1.174,.639,.22], prix: [.436,-.881,-.572,-.33,-.621,1.29,-.242,-.082,.157,1.182,.128,-.721,1.956,-1.102,.493,1.345,1.802,.712,.322,-.202,.554,.59,-.336,.977,-.049,.394,.245,-.107,-.437,.68,-.888,1.572,.174,-.238,-.158,1.384,.577,-.204,.346,-.976,-.267,-.133,-1.003,-.479,.322,.463,1.187,.79,-.288,.319,1.029,.2,-.357,-.199,.232,.356,.805,-.062,.941,-.631,.621,.082,-.402,-.064,1.548,1.264,-.178,1.338,.354,-.167,.926,-.889,.876,1.097,.043,.239,-.873,-.196,1.726,1.429,-.15,.85,.595,-.308,1.533,.56,.256,-1.904,.367,2.082,.986,.783,.044,.78,.414,-.88,.577,.098,-.917,1.749,.209,.042,.982,-.65,.373,1.372,-.263,-.061,.486,.059,.14,1.118,.026,1.509,1.453,-1.209,.691,.857,-.038,2.174,2.153,.772,.91,-.7,-.253,1.076,.509,.207,1.768,-.799,.833,1.049,-.126,-.155,-.392,-.321,.742,.142,.277,-.867,-.258,-.268,1.318,.572,-.23,.145,-.575,.696,1.805,.652,-.302,.311,1.821,-.02,.244,.001,.667,.043,-.315,.814,.501,-.133,.429,1.872,-.571,-.189,1.151,.647,-.179,1.181,.962,1.072,1.391,.063,-.243,-.012,-.82,2.052,.613,1.683,-.557,.487,.381,.02,.332,-.89,1.114,.694,.371,.499,.68,.378,-.557,.081,.595,2.196,1.126,-1.394,-.204,-.068,1.029,.087,-.603,.272,-.463,.267,.033,1.375,-.234,-.158,.386,.828,-.263,-.084,.446,-.227,-.56,.567,.3,1.357,.207,-.558,-.544,.74,1.506,.145,.524,.463,.444,1.122,1.526,.281,-.418,1.252,.754,1.587,1.081,.276,-.223,.966,.599,1.216,2.154,-.139,.752,-.057,1.178,.49,.56,.358,.81,.984,1.107,1.417,1.978,.076,-.16,.161,1.496,.294,-.654,1.042,-.194,-.421,-.557,.924,.292,.537,1.368,1.369,.36,-.311,-.252,-.062,-.306] }, W = 560, H = 380, g = 44, n = 275, h = 41, C = 8.36, svg = cadre(fig, W, H, "Hausse mensuelle et ses deux moyennes ; en dessous, la statistique F à chaque date"), px = t => g + t / (n - 1) * (W - g - 14), fy = f => 352 - f / 16 * 122, M = ["janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août", "septembre", "octobre", "novembre", "décembre"], mois = k => `${M[(k + 1) % 12]} ${2002 + Math.floor((k + 1) / 12)}`;
      txt(svg, g, 25, "hausse du mois, en %"); txt(svg, g, 222, "statistique F"); for (let a = 2004; a <= 2024; a += 4) txt(svg, px((a - 2002) * 12 - 1), 370, String(a), { "text-anchor": "middle" }); for (const f of [0, 5, 10, 15]) { el("line", { x1: g, x2: W - 14, y1: fy(f), y2: fy(f), class: f ? "grille" : "axe" }, svg); txt(svg, g - 6, fy(f) + 4, fr(f, 0), { "text-anchor": "end" }); }
      const Y = el("path", { class: "courbe" }, svg), A = el("line", { class: "droite" }, svg), B = el("line", { class: "droite" }, svg), F = el("path", { class: "courbe" }, svg), R = el("line", { y1: 30, y2: 352, class: "axe" }, svg), Q = el("circle", { r: 5, class: "point-est" }, svg); el("line", { x1: g, x2: W - 14, y1: fy(C), y2: fy(C), class: "axe", "stroke-dasharray": "5 4" }, svg); txt(svg, W - 14, fy(C) - 5, "seuil, date cherchée", { "text-anchor": "end" });
      const d = commandes(fig), boutons = [["monnaie", "Monnaie M2"], ["prix", "Prix à Alger"]].map(([c, t]) => [c, bouton(d, t, () => { nom = c; serie(); trace(); })]); let nom = "monnaie", k = 60, z = []; const regle = curseur(d, "Mois où l'on coupe", h, n - h, 1, k, 0, v => { k = v; trace(); }), lab = d.querySelector("label span"); bouton(d, "Meilleure date", () => { k = h + z.indexOf(Math.max(...z)); regle(k); trace(); }); const o = sortie(d);
      const moy = (y, a, b) => { let s = 0; for (let i = a; i < b; i++) s += y[i]; return s / (b - a); }; let py;
      function serie() {
        const y = D[nom], lo = Math.min(...y), hi = Math.max(...y), T = moy(y, 0, n), S0 = y.reduce((s, v) => s + (v - T) ** 2, 0); py = v => 36 + (hi - v) / (hi - lo) * 158; Y.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)]))); z = [];
        for (let j = h; j <= n - h; j++) { const G = j * (n - j) / n * (moy(y, 0, j) - moy(y, j, n)) ** 2; z.push(G / ((S0 - G) / (n - 2))); } F.setAttribute("d", chemin(z.map((f, i) => [px(h + i), fy(f)]))); boutons.forEach(([c, b]) => b.setAttribute("aria-pressed", c === nom));
      }
      function trace() {
        const y = D[nom], a = moy(y, 0, k), b = moy(y, k, n), f = z[k - h], best = Math.max(...z) === f, x = px(k - 0.5), pose = (l, p, q, v) => { l.setAttribute("x1", p); l.setAttribute("x2", q); l.setAttribute("y1", py(v)); l.setAttribute("y2", py(v)); }; pose(A, px(0), x, a); pose(B, x, px(n - 1), b); R.setAttribute("x1", x); R.setAttribute("x2", x); Q.setAttribute("cx", px(k)); Q.setAttribute("cy", fy(f));
        lab.textContent = "Nouveau régime à partir de : " + mois(k); o.textContent = `Avant : ${fr(a, 2)}\u00a0% par mois. Après : ${fr(b, 2)}\u00a0%. F = ${fr(f, 2)}. ` + (best ? "C'est la meilleure date. " : "") + (f > C ? "Même après avoir cherché la date, on rejette l'absence de rupture." : f > 3.84 ? "On rejetterait seulement si cette date avait été fixée d'avance." : "On ne rejette pas l'absence de rupture.");
      }
      serie(); trace();
    },

    /* saut : AR(1) de coefficient 0,5, 200 dates, plus un saut ; test ADF avec constante sur 200 séries, seuil à 5 % ; formule (6.8) */
    saut(fig) {
      const W = 560, H = 250, g = 14, n = 200, N = 200, f0 = 0.5, svg = cadre(fig, W, H, "Une série stationnaire avec un saut, et ses deux moyennes"), Y = el("path", { class: "courbe" }, svg), A = el("line", { class: "droite" }, svg), B = el("line", { class: "droite" }, svg), px = t => g + t / (n - 1) * (W - 2 * g), d = commandes(fig); let s = 4, q = 50; el("line", { x1: g, x2: W - g, y1: 224, y2: 224, class: "axe" }, svg); txt(svg, g, 20, "une série parmi 200"); txt(svg, W - g, 241, "date", { "text-anchor": "end" });
      let h = 20270102; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); }, U = Array.from({ length: N }, () => { const y = [z() / Math.sqrt(1 - f0 * f0)]; for (let t = 1; t < n; t++) y.push(f0 * y[t - 1] + z()); return y; });
      curseur(d, "Taille du saut", 0, 10, 0.5, s, 1, v => { s = v; trace(); }); curseur(d, "Place du saut, en % de la période", 5, 95, 5, q, 0, v => { q = v; trace(); }); const o = sortie(d);
      function trace() {
        const k = n * q / 100; let r = 0, R = 0;
        U.forEach((e, i) => {
          const y = e.map((v, t) => v + (t >= k ? s : 0)), T = y.reduce((p, v) => p + v, 0) / n; let c0 = 0, c1 = 0; for (let t = 0; t < n; t++) { c0 += (y[t] - T) ** 2; if (t) c1 += (y[t] - T) * (y[t - 1] - T); } R += c1 / c0;
          const m = n - 1; let a = 0, b = (y[n - 1] - y[0]) / m; for (let t = 0; t < m; t++) a += y[t]; a /= m; let aa = 0, ab = 0, bb = 0; for (let t = 0; t < m; t++) { const p = y[t] - a, w = y[t + 1] - y[t] - b; aa += p * p; ab += p * w; bb += w * w; } const c = ab / aa; r += c / Math.sqrt((bb - c * ab) / (m - 2) / aa) < -2.88;
          if (!i) { const lo = -4, hi = 14, py = v => 30 + (hi - v) / (hi - lo) * 190; Y.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)]))); [[A, 0, k], [B, k, n]].forEach(([l, p, w]) => { const v = y.slice(p, w).reduce((x, v) => x + v, 0) / (w - p); l.setAttribute("x1", px(p)); l.setAttribute("x2", px(w - 1)); l.setAttribute("y1", py(v)); l.setAttribute("y2", py(v)); }); }
        });
        const v = q / 100 * (1 - q / 100) * s * s, G = 1 / (1 - f0 * f0); o.textContent = `Le test ADF reconnaît une série stationnaire ${r} fois sur 200, soit ${fr(r / 2, 0)}\u00a0%. Autocorrélation moyenne : ${fr(R / N, 2)} ; formule : ${fr((f0 * G + v) / (G + v), 2)} ; sans saut : 0,50. ` + (r > 190 ? "Le saut ne trompe pas le test." : r > 20 ? "Le saut commence à tromper le test." : "Le test croit presque toujours à une racine unitaire.");
      }
      trace();
    },

    /* onde : une onde de période P ajustée à la hausse mensuelle, et le périodogramme (7.2) à toutes les périodes */
    onde(fig) {
      const D = SPECTRE, W = 560, H = 380, g = 44, n = 275, svg = cadre(fig, W, H, "Hausse mensuelle, onde ajustée, et périodogramme"), px = t => g + t / 71 * (W - g - 14), pf = P => g + 12 / P / 6 * (W - g - 14), py = v => 112 - v * 24, fy = v => 352 - v / 12 * 126; for (const v of [0, 4, 8, 12]) { el("line", { x1: g, x2: W - 14, y1: fy(v), y2: fy(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, fy(v) + 4, fr(v, 0), { "text-anchor": "end" }); }
      txt(svg, g, 25, "six dernières années, écarts à la moyenne"); txt(svg, g, 214, "part de la variance, en %"); el("line", { x1: g, x2: W - 14, y1: py(0), y2: py(0), class: "axe" }, svg); [12, 6, 4, 3, 2.4, 2].forEach(P => txt(svg, pf(P), 370, fr(P, P % 1 ? 1 : 0), { "text-anchor": "middle" }));
      const Y = el("path", { class: "courbe" }, svg), O = el("path", { class: "droite" }, svg), F = el("path", { class: "courbe" }, svg), R = el("line", { y1: 222, y2: 352, class: "axe" }, svg), Q = el("circle", { r: 5, class: "point-est" }, svg), d = commandes(fig); let nom = "prix", P = 12, e, T;
      const A = [["prix", "Prix à Alger"], ["monnaie", "Monnaie M2"]].map(([c, t]) => [c, bouton(d, t, () => { nom = c; serie(); trace(); })]), regle = curseur(d, "Période de l'onde, en mois", 2, 14, 0.01, P, 2, v => { P = v; trace(); }); [["6 mois", 6], ["5,82 mois", 5.82]].forEach(([t, v]) => bouton(d, t, () => { P = v; regle(v); trace(); })); const o = sortie(d);
      const coef = P => { const w = 2 * Math.PI / P; let a = 0, b = 0; for (let t = 0; t < n; t++) { a += e[t] * Math.cos(w * t); b += e[t] * Math.sin(w * t); } return [a, b, 2 * (a * a + b * b) / n / T * 100]; };
      function serie() { const y = D[nom], m = y.reduce((s, v) => s + v, 0) / n; e = y.map(v => v - m); T = e.reduce((s, v) => s + v * v, 0); Y.setAttribute("d", chemin(e.slice(-72).map((v, t) => [px(t), py(v)]))); const L = []; for (let c = 0.85; c <= 6; c += 0.01) L.push([pf(12 / c), fy(coef(12 / c)[2])]); F.setAttribute("d", chemin(L)); A.forEach(([c, b]) => b.setAttribute("aria-pressed", c === nom)); }
      function trace() {
        const [a, b, s] = coef(P), w = 2 * Math.PI / P; O.setAttribute("d", chemin(Array.from({ length: 285 }, (_, i) => { const t = i / 4; return [px(t), py(2 / n * (a * Math.cos(w * (t + n - 72)) + b * Math.sin(w * (t + n - 72))))]; }))); const x = pf(P); R.setAttribute("x1", x); R.setAttribute("x2", x); Q.setAttribute("cx", x); Q.setAttribute("cy", fy(s));
        o.textContent = `Cette onde fait ${fr(n / P, 1)} tours en ${n} mois. Hauteur : ${fr(2 / n * Math.hypot(a, b), 2)} point. Part de la variance : ${fr(s, 1)}\u00a0%. ` + (s > 5 ? "C'est beaucoup pour une seule onde." : s < 1 ? "Cette onde est presque absente." : "C'est une part modeste.");
      }
      serie(); trace();
    },

    /* annee : test (7.9) d'une seconde année de q mois, harmoniques 2 à 5, une fois les mois du calendrier retirés ; seuil 3,46 lu dans les simulations du chapitre 7 */
    annee(fig) {
      const D = SPECTRE, W = 560, H = 280, g = 40, n = 275, C = 3.46, svg = cadre(fig, W, H, "Statistique F selon la longueur supposée de l'année"), px = q => g + (q - 10.6) / 2.8 * (W - g - 14), py = f => 226 - f / 10 * 188; el("rect", { x: px(11.8), y: 38, width: px(12.2) - px(11.8), height: 188, class: "zone-hasard" }, svg); for (const f of [0, 2, 4, 6, 8, 10]) { el("line", { x1: g, x2: W - 14, y1: py(f), y2: py(f), class: f ? "grille" : "axe" }, svg); txt(svg, g - 6, py(f) + 4, fr(f, 0), { "text-anchor": "end" }); }
      for (const q of [11, 11.5, 12, 12.5, 13]) txt(svg, px(q), 246, fr(q, q % 1 ? 1 : 0), { "text-anchor": "middle" }); txt(svg, W - 14, 271, "longueur de l'année, en mois", { "text-anchor": "end" }); txt(svg, g, 25, "statistique F"); el("line", { x1: g, x2: W - 14, y1: py(C), y2: py(C), class: "axe" }, svg); txt(svg, W - 14, py(C) - 6, "seuil à 5 %", { "text-anchor": "end" });
      const F1 = el("path", { class: "courbe" }, svg), F2 = el("path", { class: "courbe" }, svg), R = el("line", { y1: 38, y2: 226, class: "axe" }, svg), Q = el("circle", { r: 5, class: "point-est" }, svg), so = (a, b) => { let s = 0; for (let i = 0; i < n; i++) s += a[i] * b[i]; return s; };
      const hors = v => { const m = Array(12).fill(0), k = Array(12).fill(0); v.forEach((x, t) => { m[(t + 1) % 12] += x; k[(t + 1) % 12]++; }); return v.map((x, t) => x - m[(t + 1) % 12] / k[(t + 1) % 12]); }, bases = {};
      const orth = q => bases[q] = bases[q] || (() => { const B = []; for (let j = 2; j <= 5; j++) for (const f of [Math.cos, Math.sin]) { let v = hors(Array.from({ length: n }, (_, t) => f(2 * Math.PI * j * t / q))); for (let r = 0; r < 2; r++) for (const b of B) { const c = so(v, b); v = v.map((x, i) => x - c * b[i]); } const s = Math.sqrt(so(v, v)); B.push(v.map(x => x / s)); } return B; })();
      let nom = "prix", q = 11, e; const f = q => { const G = orth(q).reduce((s, b) => s + so(b, e) ** 2, 0); return G / 8 / ((so(e, e) - G) / (n - 20)); }, L1 = Array.from({ length: 61 }, (_, i) => (1060 + 2 * i) / 100), L2 = L1.map(v => Math.round((v + 1.6) * 100) / 100), d = commandes(fig), A = [["prix", "Prix à Alger"], ["monnaie", "Monnaie M2"]].map(([c, t]) => [c, bouton(d, t, () => { nom = c; serie(); trace(); })]), regle = curseur(d, "Longueur de l'année, en mois", 10.6, 13.4, 0.02, q, 2, v => { q = Math.round(v * 100) / 100; trace(); });
      bouton(d, "Meilleure longueur", () => { q = [...L1, ...L2].reduce((a, b) => f(b) > f(a) ? b : a); regle(q); trace(); }); const o = sortie(d);
      function serie() { e = hors(D[nom]); [[F1, L1], [F2, L2]].forEach(([p, L]) => p.setAttribute("d", chemin(L.map(v => [px(v), py(f(v))])))); A.forEach(([c, b]) => b.setAttribute("aria-pressed", c === nom)); }
      function trace() {
        const x = px(q), hz = q > 11.801 && q < 12.199; R.setAttribute("x1", x); R.setAttribute("x2", x); Q.setAttribute("visibility", hz ? "hidden" : "visible"); if (hz) { o.textContent = `Une année de ${fr(q, 2)} mois se confond avec les mois du calendrier : on ne peut pas la tester.`; return; } const v = f(q); Q.setAttribute("cx", x); Q.setAttribute("cy", py(v));
        o.textContent = `Année de ${fr(q, 2)} mois, soit ${fr(q * 30.436875, 0)} jours. F = ${fr(v, 2)}. ` + (v > C ? "Cette seconde année apporte quelque chose, même après avoir cherché la longueur." : "Le hasard suffit à l'expliquer.") + (Math.abs(q - 11.64) < 0.011 ? " C'est la longueur de l'année lunaire : 354 jours." : "");
      }
      serie(); trace();
    },

    /* reservoir : sommes cumulées des écarts au débit livré (8.1), débit du Nil, 1871 à 1970, en milliards de mètres cubes */
    reservoir(fig) {
      const D = [1120, 1160, 963, 1210, 1160, 1160, 813, 1230, 1370, 1140, 995, 935, 1110, 994, 1020, 960, 1180, 799, 958, 1140, 1100, 1210, 1150, 1250, 1260, 1220, 1030, 1100, 774, 840, 874, 694, 940, 833, 701, 916, 692, 1020, 1050, 969, 831, 726, 456, 824, 702, 1120, 1100, 832, 764, 821, 768, 845, 864, 862, 698, 845, 744, 796, 1040, 759, 781, 865, 845, 944, 984, 897, 822, 1010, 771, 676, 649, 846, 812, 742, 801, 1040, 860, 874, 848, 890, 744, 749, 838, 1050, 918, 986, 797, 923, 975, 815, 1020, 906, 901, 1170, 912, 746, 919, 718, 714, 740].map(v => v / 10), W = 560, H = 330, g = 44, n = 100, svg = cadre(fig, W, H, "Débit du Nil, et contenu du réservoir année par année"), px = t => g + t / (n - 1) * (W - g - 14), py = v => 132 - (v - 40) * 1.02, pr = v => 300 - v / 500 * 126;
      txt(svg, g, 25, "débit, milliards de m³ par an"); txt(svg, g, 164, "contenu du réservoir, milliards de m³"); for (const v of [50, 100]) { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: "grille" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const v of [0, 250, 500]) { el("line", { x1: g, x2: W - 14, y1: pr(v), y2: pr(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, pr(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const a of [1880, 1900, 1920, 1940, 1960]) txt(svg, px(a - 1871), 320, String(a), { "text-anchor": "middle" });
      el("path", { class: "courbe", d: chemin(D.map((v, t) => [px(t), py(v)])) }, svg); const Q = el("line", { x1: g, x2: W - 14, class: "droite" }, svg), S = el("path", { class: "aire" }, svg), C = el("path", { class: "courbe" }, svg), d = commandes(fig); let q = 91.9, T = 500; curseur(d, "Eau livrée chaque année", 70, 110, 0.1, q, 1, v => { q = v; trace(); }); curseur(d, "Taille du réservoir", 0, 500, 10, T, 0, v => { T = v; trace(); }); const o = sortie(d);
      function trace() {
        let c = T, sec = 0, manque = 0, perdu = 0; const L = D.map(v => { c += v - q; if (c > T) { perdu += c - T; c = T; } if (c < 0) { sec++; manque -= c; c = 0; } return c; }); C.setAttribute("d", chemin(L.map((v, t) => [px(t), pr(v)]))); S.setAttribute("d", chemin([[px(0), pr(0)], ...L.map((v, t) => [px(t), pr(v)]), [px(n - 1), pr(0)]]) + "Z"); Q.setAttribute("y1", py(q)); Q.setAttribute("y2", py(q));
        o.textContent = `Le réservoir est plein au départ. ` + (sec ? `Il manque de l'eau ${sec} année${sec > 1 ? "s" : ""} sur 100, au total ${fr(manque, 0)} milliards de m³. ` : "Il ne manque jamais d'eau. ") + (perdu > 0.5 ? `${fr(perdu, 0)} milliards de m³ débordent.` : "Rien ne déborde.");
      }
      trace();
    },

    /* fraction : effet d'un choc (8.4) et autocorrélations (8.5), comparés à un AR(1) de même première autocorrélation */
    fraction(fig) {
      const W = 560, H = 290, g = 44, svg = cadre(fig, W, H, "Autocorrélations d'une mémoire longue et d'un AR(1)"), px = l => g + l / 60 * (W - g - 14), py = v => 246 - v * 206; for (const v of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 2), { "text-anchor": "end" }); } for (const l of [0, 12, 24, 36, 48, 60]) txt(svg, px(l), 264, String(l), { "text-anchor": l === 60 ? "end" : "middle" }); txt(svg, W - 14, 282, "retard", { "text-anchor": "end" }); txt(svg, g, 25, "autocorrélation");
      const A = el("path", { class: "droite" }, svg), B = el("path", { class: "courbe" }, svg), d = commandes(fig); let D = 0.4; curseur(d, "Valeur de d", 0.01, 0.49, 0.01, D, 2, v => { D = v; trace(); }); const o = sortie(d);
      function trace() {
        const r = [1]; for (let l = 1; l <= 60; l++) r.push(r[l - 1] * (l - 1 + D) / (l - D)); const a = r[1]; A.setAttribute("d", chemin(r.map((v, l) => [px(l), py(v)]))); B.setAttribute("d", chemin(r.map((_, l) => [px(l), py(a ** l)])));
        let s = 0; const n = 100; let u = 1; for (let l = 1; l < n; l++) { u *= (l - 1 + D) / (l - D); s += (1 - l / n) * u; } o.textContent = `Au retard 1, les deux séries ont la même autocorrélation : ${fr(a, 2)}. Au retard 12 : ${fr(r[12], 2)} contre ${fr(a ** 12, 2)}. Au retard 60 : ${fr(r[60], 2)} contre ${fr(a ** 60, 2)}. Avec 100 dates, l'erreur sur la moyenne est ${fr(Math.sqrt(1 + 2 * s), 1)} fois plus grande que sans mémoire.`;
      }
      trace();
    },

    /* anatomie : partage de la variance (1.2) et (1.3), et observations utiles (1.10), selon la variable et la période */
    anatomie(fig) {
      const W = 560, H = 150, g = 14, svg = cadre(fig, W, H, "Parts de la variance entre pays, entre années, et reste"), N3 = ["pays", "années", "reste"], B = N3.map((_, i) => el("rect", { y: 44, height: 56, class: ["aire-forte", "point-est", "zone-hasard"][i] }, svg)), T3 = N3.map(() => txt(svg, 0, 0, "", { "text-anchor": "middle" })); txt(svg, g, 26, "partage de la variance, en %");
      const d = commandes(fig), V = [["revenu", "Revenu"], ["invest", "Investissement"], ["prix", "Prix"], ["humain", "Capital humain"]]; let nom = "revenu", a0 = 1990; const A = V.map(([c, t]) => [c, bouton(d, t, () => { nom = c; trace(); })]); curseur(d, "Première année", 1990, 2018, 1, a0, 0, v => { a0 = v; trace(); }); const lab = d.querySelector("label span"), o = sortie(d);
      function trace() {
        if (!window.PANEL) return; lab.textContent = "Période : " + a0 + " à 2019"; A.forEach(([c, b]) => b.setAttribute("aria-pressed", c === nom)); const ln = nom === "revenu" || nom === "prix", Y = PANEL[nom].map(y => y.slice(a0 - 1990).map(v => ln ? Math.log(v) : v)), N = Y.length, T = Y[0].length, my = v => v.reduce((s, x) => s + x, 0) / v.length, a = Y.map(my), m = my(a), b = Y[0].map((_, t) => my(Y.map(y => y[t])));
        let S = 0, R = 0; Y.forEach((y, i) => y.forEach((v, t) => { S += (v - m) ** 2; R += (v - a[i] - b[t] + m) ** 2; })); const I = T * a.reduce((s, x) => s + (x - m) ** 2, 0), J = N * b.reduce((s, x) => s + (x - m) ** 2, 0), p = [I / S, J / S, R / S], BB = I / (N - 1), WW = (S - I) / (N * (T - 1)), r = (BB - WW) / T / ((BB - WW) / T + WW); let x = g;
        p.forEach((q, i) => { const w = q * (W - 2 * g); B[i].setAttribute("x", x); B[i].setAttribute("width", w); T3[i].setAttribute("x", Math.max(g + 24, Math.min(W - g - 24, x + w / 2))); T3[i].setAttribute("y", i === 1 ? 142 : 122); T3[i].textContent = `${N3[i]} ${fr(100 * q, 0)}`; x += w; });
        o.textContent = `Entre les pays : ${fr(100 * p[0], 1)}\u00a0%. Entre les années : ${fr(100 * p[1], 1)}\u00a0%. Reste : ${fr(100 * p[2], 1)}\u00a0%. Deux années d'un même pays ont une corrélation de ${fr(r, 2)}. Les ${fr(N * T, 0)} lignes valent ${fr(N * T / (1 + (T - 1) * r), 0)} observations.`;
      }
      panel(trace);
    },

    /* comparaisons : une relation, quatre pentes (1.5) et (1.6) */
    comparaisons(fig) {
      const W = 560, H = 350, g = 20, svg = cadre(fig, W, H, "Nuage de points et droite, selon la comparaison choisie"), C = el("path", { class: "nuage" }, svg), L = el("line", { class: "droite" }, svg), tx = txt(svg, W - g, H - 8, "", { "text-anchor": "end" }), ty = txt(svg, g, 22, ""), d = commandes(fig); el("line", { x1: g, x2: W - g, y1: H - 30, y2: H - 30, class: "axe" }, svg); el("line", { x1: g, x2: g, y1: 32, y2: H - 30, class: "axe" }, svg);
      const R = [["population", "revenu", "Population et revenu", "revenu par habitant"], ["revenu", "prix", "Revenu et prix", "niveau des prix"]], M = [["tout", "Toutes les lignes"], ["inter", "Entre les pays"], ["intra", "Dans chaque pays"], ["deux", "Sans les années"]]; let r = 0, m = "tout"; const A = R.map((x, i) => bouton(d, x[2], () => { r = i; trace(); })), D = M.map(([c, t]) => [c, bouton(d, t, () => { m = c; trace(); })]), o = sortie(d);
      function trace() {
        if (!window.PANEL) return; A.forEach((b, i) => b.setAttribute("aria-pressed", i === r)); D.forEach(([c, b]) => b.setAttribute("aria-pressed", c === m)); const my = v => v.reduce((s, x) => s + x, 0) / v.length;
        const Z = [R[r][0], R[r][1]].map(n => { const Y = PANEL[n].map(y => y.map(Math.log)); if (m === "tout") return Y.flat(); if (m === "inter") return Y.map(my); let E = Y.map(y => { const a = my(y); return y.map(v => v - a); }); if (m === "deux") { const b = E[0].map((_, t) => my(E.map(e => e[t]))); E = E.map(e => e.map((v, t) => v - b[t])); } return E.flat(); });
        const [X, Y] = Z, mx = my(X), mY = my(Y); let xx = 0, xy = 0; X.forEach((x, i) => { xx += (x - mx) ** 2; xy += (x - mx) * (Y[i] - mY); }); const b = xy / xx, q = (v, p) => { const s = v.slice().sort((a, c) => a - c); return s[Math.round(p * (s.length - 1))]; }, bo = v => { const a = q(v, 0.004), c = q(v, 0.996), e = 0.04 * (c - a); return [a - e, c + e]; }, [x0, x1] = bo(X), [y0, y1] = bo(Y), px = x => g + (x - x0) / (x1 - x0) * (W - 2 * g), py = y => H - 30 - (y - y0) / (y1 - y0) * (H - 66);
        C.setAttribute("d", X.map((x, i) => x < x0 || x > x1 || Y[i] < y0 || Y[i] > y1 ? "" : `M${px(x).toFixed(1)} ${py(Y[i]).toFixed(1)}h.01`).join("")); C.style.strokeWidth = m === "inter" ? 6 : 3.2; let a0 = x0, a1 = x1; const droite = x => mY + b * (x - mx), lim = y => mx + (y - mY) / b; if (droite(x0) < y0 || droite(x0) > y1) a0 = lim(droite(x0) < y0 ? y0 : y1); if (droite(x1) < y0 || droite(x1) > y1) a1 = lim(droite(x1) < y0 ? y0 : y1); L.setAttribute("x1", px(a0)); L.setAttribute("x2", px(a1)); L.setAttribute("y1", py(droite(a0))); L.setAttribute("y2", py(droite(a1)));
        const ec = m === "intra" || m === "deux"; tx.textContent = (ec ? "écart de : " : "") + (r ? "revenu par habitant" : "population") + ", en logarithme"; ty.textContent = (ec ? "écart de : " : "") + R[r][3] + ", en logarithme"; const pc = 100 * (1.1 ** b - 1);
        o.textContent = `Pente : ${fr(b, 2)}. ` + { tout: "Toutes les lignes sont mélangées : c'est presque la comparaison entre pays.", inter: "Un point par pays. D'un pays à l'autre, quand la première variable est plus haute de 10\u00a0%", intra: "Chaque pays est comparé à lui-même. Quand la première variable augmente de 10\u00a0%", deux: "On retire aussi ce qui est commun à tous les pays la même année. Quand la première variable s'écarte de 10\u00a0%" }[m] + (m === "tout" ? "" : `, la seconde est plus ${pc < 0 ? "basse" : "haute"} de ${fr(Math.abs(pc), 1)}\u00a0%.`);
      }
      panel(trace);
    },

    /* ecartpays : la régression empilée (2.2) et les trente années d'un pays ; Venezuela écarté, comme dans le chapitre */
    ecartpays(fig) {
      const W = 560, H = 378, g = 46, svg = cadre(fig, W, H, "Capital et production par travailleur, 143 pays, et droite empilée"), px = v => g + (v - 7) / 7.4 * (W - g - 14), py = v => H - 60 - (v - 6.7) / 5.7 * (H - 96), C = el("path", { class: "nuage" }, svg), L = el("line", { class: "droite" }, svg), S = el("path", { class: "nuage-fort" }, svg);
      txt(svg, g, 24, "production par travailleur, milliers de dollars"); txt(svg, W - 14, H - 9, "capital par travailleur, milliers de dollars", { "text-anchor": "end" }); el("line", { x1: g, x2: W - 14, y1: H - 60, y2: H - 60, class: "axe" }, svg); for (const v of [1, 10, 100]) { el("line", { x1: g, x2: W - 14, y1: py(Math.log(1000 * v)), y2: py(Math.log(1000 * v)), class: "grille" }, svg); txt(svg, g - 6, py(Math.log(1000 * v)) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const v of [3, 10, 30, 100, 300, 1000]) txt(svg, px(Math.log(1000 * v)), H - 36, fr(v, 0), { "text-anchor": "middle" });
      const d = commandes(fig); let code = "DZA"; const A = ["DZA", "EGY", "KOR", "CHN", "UKR", "TJK"].map(c => [c, bouton(d, { DZA: "Algérie", EGY: "Égypte", KOR: "Corée du Sud", CHN: "Chine", UKR: "Ukraine", TJK: "Tadjikistan" }[c], () => { code = c; trace(); })]), o = sortie(d); let a, b, fait = false;
      function trace() {
        if (!window.PANEL) return; const garde = PANEL.codes.map(c => c !== "VEN"), ln = n => PANEL[n].filter((_, i) => garde[i]).map(v => v.map(Math.log)), codes = PANEL.codes.filter(c => c !== "VEN"), K = ln("capital"), Y = ln("travail"), moy = v => v.reduce((s, x) => s + x, 0) / v.length;
        if (!fait) { const x = K.flat(), y = Y.flat(), mx = moy(x), my = moy(y); let q = 0, r = 0; x.forEach((v, i) => { q += (v - mx) ** 2; r += (v - mx) * (y[i] - my); }); b = r / q; a = my - b * mx; C.setAttribute("d", x.map((v, i) => `M${px(v).toFixed(1)} ${py(y[i]).toFixed(1)}h.01`).join("")); C.style.strokeWidth = 2.8; const u = Math.min(...x), w = Math.max(...x); L.setAttribute("x1", px(u)); L.setAttribute("x2", px(w)); L.setAttribute("y1", py(a + b * u)); L.setAttribute("y2", py(a + b * w)); fait = true; }
        A.forEach(([c, n]) => n.setAttribute("aria-pressed", c === code)); const i = codes.indexOf(code), e = K[i].map((k, t) => Y[i][t] - a - b * k), h = e.filter(v => v > 0).length, f = Math.exp(moy(e)); S.setAttribute("d", K[i].map((k, t) => `M${px(k).toFixed(1)} ${py(Y[i][t]).toFixed(1)}h.01`).join(""));
        o.textContent = `Pente empilée : ${fr(b, 2)}. ${A.find(([c]) => c === code)[1].textContent} : ${h === 30 ? "au-dessus de la droite pendant les 30 années" : h === 0 ? "en dessous de la droite pendant les 30 années" : `${h} année${h > 1 ? "s" : ""} au-dessus de la droite, ${30 - h} en dessous`}. Résidu moyen : ${fr(moy(e), 2)}. La production vaut en moyenne ${fr(f, 2)} fois la prévision.`;
      }
      panel(trace);
    },

    /* trompeur : facteur (2.7) et vrai risque d'un test à 5 % */
    trompeur(fig) {
      const W = 560, H = 290, g = 44, svg = cadre(fig, W, H, "Risque réel d'un test à 5 pour cent selon le nombre de dates"), px = t => g + (t - 2) / 48 * (W - g - 14), py = v => 246 - v / 100 * 206; for (const v of [0, 25, 50, 75, 100]) { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const t of [2, 10, 20, 30, 40, 50]) txt(svg, px(t), 264, String(t), { "text-anchor": t === 50 ? "end" : "middle" }); txt(svg, W - 14, 282, "nombre de dates T", { "text-anchor": "end" }); txt(svg, g, 25, "fausses découvertes, en %");
      el("line", { x1: g, x2: W - 14, y1: py(5), y2: py(5), class: "reference" }, svg); const C = el("path", { class: "courbe" }, svg), P = el("circle", { r: 6, class: "point-est" }, svg), d = commandes(fig); let T = 30, q = 0.97, r = 0.85; curseur(d, "Nombre de dates T", 2, 50, 1, T, 0, v => { T = v; trace(); }); curseur(d, "Part inter de x", 0, 1, 0.01, q, 2, v => { q = v; trace(); }); curseur(d, "Corrélation des erreurs", 0, 0.99, 0.01, r, 2, v => { r = v; trace(); }); const o = sortie(d);
      const phi = z => { const n = 400, h = z / n; let s = 1 + Math.exp(-z * z / 2); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * Math.exp(-((i * h) ** 2) / 2); return 0.5 + s * h / 3 / Math.sqrt(2 * Math.PI); }, risque = f => { const z = 1.96 / f; return z > 8 ? 0 : 200 * (1 - phi(z)); }, fa = t => Math.sqrt(1 + (t * q - 1) * r);
      function trace() {
        C.setAttribute("d", chemin(Array.from({ length: 49 }, (_, i) => [px(i + 2), py(risque(fa(i + 2)))]))); const f = fa(T), R = risque(f); P.setAttribute("cx", px(T)); P.setAttribute("cy", py(R));
        o.textContent = `Le vrai écart-type vaut ${fr(f, 2)} fois l'écart-type classique. Un test à 5\u00a0% se trompe en réalité dans ${fr(R, 1)}\u00a0% des cas. ` + (f > 1.02 ? "On annonce trop d'effets qui n'existent pas." : f < 0.98 ? "Ici, le test est trop prudent : il manque de vrais effets." : "Ici, la formule classique convient.");
      }
      trace();
    },

    /* glisser : on retire peu à peu la moyenne de chaque pays (3.2), puis aussi celle des années (3.10) */
    glisser(fig) {
      const W = 560, H = 350, svg = cadre(fig, W, H, "Points avant et après le retrait des moyennes, et droite de régression"), C = el("path", { class: "nuage" }, svg), A = el("path", { class: "nuage-fort" }, svg), L = el("line", { class: "droite" }, svg); C.style.strokeWidth = 2.8; A.style.strokeWidth = 6; const tx = txt(svg, W - 14, H - 9, "", { "text-anchor": "end" }), ty = txt(svg, 14, 25, ""); el("line", { x1: 14, x2: W - 14, y1: H - 34, y2: H - 34, class: "axe" }, svg);
      const d = commandes(fig), P = { capital: ["capital", "travail", "capital par travailleur", "production par travailleur", "VEN"], population: ["population", "revenu", "population", "revenu par habitant", ""] }; let paire = "capital", s = 0, an = false, M = {};
      const B = [["capital", bouton(d, "Production et capital", () => { paire = "capital"; trace(); })], ["population", bouton(d, "Revenu et population", () => { paire = "population"; trace(); })]]; curseur(d, "Part de la moyenne du pays retirée, en %", 0, 100, 5, 0, 0, v => { s = v / 100; trace(); }); const Y = bouton(d, "Retirer aussi les années", () => { an = !an; trace(); }), o = sortie(d), moy = v => v.reduce((a, b) => a + b, 0) / v.length;
      function prepare(p) { const [x, y, , , sans] = P[p], g = PANEL.codes.map((c, i) => i).filter(i => PANEL.codes[i] !== sans), f = n => { const Z = g.map(i => PANEL[n][i].map(Math.log)), m = moy(Z.flat()), I = Z.map(v => moy(v) - m), T = Z[0].map((_, t) => moy(Z.map(v => v[t])) - m); return { Z: Z.map(v => v.map(a => a - m)), I, T }; }; return { x: f(x), y: f(y), dz: g.indexOf(PANEL.codes.indexOf("DZA")) }; }
      function trace() {
        if (!window.PANEL) return; const D = M[paire] || (M[paire] = prepare(paire)), v = F => F.Z.map((l, i) => l.map((a, t) => a - s * F.I[i] - (an ? F.T[t] : 0))), X = v(D.x), Z = v(D.y); B.forEach(([p, b]) => b.setAttribute("aria-pressed", p === paire)); Y.setAttribute("aria-pressed", an);
        let q = 0, r = 0, mx = 0, my = 0; X.forEach((l, i) => l.forEach((a, t) => { q += a * a; r += a * Z[i][t]; mx = Math.max(mx, Math.abs(a)); my = Math.max(my, Math.abs(Z[i][t])); })); const b = r / q, px = a => W / 2 + a / mx * (W / 2 - 20), py = a => 176 - a / my * 134, tr = (l, i) => l.map((a, t) => `M${px(a).toFixed(1)} ${py(Z[i][t]).toFixed(1)}h.01`).join("");
        C.setAttribute("d", X.map(tr).join("")); A.setAttribute("d", tr(X[D.dz], D.dz)); const e = Math.min(mx, my / Math.abs(b)); L.setAttribute("x1", px(-e)); L.setAttribute("x2", px(e)); L.setAttribute("y1", py(-e * b)); L.setAttribute("y2", py(e * b)); tx.textContent = P[paire][2] + " (log)"; ty.textContent = P[paire][3] + " (log)";
        o.textContent = `Pente : ${fr(b, 2)}. ` + (s === 0 ? (an ? "Régression empilée, sans les années." : "C'est la régression empilée.") : s === 1 ? (an ? "Ce sont les effets fixes de pays et d'année." : "Ce sont les effets fixes de pays.") : "On est entre les deux.") + ` L'échelle s'adapte : la dispersion de x est ${s === 0 && !an ? "entière" : "de " + fr(100 * q / D.x.Z.flat().reduce((a, c) => a + c * c, 0), 1) + "\u00a0% de la variance de départ"}.`;
      }
      panel(trace);
    },

    /* signalbruit : atténuation (3.11), régression empilée et effets fixes */
    signalbruit(fig) {
      const W = 560, H = 290, g = 44, svg = cadre(fig, W, H, "Pente trouvée selon la taille de l'erreur de mesure, vraie pente égale à 1"), px = e => g + e / 20 * (W - g - 14), py = v => 246 - v * 200; for (const v of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, v * 4 % 2 ? 2 : v % 1 ? 1 : 0), { "text-anchor": "end" }); } for (const e of [0, 5, 10, 15, 20]) txt(svg, px(e), 264, fr(e, 0), { "text-anchor": e === 20 ? "end" : "middle" }); txt(svg, W - 14, 282, "erreur, en % de la variance de x", { "text-anchor": "end" }); txt(svg, g, 25, "pente trouvée (vraie pente : 1)");
      const E = el("path", { class: "reference" }, svg), F = el("path", { class: "courbe" }, svg), Q = el("circle", { r: 5, class: "point" }, svg), R = el("circle", { r: 6, class: "point-est" }, svg), d = commandes(fig); let w = 3.5, e = 2; curseur(d, "Part intra de x, en %", 1, 100, 0.5, w, 1, v => { w = v; trace(); }); curseur(d, "Erreur de mesure, en %", 0, 20, 0.5, e, 1, v => { e = v; trace(); }); const o = sortie(d), emp = z => 100 / (100 + z), fix = z => w / (w + z);
      function trace() { const Z = Array.from({ length: 81 }, (_, i) => i / 4); E.setAttribute("d", chemin(Z.map(z => [px(z), py(emp(z))]))); F.setAttribute("d", chemin(Z.map(z => [px(z), py(fix(z))]))); Q.setAttribute("cx", px(e)); Q.setAttribute("cy", py(emp(e))); R.setAttribute("cx", px(e)); R.setAttribute("cy", py(fix(e))); o.textContent = `Pente empilée : ${fr(emp(e), 2)}. Pente des effets fixes : ${fr(fix(e), 2)}. ` + (e === 0 ? "Sans erreur, les deux sont justes." : `Les effets fixes perdent ${fr(100 * (1 - fix(e)), 0)}\u00a0% de la vraie pente, la régression empilée ${fr(100 * (1 - emp(e)), 0)}\u00a0%.`); }
      trace();
    },

    /* reglage : pente (4.7) selon la part lambda de la moyenne retirée */
    reglage(fig) {
      const W = 560, H = 310, g = 48, svg = cadre(fig, W, H, "Pente selon la part de la moyenne retirée"), px = l => g + l * (W - g - 14); let py = v => v; const G = el("g", {}, svg), I = el("line", { class: "reference" }, svg), J = el("line", { class: "reference" }, svg), ti = txt(svg, W - 16, 0, "intra", { "text-anchor": "end" }), tj = txt(svg, W - 16, 0, "inter", { "text-anchor": "end" }), C = el("path", { class: "courbe" }, svg), E = el("circle", { r: 7, class: "entoure" }, svg), P = el("circle", { r: 6, class: "point-est" }, svg); txt(svg, g, 24, "pente"); for (const l of [0, 0.5, 1]) txt(svg, px(l), 276, fr(l, l % 1 ? 1 : 0), { "text-anchor": l === 1 ? "end" : "middle" }); txt(svg, W - 14, 299, "part de la moyenne retirée (lambda)", { "text-anchor": "end" });
      const d = commandes(fig), D = { capital: ["capital", "travail", "VEN"], population: ["population", "revenu", ""] }, M = {}; let paire = "capital", lam = 0.92; const B = [["capital", bouton(d, "Production et capital", () => { paire = "capital"; trace(); })], ["population", bouton(d, "Revenu et population", () => { paire = "population"; trace(); })]]; curseur(d, "Part de la moyenne retirée", 0, 1, 0.01, lam, 2, v => { lam = v; trace(); }); const o = sortie(d), moy = v => v.reduce((a, b) => a + b, 0) / v.length;
      function calcul(p) { const [x, y, sans] = D[p], g_ = PANEL.codes.map((c, i) => i).filter(i => PANEL.codes[i] !== sans), X = g_.map(i => PANEL[x][i].map(Math.log)), Y = g_.map(i => PANEL[y][i].map(Math.log)), N = X.length, T = 30, ax = X.map(moy), ay = Y.map(moy), mx = moy(ax), my = moy(ay); let ww = 0, wy = 0, yy = 0, bb = 0, by = 0, cc = 0; X.forEach((l, i) => { bb += T * (ax[i] - mx) ** 2; by += T * (ax[i] - mx) * (ay[i] - my); cc += T * (ay[i] - my) ** 2; l.forEach((v, t) => { ww += (v - ax[i]) ** 2; wy += (v - ax[i]) * (Y[i][t] - ay[i]); yy += (Y[i][t] - ay[i]) ** 2; }); }); const su = (yy - wy * wy / ww) / (N * (T - 1) - 1), s1 = (cc - by * by / bb) / (N - 2); return { ww, wy, bb, by, lam: 1 - Math.sqrt(su / s1) }; }
      function trace() {
        if (!window.PANEL) return; const m = M[paire] || (M[paire] = calcul(paire)), f = l => { const q = (1 - l) ** 2; return [(m.wy + q * m.by) / (m.ww + q * m.bb), q * m.bb / (m.ww + q * m.bb)]; }, w = m.wy / m.ww, b = m.by / m.bb, bas = Math.min(w, b), haut = Math.max(w, b), e = (haut - bas) * 0.18; py = v => 252 - (v - bas + e) / (haut - bas + 2 * e) * 206; B.forEach(([p, n]) => n.setAttribute("aria-pressed", p === paire));
        G.replaceChildren(); el("line", { x1: g, x2: W - 14, y1: 254, y2: 254, class: "axe" }, G); [[I, ti, w], [J, tj, b]].forEach(([l, t, v]) => { l.setAttribute("x1", g); l.setAttribute("x2", W - 14); l.setAttribute("y1", py(v)); l.setAttribute("y2", py(v)); t.setAttribute("y", py(v) + (v === haut ? -7 : 18)); txt(G, g - 6, py(v) + 4, fr(v, 2), { "text-anchor": "end" }); });
        C.setAttribute("d", chemin(Array.from({ length: 201 }, (_, i) => [px(i / 200), py(f(i / 200)[0])]))); E.setAttribute("cx", px(m.lam)); E.setAttribute("cy", py(f(m.lam)[0])); const [v, p] = f(lam); P.setAttribute("cx", px(lam)); P.setAttribute("cy", py(v)); o.textContent = `Pente : ${fr(v, 2)}. Poids de la comparaison entre pays : ${fr(100 * p, 0)}\u00a0%. ` + (lam === 0 ? "C'est la régression empilée. " : lam === 1 ? "Ce sont les effets fixes. " : "") + `Les données donnent lambda = ${fr(m.lam, 2)}, donc une pente de ${fr(f(m.lam)[0], 2)}.`;
      }
      panel(trace);
    },

    /* verszero : effets prédits (4.10) */
    verszero(fig) {
      const W = 560, H = 250, svg = cadre(fig, W, H, "Résidus moyens et effets prédits, ramenés vers zéro"), V = [-14, -9, -6, -3, -1, 2, 4, 7, 10, 15], px = v => W / 2 + v / 16 * (W / 2 - 24), T = el("g", {}, svg); txt(svg, 14, 26, "résidu moyen observé"); txt(svg, 14, 172, "effet prédit"); for (const y of [56, 200]) el("line", { x1: 14, x2: W - 14, y1: y, y2: y, class: "axe" }, svg); el("line", { x1: px(0), x2: px(0), y1: 40, y2: 214, class: "reference" }, svg); txt(svg, px(0), 238, "0", { "text-anchor": "middle" });
      const d = commandes(fig); let n = 3, r = 0.25; curseur(d, "Nombre de dates T", 1, 30, 1, n, 0, v => { n = v; trace(); }); curseur(d, "Part de l'effet individuel dans la variance", 0, 1, 0.05, r, 2, v => { r = v; trace(); }); const o = sortie(d);
      function trace() { const f = r === 0 ? 0 : n * r / (n * r + 1 - r); T.replaceChildren(); V.forEach(v => { el("line", { x1: px(v), y1: 56, x2: px(f * v), y2: 200, class: "axe" }, T); el("circle", { cx: px(v), cy: 56, r: 5, class: "point" }, T); el("circle", { cx: px(f * v), cy: 200, r: 5.5, class: "point-est" }, T); }); o.textContent = `On garde ${fr(100 * f, 0)}\u00a0% de chaque résidu moyen. Un individu à +10 reçoit un effet de ${fr(10 * f, 1)}. ` + (f < 0.35 ? "Ces écarts peuvent venir surtout du hasard." : f > 0.85 ? "Ces écarts sont presque sûrement réels." : "Une partie seulement de ces écarts est réelle."); }
      trace();
    },

    /* deuxpentes : modèle de Mundlak (5.6), six individus et cinq dates */
    deuxpentes(fig) {
      const W = 560, H = 330, g = 20, svg = cadre(fig, W, H, "Six individus, leurs pentes dans le temps et la droite entre leurs moyennes"), px = x => g + x / 14 * (W - 2 * g), py = y => 165 - y * 12.5; el("line", { x1: g, x2: W - g, y1: H - 34, y2: H - 34, class: "axe" }, svg); txt(svg, g, 25, "y"); txt(svg, W - g, H - 10, "x", { "text-anchor": "end" });
      const E = el("line", { class: "droite" }, svg), I = el("g", { class: "histoire-forte" }, svg), Q = el("path", { class: "nuage" }, svg), M = el("path", { class: "nuage-fort" }, svg); Q.style.strokeWidth = 7; Q.style.strokeOpacity = 0.7; M.style.strokeWidth = 12; const d = commandes(fig); let b = 0.5, p = -1; curseur(d, "Pente dans le temps (bêta)", -1.5, 1.5, 0.1, b, 1, v => { b = v; trace(); }); curseur(d, "Écart entre les deux pentes (pi)", -2, 2, 0.1, p, 1, v => { p = v; trace(); }); const o = sortie(d), ax = [2, 4, 6, 8, 10, 12];
      function trace() {
        const s = b + p, my = ax.map(a => s * (a - 7)); I.replaceChildren(); let q = ""; ax.forEach((a, i) => { el("line", { x1: px(a - 1.4), x2: px(a + 1.4), y1: py(my[i] - 1.4 * b), y2: py(my[i] + 1.4 * b), class: "courbe" }, I); for (const u of [-1.2, -0.6, 0, 0.6, 1.2]) q += `M${px(a + u).toFixed(1)} ${py(my[i] + b * u).toFixed(1)}h.01`; }); Q.setAttribute("d", q); M.setAttribute("d", ax.map((a, i) => `M${px(a)} ${py(my[i]).toFixed(1)}h.01`).join("")); const m = Math.min(6.6, Math.abs(s) > 0 ? 10 / Math.abs(s) : 9); E.setAttribute("x1", px(7 - m)); E.setAttribute("x2", px(7 + m)); E.setAttribute("y1", py(-m * s)); E.setAttribute("y2", py(m * s)); s0(s);
      }
      function s0(s) { const z = v => Math.abs(v) < 0.05 ? 0 : v; o.textContent = `Pente dans le temps : ${fr(z(b), 1)}. Pente entre individus : ${fr(z(s), 1)}. ` + (Math.abs(p) < 0.05 ? "Les deux sont égales : les effets aléatoires conviennent." : b * s < -0.001 ? "Les deux comparaisons ont des signes contraires. Une moyenne des deux n'aurait pas de sens." : "Les deux sont différentes : l'effet individuel est lié à x. Les effets aléatoires seraient faux."); }
      trace();
    },

    /* ecartvisible : ce que le test de pi = 0 peut voir (5.10) */
    ecartvisible(fig) {
      const W = 560, H = 290, g = 44, svg = cadre(fig, W, H, "Chances de voir l'écart selon sa taille réelle"), px = v => g + v * (W - g - 14), py = v => 246 - v / 100 * 206; for (const v of [0, 25, 50, 75, 100]) { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, g - 6, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); } for (const v of [0, 0.25, 0.5, 0.75, 1]) txt(svg, px(v), 264, fr(v, v * 4 % 2 ? 2 : v % 1 ? 1 : 0), { "text-anchor": v === 1 ? "end" : "middle" }); txt(svg, W - 14, 282, "écart réel entre les deux pentes", { "text-anchor": "end" }); txt(svg, g, 25, "chances de rejeter, en %"); el("line", { x1: g, x2: W - 14, y1: py(80), y2: py(80), class: "reference" }, svg);
      const C = el("path", { class: "courbe" }, svg), Q = el("circle", { r: 6, class: "point-est" }, svg), d = commandes(fig); let s = 0.14, p = 0.26; const B = [["2 ans", 0.3], ["5 ans, sans les années", 0.14], ["30 ans, sans les années", 0.05]].map(([n, v]) => [v, bouton(d, n, () => { s = v; trace(); })]); curseur(d, "Écart réel", 0, 1, 0.01, p, 2, v => { p = v; trace(); }); const o = sortie(d);
      const phi = z => { const n = 400, h = z / n; let q = 1 + Math.exp(-z * z / 2); for (let i = 1; i < n; i++) q += (i % 2 ? 4 : 2) * Math.exp(-((i * h) ** 2) / 2); return 0.5 + q * h / 3 / Math.sqrt(2 * Math.PI); }, f = v => 100 * (1 - (v / s > 9 ? 0 : phi(1.96 - v / s)) + phi(Math.max(-9, -1.96 - v / s)));
      function trace() { B.forEach(([v, n]) => n.setAttribute("aria-pressed", v === s)); C.setAttribute("d", chemin(Array.from({ length: 201 }, (_, i) => [px(i / 200), py(f(i / 200))]))); Q.setAttribute("cx", px(p)); Q.setAttribute("cy", py(f(p))); o.textContent = `Écart-type de l'écart : ${fr(s, 2)}. Chances de le voir : ${fr(f(p), 0)}\u00a0%. Pour avoir 80 chances sur 100, l'écart réel doit dépasser ${fr(2.8 * s, 2)}. ` + (p === 0 ? "Ici l'écart est nul : le test rejette à tort 5 fois sur 100." : f(p) < 50 ? "Si le test ne rejette pas, cela ne prouve rien." : f(p) < 80 ? "Le test voit l'écart un peu plus d'une fois sur deux." : "Ici, un test qui ne rejette pas est une vraie information."); }
      trace();
    },

    /* grilles : paires de lignes acceptées comme liées (6.1), quatre pays et quatre années */
    grilles(fig) {
      const W = 560, H = 350, svg = cadre(fig, W, H, "Paires de lignes que la méthode accepte comme liées"), c = 17, x0 = 150, y0 = 46, G = el("g", {}, svg), pays = ["Algérie", "Maroc", "Tunisie", "Égypte"]; txt(svg, 14, 24, "chaque case : une paire de lignes"); pays.forEach((p, i) => { txt(svg, x0 - 10, y0 + (4 * i + 2) * c + 5, p, { "text-anchor": "end" }); for (const [a, b, d, e] of [[x0, x0 + 16 * c, y0 + 4 * i * c, y0 + 4 * i * c], [x0 + 4 * i * c, x0 + 4 * i * c, y0, y0 + 16 * c]]) el("line", { x1: a, x2: b, y1: d, y2: e, class: "axe" }, svg); }); el("rect", { x: x0, y: y0, width: 16 * c, height: 16 * c, fill: "none", class: "axe" }, svg); txt(svg, x0 + 16 * c, H - 8, "quatre années dans chaque pays", { "text-anchor": "end" });
      const d = commandes(fig); let m = "pays"; const M = { classique: ["Aucun lien", "Chaque ligne est seule. C'est la formule classique."], pays: ["Par pays", "On accepte tout ce qui dure dans un pays. On oublie les années communes."], annee: ["Par année", "On accepte les chocs d'une même année. On oublie tout ce qui dure."], deux: ["Deux dimensions", "On accepte les deux. Il reste des cases vides : l'Algérie une année, la Tunisie une autre année."], dk: ["Driscoll et Kraay", "On accepte aussi les pays différents à deux années proches, avec un poids qui baisse."] }, B = Object.keys(M).map(k => [k, bouton(d, M[k][0], () => { m = k; trace(); })]), o = sortie(d);
      const poids = (i, a, j, b) => { const l = i === j && a === b; return m === "classique" ? +l : m === "pays" ? +(i === j) : m === "annee" ? +(a === b) : m === "deux" ? +(i === j || a === b) : Math.max(0, 1 - Math.abs(a - b) / 3); };
      function trace() { B.forEach(([k, n]) => n.setAttribute("aria-pressed", k === m)); G.replaceChildren(); let n = 0; for (let p = 0; p < 16; p++) for (let q = 0; q < 16; q++) { const w = poids(p >> 2, p % 4, q >> 2, q % 4); if (!w) continue; n++; el("rect", { x: x0 + q * c + 1, y: y0 + p * c + 1, width: c - 2, height: c - 2, class: p === q ? "aire-diagonale" : "aire-forte", "fill-opacity": w }, G); } o.textContent = `${n} paires sur 256 peuvent être liées. ${M[m][1]}`; }
      trace();
    },

    /* hasard : placebo en direct (6.8), croissance de la production par travailleur, 143 pays, 1991 à 2019 */
    hasard(fig) {
      const W = 560, H = 280, g = 34, svg = cadre(fig, W, H, "Croissance moyenne des pays et variable tirée au hasard, 1991 à 2019"), px = t => g + t / 28 * (W - g - 14), py = v => 138 - v * 36, A = el("path", { class: "courbe" }, svg), Z = el("path", { class: "trajet" }, svg); el("line", { x1: g, x2: W - 14, y1: 138, y2: 138, class: "axe" }, svg); txt(svg, g, 25, "deux courbes, à la même échelle"); for (const [t, l, a] of [[0, "1991", "start"], [9, "2000", "middle"], [19, "2010", "middle"], [28, "2019", "end"]]) txt(svg, px(t), 268, l, { "text-anchor": a });
      const d = commandes(fig); let Y = null, N = 0, my, n = 0, cp = 0, ca = 0, lente = false; bouton(d, "Tirer une variable", () => tirer(1)); bouton(d, "En tirer 200", () => tirer(200)); const L = bouton(d, "Variable lente", () => { lente = !lente; L.setAttribute("aria-pressed", lente); n = cp = ca = 0; tirer(1); }), o = sortie(d); L.setAttribute("aria-pressed", false);
      const gauss = () => Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random()), std = v => { const m = v.reduce((a, b) => a + b, 0) / v.length, s = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / v.length); return v.map(a => (a - m) / s); };
      function prepare() { const i = PANEL.codes.indexOf("VEN"); Y = PANEL.travail.filter((_, k) => k !== i).map(v => { const w = v.slice(1).map((a, t) => Math.log(a / v[t])), m = w.reduce((a, b) => a + b, 0) / 29; return w.map(a => a - m); }); N = Y.length; my = Array.from({ length: 29 }, (_, t) => Y.reduce((s, l) => s + l[t], 0) / N); A.setAttribute("d", chemin(std(my).map((v, t) => [px(t), py(v)]))); }
      function tirer(k) {
        if (!window.PANEL) return; if (!Y) prepare(); let x, b, tp, ta; for (let r = 0; r < k; r++) { const f = lente ? 0.8 : 0; x = [gauss()]; for (let t = 1; t < 29; t++) x.push(f * x[t - 1] + Math.sqrt(1 - f * f) * gauss()); x = std(x); b = x.reduce((s, v, t) => s + v * my[t], 0) / 29; let VI = 0; const q = new Array(29).fill(0); for (const l of Y) { let s = 0; for (let t = 0; t < 29; t++) { const z = x[t] * (l[t] - b * x[t]); s += z; q[t] += z; } VI += s * s; } const S = 29 * N; tp = b * S / Math.sqrt(N / (N - 1) * VI); ta = b * S / Math.sqrt(29 / 28 * q.reduce((s, v) => s + v * v, 0)); n++; cp += Math.abs(tp) > 1.977; ca += Math.abs(ta) > 2.048; }
        Z.setAttribute("d", chemin(x.map((v, t) => [px(t), py(v)]))); o.textContent = `Dernière variable : t = ${fr(tp, 1)} par pays, ${fr(ta, 1)} par année. Sur ${fr(n, 0)} variable${n > 1 ? "s" : ""} sans aucun effet, «\u00a0significatives\u00a0»\u00a0: ${fr(100 * cp / n, 0)}\u00a0% par pays, ${fr(100 * ca / n, 0)}\u00a0% par année.`;
      }
      panel(() => tirer(1));
    },

    /* pentes par pays (7.3), vraisemblance restreinte et pente rapprochée (7.6), variations annuelles des logarithmes moins la moyenne de l'année */
    rapprocher(fig) {
      const W = 560, H = 372, xa = 170, xb = 420, svg = cadre(fig, W, H, "Pente seule et pente rapprochée de 143 pays"), py = v => 330 - (v + 1.5) / 5.3 * 286, G = el("g", {}, svg); txt(svg, xa, 24, "pente seule", { "text-anchor": "middle" }); txt(svg, xb, 24, "pente rapprochée", { "text-anchor": "middle" }); for (const v of [-1, 0, 1, 2, 3]) { el("line", { x1: 40, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, 30, py(v) + 4, fr(v, 0), { "text-anchor": "end" }); }
      const F = el("line", { class: "droite" }, svg), A = el("circle", { r: 6, class: "point" }, svg), Z = el("circle", { r: 6, class: "cible" }, svg), d = commandes(fig); let E = null, c = "CAF", tau = 0.335; const N = { DZA: "Algérie", MAR: "Maroc", CHN: "Chine", RUS: "Russie", CAF: "Centrafrique" }, L = Object.keys(N).map(k => [k, bouton(d, N[k], () => { c = k; trace(); })]); curseur(d, "Diversité supposée entre les pays (tau)", 0, 2, 0.005, 0.335, 3, v => { tau = v; trace(); }); const o = sortie(d);
      function trace() {
        L.forEach(([k, n]) => n.setAttribute("aria-pressed", k === c)); if (!window.PANEL) return; E = E || pentesPays(0, 29); const t = tau * tau, w = E.v.map(v => 1 / (t + v)), m = w.reduce((s, a, i) => s + a * E.b[i], 0) / w.reduce((s, a) => s + a, 0), p = E.v.map(v => t / (t + v)), r = E.b.map((b, i) => p[i] * b + (1 - p[i]) * m), i = E.codes.indexOf(c), ec = u => { const q = u.reduce((s, a) => s + a, 0) / u.length; return Math.sqrt(u.reduce((s, a) => s + (a - q) ** 2, 0) / (u.length - 1)); };
        G.replaceChildren(); r.forEach((v, j) => el("line", { x1: xa, x2: xb, y1: py(E.b[j]), y2: py(v), class: "axe", "stroke-opacity": 0.35 }, G)); F.setAttribute("x1", xa); F.setAttribute("x2", xb); F.setAttribute("y1", py(E.b[i])); F.setAttribute("y2", py(r[i])); A.setAttribute("cx", xa); A.setAttribute("cy", py(E.b[i])); Z.setAttribute("cx", xb); Z.setAttribute("cy", py(r[i]));
        o.textContent = `${N[c]} : pente seule ${fr(E.b[i], 2)}, écart-type ${fr(Math.sqrt(E.v[i]), 2)}. Confiance : ${fr(100 * p[i], 0)}\u00a0%. Pente rapprochée : ${fr(r[i], 2)}. Moyenne : ${fr(m, 2)}. ` + (tau === 0 ? "Diversité nulle : tous les pays ont la même pente." : `Dispersion des pentes : ${fr(ec(E.b), 2)} avant, ${fr(ec(r), 2)} après. ` + (Math.abs(tau - 0.335) < 0.003 ? "C'est la diversité estimée avec les données." : tau > 1 ? "Diversité très grande : on croit presque tout." : ""));
      }
      panel(trace); trace();
    },

    /* prevoir : pentes estimées jusqu'à une année, erreurs de prévision ensuite */
    prevoir(fig) {
      const W = 560, H = 236, g = 200, svg = cadre(fig, W, H, "Erreur de prévision selon la pente utilisée"), px = v => g + Math.min(v, 8) / 8 * (W - g - 60), Q = [["propre", "celle de chaque pays"], ["aucune", "aucune (zéro)"], ["rapprochee", "rapprochée"], ["commune", "la même pour tous"]].map(([k, n], i) => { txt(svg, g - 10, 56 + 40 * i, n, { "text-anchor": "end" }); return [k, el("rect", { x: g, y: 38 + 40 * i, height: 26, class: k === "rapprochee" ? "barres b1" : "barres" }, svg), txt(svg, g, 56 + 40 * i, "")]; }); txt(svg, 4, 22, "erreur, en points de croissance"); el("line", { x1: g, x2: g, y1: 30, y2: 200, class: "axe" }, svg);
      const d = commandes(fig); let an = 2005; curseur(d, "Nombre d'années pour estimer les pentes", 6, 23, 1, 15, 0, v => { an = 1990 + v; trace(); }); const o = sortie(d);
      function trace() {
        if (!window.PANEL) return; const c = an - 1990, E = pentesPays(0, c), F = pentesPays(c, 29), M = reml(E.b, E.v), err = f => { let s = 0; F.b.forEach((_, i) => { const a = f(i); s += F.yy[i] - 2 * a * F.xy[i] + a * a * F.xx[i]; }); return 100 * Math.sqrt(s / (143 * (29 - c))); }, p = i => M.t / (M.t + E.v[i]), R = { propre: err(i => E.b[i]), aucune: err(() => 0), rapprochee: err(i => p(i) * E.b[i] + (1 - p(i)) * M.m), commune: err(() => M.m) };
        Q.forEach(([k, r, t]) => { r.setAttribute("width", px(R[k]) - g); t.setAttribute("x", px(R[k]) + 8); t.textContent = fr(R[k], 2); });
        o.textContent = `Pentes estimées de 1991 à ${an}, jugées de ${an + 1} à 2019. ` + (R.propre > R.aucune ? "La pente de chaque pays fait pire que rien. " : "La pente de chaque pays fait mieux que rien. ") + (R.rapprochee < R.commune ? "La pente rapprochée est la meilleure." : `La pente commune bat la pente rapprochée, de ${fr(R.rapprochee - R.commune, 2)} point.`);
      }
      panel(trace);
    },

    /* cadre : refus de crédit observés par tranche et droite (1.3) ; on peut retirer les demandes extrêmes */
    horscadre(fig) {
      const W = 560, H = 340, g = 46, svg = cadre(fig, W, H, "Refus de crédit selon les charges, et droite de régression"), px = v => g + v / 1.5 * (W - g - 14), py = p => 276 - (p + 0.2) / 1.4 * 236; el("rect", { x: g, y: py(1.2), width: W - g - 14, height: py(1) - py(1.2), class: "zone-hasard" }, svg); el("rect", { x: g, y: py(0), width: W - g - 14, height: py(-0.2) - py(0), class: "zone-hasard" }, svg);
      for (const p of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(p), y2: py(p), class: p === 0 ? "axe" : "grille" }, svg); txt(svg, g - 6, py(p) + 4, fr(100 * p, 0), { "text-anchor": "end" }); } for (const v of [0, 0.5, 1, 1.5]) txt(svg, px(v), 294, fr(v, 1), { "text-anchor": v === 1.5 ? "end" : "middle" }); txt(svg, 4, 24, "refus, en %"); txt(svg, W - 14, 318, "charges, en part du revenu", { "text-anchor": "end" });
      const cp = el("clipPath", { id: "coupe-cadre" }, svg); el("rect", { x: g, y: py(1.2), width: W - g - 14, height: py(-0.2) - py(1.2) }, cp); const Z = el("g", { "clip-path": "url(#coupe-cadre)" }, svg), L = el("line", { class: "droite" }, Z), G = el("g", {}, svg), A = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig); let m = 3, c = 0.55;
      curseur(d, "Charges de votre client", 0, 1.5, 0.05, 0.55, 2, v => { c = v; trace(); }); curseur(d, "Garder les demandes dont les charges sont au plus", 0.4, 3, 0.05, 3, 2, v => { m = v; trace(); }); const o = sortie(d);
      function trace() {
        if (!window.BINAIRE) return; const [Y, X] = BINAIRE.credit, I = X.map((_, i) => i).filter(i => X[i] <= m + 1e-9), n = I.length, mx = I.reduce((s, i) => s + X[i], 0) / n, my = I.reduce((s, i) => s + Y[i], 0) / n, b = I.reduce((s, i) => s + (X[i] - mx) * Y[i], 0) / I.reduce((s, i) => s + (X[i] - mx) ** 2, 0), a = my - b * mx, p = a + b * c; G.replaceChildren();
        for (const [u, v] of [[0, 0.2], [0.2, 0.3], [0.3, 0.4], [0.4, 0.5], [0.5, 9]]) { const J = I.filter(i => X[i] >= u && X[i] < v); if (J.length < 10) continue; el("circle", { cx: px(J.reduce((s, i) => s + X[i], 0) / J.length), cy: py(J.reduce((s, i) => s + Y[i], 0) / J.length), r: 6, class: "point" }, G); }
        L.setAttribute("x1", px(0)); L.setAttribute("x2", px(1.5)); L.setAttribute("y1", py(a)); L.setAttribute("y2", py(a + 1.5 * b)); A.setAttribute("cx", px(c)); A.setAttribute("cy", py(Math.max(-0.2, Math.min(1.2, p)))); o.textContent = `${fr(n, 0)} demandes. Dix points de charges en plus : ${fr(10 * b, 1)} points de refus en plus. Pour votre client, la droite prévoit ${fr(100 * p, 0)}\u00a0% de refus. ` + (p < 0 ? "C'est impossible : une probabilité n'est jamais négative." : p > 1 ? "C'est impossible : une probabilité ne dépasse jamais 100\u00a0%." : c >= 0.5 ? "Mais au-dessus de 50\u00a0% de charges, la banque refuse plus d'une fois sur deux." : c < 0.2 ? "Mais sous 20\u00a0% de charges, la banque refuse environ une fois sur neuf." : "C'est une probabilité possible.");
      }
      binaire(trace);
    },

    /* profil : probabilité de travailler selon la droite (1.2), coefficients produits par lineaire.py */
    profil(fig) {
      const W = 560, H = 120, svg = cadre(fig, W, H, "Probabilité de travailler prévue par la droite"), px = p => 14 + (p + 0.4) / 1.8 * (W - 28), B = [0.5855192, -0.2618105, 0.0130122, -0.0160908, 0.0379953, 0.0394924, -0.0034052, -0.000596312]; el("rect", { x: px(-0.4), y: 44, width: px(0) - px(-0.4), height: 34, class: "zone-hasard" }, svg); el("rect", { x: px(1), y: 44, width: px(1.4) - px(1), height: 34, class: "zone-hasard" }, svg); el("line", { x1: px(-0.4), x2: px(1.4), y1: 78, y2: 78, class: "axe" }, svg);
      for (const p of [0, 0.5, 1]) { el("line", { x1: px(p), x2: px(p), y1: 44, y2: 84, class: "axe" }, svg); txt(svg, px(p), 104, fr(100 * p, 0) + "\u00a0%", { "text-anchor": "middle" }); } txt(svg, px(-0.4), 26, "impossible"); txt(svg, px(1.4), 26, "impossible", { "text-anchor": "end" }); txt(svg, px(0.5), 26, "probabilité de travailler", { "text-anchor": "middle" });
      const A = el("circle", { r: 9, cy: 61, class: "cible" }, svg), d = commandes(fig), v = [0, 1, 35, 12, 8, 20], N = [["Enfants de moins de six ans", 0, 3, 1], ["Enfants de six ans ou plus", 0, 8, 1], ["Âge", 30, 60, 1], ["Années d'études", 5, 17, 1], ["Années d'expérience", 0, 45, 1], ["Autre revenu du ménage, milliers de dollars", 0, 96, 1]]; N.forEach(([t, a, b, s], i) => curseur(d, t, a, b, s, v[i], 0, x => { v[i] = x; trace(); })); const o = sortie(d);
      const calcul = w => B[0] + B[1] * w[0] + B[2] * w[1] + B[3] * w[2] + B[4] * w[3] + B[5] * w[4] + B[6] * w[5] + B[7] * w[4] ** 2;
      function trace() { const p = calcul(v), e = calcul([v[0] + 1, ...v.slice(1)]); A.setAttribute("cx", px(Math.max(-0.4, Math.min(1.4, p)))); o.textContent = `Probabilité prévue : ${fr(100 * p, 0)}\u00a0%. ` + (p < 0 || p > 1 ? "C'est impossible. La droite additionne les effets sans jamais s'arrêter." : `Avec un jeune enfant de plus : ${fr(100 * e, 0)}\u00a0%${e < 0 ? ", ce qui est impossible" : ""}. La droite retire toujours 26 points, quelle que soit la femme.`); }
      trace();
    },

    /* sommet : log-vraisemblance (2.6) d'un logit sur le crédit, courbe réglée à la main */
    sommet(fig) {
      const W = 560, H = 330, g = 46, svg = cadre(fig, W, H, "Refus de crédit selon les charges, et courbe logit"), px = v => g + v / 1.2 * (W - g - 14), py = p => 274 - p * 230; for (const p of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(p), y2: py(p), class: p ? "grille" : "axe" }, svg); txt(svg, g - 6, py(p) + 4, fr(100 * p, 0), { "text-anchor": "end" }); } for (const v of [0, 0.4, 0.8, 1.2]) txt(svg, px(v), 294, fr(v, 1), { "text-anchor": v === 1.2 ? "end" : "middle" }); txt(svg, 4, 24, "refus, en %"); txt(svg, W - 14, 318, "charges, en part du revenu", { "text-anchor": "end" });
      const C = el("path", { class: "courbe" }, svg), G = el("g", {}, svg), d = commandes(fig); let m = 0.9, c = 3; const S = curseur(d, "Charges qui donnent 50 % de refus", 0.4, 1.5, 0.01, 0.9, 2, v => { m = v; trace(); }), T = curseur(d, "Raideur de la courbe", 0, 15, 0.1, 3, 1, v => { c = v; trace(); }); bouton(d, "Aller au sommet", () => { m = 0.684584; c = 5.884498; S(m); T(c); trace(); }); const o = sortie(d); let best = -Infinity;
      function trace() {
        if (!window.BINAIRE) return; const [Y, X] = BINAIRE.credit; if (!G.childNodes.length) for (const [u, v] of [[0, 0.2], [0.2, 0.3], [0.3, 0.4], [0.4, 0.5], [0.5, 9]]) { const J = X.map((_, i) => i).filter(i => X[i] >= u && X[i] < v); el("circle", { cx: px(J.reduce((s, i) => s + X[i], 0) / J.length), cy: py(J.reduce((s, i) => s + Y[i], 0) / J.length), r: 6, class: "point" }, G); }
        let l = 0; X.forEach((x, i) => { const z = c * (x - m); l -= Math.log1p(Math.exp(Y[i] ? -z : z)); }); const nouveau = l > best + 0.05; best = Math.max(best, l); C.setAttribute("d", chemin(Array.from({ length: 121 }, (_, k) => [px(k / 100), py(1 / (1 + Math.exp(-c * (k / 100 - m))))])));
        o.textContent = `Log-vraisemblance : ${fr(l, 1)}. Votre meilleur essai : ${fr(best, 1)}. ` + (l > -830.2 ? "Vous êtes au sommet : aucune autre courbe logit ne rend ces réponses plus probables." : `Il manque ${fr(-830.094 - l, 1)} pour atteindre le sommet. ` + (nouveau ? "C'est mieux." : l < best - 0.05 ? "Vous vous éloignez." : ""));
      }
      binaire(trace);
    },

    /* cotes : effet d'un rapport de cotes sur une probabilité (2.5) */
    cotes(fig) {
      const W = 560, H = 350, g = 50, svg = cadre(fig, W, H, "Probabilité avant et après, pour un rapport de cotes constant"), k = 270, px = p => g + p * (W - g - 14), py = p => 24 + (1 - p) * k; for (const p of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(p), y2: py(p), class: p ? "grille" : "axe" }, svg); txt(svg, g - 6, py(p) + 5, fr(100 * p, 0), { "text-anchor": "end" }); txt(svg, px(p), 312, fr(100 * p, 0), { "text-anchor": p === 1 ? "end" : "middle" }); } txt(svg, W - 14, 338, "probabilité avant, en %", { "text-anchor": "end" }); txt(svg, g + 8, 40, "probabilité après, en %");
      el("line", { x1: px(0), y1: py(0), x2: px(1), y2: py(1), class: "reference" }, svg); const C = el("path", { class: "courbe" }, svg), E = el("line", { class: "droite" }, svg), A = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig), ap = (p, r) => p * r / (1 - p + p * r); let p = 0.9, r = 0.236;
      curseur(d, "Probabilité avant, en %", 1, 99, 1, 90, 0, v => { p = v / 100; trace(); }); const R = curseur(d, "Rapport de cotes", 0.05, 6, 0.01, 0.24, 2, v => { r = v; trace(); }); [["Un jeune enfant", 0.236], ["Un an d'études", 1.248], ["Cote doublée", 2]].forEach(([n, v]) => bouton(d, n, () => { r = v; R(v); trace(); })); const o = sortie(d);
      function trace() {
        const q = ap(p, r), e = 100 * (q - p); C.setAttribute("d", chemin(Array.from({ length: 101 }, (_, i) => [px(i / 100), py(ap(i / 100, r))]))); for (const [a, v] of [["x1", px(p)], ["x2", px(p)], ["y1", py(p)], ["y2", py(q)]]) E.setAttribute(a, v); A.setAttribute("cx", px(p)); A.setAttribute("cy", py(q));
        o.textContent = `Cote avant : ${fr(p / (1 - p), 2)} ; après : ${fr(p / (1 - p) * r, 2)}. La probabilité passe de ${fr(100 * p, 0)}\u00a0% à ${fr(100 * q, 0)}\u00a0%, soit ${fr(Math.abs(e), 0)} point${Math.abs(e) >= 1.5 ? "s" : ""} ${e < 0 ? "de moins" : "de plus"}. ` + (Math.abs(r - 1) < 0.005 ? "Un rapport de 1 ne change rien." : `La cote est multipliée par ${fr(r, 2)}, mais la probabilité seulement par ${fr(q / p, 2)}.`);
      }
      trace();
    },

    /* effetmoyen : effet de chaque femme (3.3), logit de l'activité, coefficients produits par effets.py */
    effetmoyen(fig) {
      const W = 560, H = 308, g = 44, svg = cadre(fig, W, H, "Effet d'un même changement pour chaque femme"), px = v => g + (v + 40) / 70 * (W - g - 14), B = [0.425452402, -1.44335411, 0.0601122098, -0.0880243737, 0.22117036, 0.205869536, -0.0213451722, -0.0031541042], G = el("g", {}, svg), M = el("line", { class: "droite" }, svg), T = txt(svg, 0, 24, "moyenne"); el("line", { x1: g, x2: W - 14, y1: 254, y2: 254, class: "axe" }, svg); for (const v of [-40, -20, 0, 20]) txt(svg, px(v), 274, fr(v, 0), { "text-anchor": "middle" }); txt(svg, W - 14, 294, "effet, en points", { "text-anchor": "end" });
      const d = commandes(fig), N = { enfant: ["Un premier jeune enfant", (j, e) => [[0, e], [1, e]]], etudes: ["Quatre ans d'études", (j, e) => [[j, e], [j, e + 4]]], age: ["Dix ans d'âge", (j, e, a) => [[j, e], [j, e, 10]]] }; let c = "enfant", m = 60; const L = Object.keys(N).map(k => [k, bouton(d, N[k][0], () => { c = k; trace(); })]); curseur(d, "Âge le plus élevé gardé, en ans", 32, 60, 1, 60, 0, v => { m = v; trace(); }); const o = sortie(d), F = z => 1 / (1 + Math.exp(-z));
      function trace() {
        L.forEach(([k, n]) => n.setAttribute("aria-pressed", k === c)); if (!window.BINAIRE) return; const [ge, ag, ex, re] = BINAIRE.femmes, et = BINAIRE.etudes[1], je = BINAIRE.enfants[1], e = []; ag.forEach((a, i) => { if (a > m) return; const p = ([j, s, plus = 0]) => F(B[0] + B[1] * j + B[2] * ge[i] + B[3] * (a + plus) + B[4] * s + B[5] * ex[i] + B[6] * re[i] + B[7] * ex[i] * ex[i]), [u, v] = N[c][1](je[i], et[i]); e.push(100 * (p(v) - p(u))); });
        const n = e.length, q = e.reduce((s, v) => s + v, 0) / n, h = new Array(28).fill(0); e.forEach(v => { h[Math.min(27, Math.max(0, Math.floor((v + 40) / 2.5)))]++; }); const mx = Math.max(...h); G.replaceChildren(); h.forEach((v, k) => { if (v) el("rect", { x: px(-40 + 2.5 * k) + 1, width: px(2.5) - px(0) - 2, y: 254 - v / mx * 210, height: v / mx * 210, class: "barres" }, G); }); for (const [a, v] of [["x1", px(q)], ["x2", px(q)], ["y1", 32], ["y2", 254]]) M.setAttribute(a, v); T.setAttribute("x", px(q)); T.setAttribute("text-anchor", "middle");
        o.textContent = `${N[c][0]} : ${fr(q, 1)} points en moyenne, pour ${fr(n, 0)} femmes. L'effet va de ${fr(Math.min(...e), 1)} à ${fr(Math.max(...e), 1)} points selon la femme. ` + (m < 60 ? "L'effet moyen change avec l'échantillon, alors que les coefficients sont les mêmes." : "");
      }
      binaire(trace); trace();
    },

    /* seuilcout : courbe ROC, seuil et coût des erreurs (3.8) à (3.10), logit du refus de crédit, coefficients produits par effets.py */
    seuilcout(fig) {
      const W = 560, H = 350, g = 50, svg = cadre(fig, W, H, "Refus repérés et fausses alertes selon le seuil"), px = p => g + p * (W - g - 14), py = p => 24 + (1 - p) * 270, B = [-5.91410761, 5.052126, 2.2950069, 1.80360194, 4.31620392]; for (const p of [0, 0.25, 0.5, 0.75, 1]) { el("line", { x1: g, x2: W - 14, y1: py(p), y2: py(p), class: p ? "grille" : "axe" }, svg); txt(svg, g - 6, py(p) + 5, fr(100 * p, 0), { "text-anchor": "end" }); txt(svg, px(p), 312, fr(100 * p, 0), { "text-anchor": p === 1 ? "end" : "middle" }); } txt(svg, g + 8, 40, "refus repérés, en %"); txt(svg, W - 14, 338, "fausses alertes, en % des dossiers acceptés", { "text-anchor": "end" });
      el("line", { x1: px(0), y1: py(0), x2: px(1), y2: py(1), class: "reference" }, svg); const C = el("path", { class: "courbe" }, svg), A = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig); let s = 0.5, k = 7, P = null; const S = curseur(d, "Seuil, en %", 2, 90, 0.5, 50, 1, v => { s = v / 100; trace(); }); curseur(d, "Un refus manqué coûte autant que ce nombre de fausses alertes", 1, 20, 1, 7, 0, v => { k = v; trace(); }); bouton(d, "Seuil de la formule", () => { s = 1 / (1 + k); S(100 * s); trace(); }); const o = sortie(d);
      function compte(t) { let u = 0, v = 0; for (const [y, p] of P) if (p > t) y ? u++ : v++; return [u, v]; }
      function trace() {
        if (!window.BINAIRE) return; if (!P) { const [Y, X] = BINAIRE.credit, [v, c, a] = BINAIRE.dossiers; P = Y.map((y, i) => [y, 1 / (1 + Math.exp(-(B[0] + B[1] * X[i] + B[2] * v[i] + B[3] * c[i] + B[4] * a[i])))]); let u = 0, w = 0; const pts = [[px(0), py(0)]]; [...P].sort((p, q) => q[1] - p[1]).forEach(([y], i) => { y ? u++ : w++; if (i % 8 === 7 || i < 40) pts.push([px(w / 2095), py(u / 285)]); }); pts.push([px(1), py(1)]); C.setAttribute("d", chemin(pts)); }
        const [u, w] = compte(s), z = k * (285 - u) + w; A.setAttribute("cx", px(w / 2095)); A.setAttribute("cy", py(u / 285)); o.textContent = `Seuil ${fr(100 * s, 1)}\u00a0% : ${fr(u, 0)} refus repérés sur 285, ${fr(w, 0)} fausses alertes. Bonnes réponses : ${fr(100 * (u + 2095 - w) / 2380, 1)}\u00a0%. Coût : ${fr(z, 0)}, contre ${fr(285 * k, 0)} sans modèle. ` + (z > 285 * k ? "Ce seuil fait pire que l'absence de modèle." : Math.abs(s - 1 / (1 + k)) < 0.003 ? "C'est le seuil de la formule (3.10)." : "");
      }
      binaire(trace);
    },

    /* troisniveaux : satisfaction cachée et deux seuils (4.1) et (4.2), logit ordonné du logement, coefficients produits par ordonnes.py */
    troisniveaux(fig) {
      const W = 560, H = 330, svg = cadre(fig, W, H, "Une satisfaction cachée, coupée par deux seuils en trois niveaux"), B = [0.566393738, 1.28881911, -0.572350002, -0.366186371, -1.091014659, 0.360284005, -0.496135138, 0.690708259], px = v => 14 + (v + 7) / 14 * (W - 28), F = z => 1 / (1 + Math.exp(-z)), dens = z => F(z) * F(-z), py = v => 276 - v * 860, Z = ["barres b2", "aire", "barres"].map(c => el("path", { class: c }, svg)), C = el("path", { class: "courbe" }, svg);
      el("line", { x1: 14, x2: W - 14, y1: 276, y2: 276, class: "axe" }, svg); for (const k of [6, 7]) el("line", { x1: px(B[k]), x2: px(B[k]), y1: 48, y2: 276, class: "reference" }, svg); const T = [["peu", px(-3.8)], ["moyen", px((B[6] + B[7]) / 2)], ["très", px(4)]].map(([n, x]) => { txt(svg, x, 20, n, { "text-anchor": "middle" }); return txt(svg, x, 40, "", { "text-anchor": "middle" }); }); txt(svg, W - 14, 306, "satisfaction cachée", { "text-anchor": "end" });
      const d = commandes(fig), L = ["Tour", "Appartement", "Atrium", "Terrasse"].map((n, k) => bouton(d, n, () => { ty = k; trace(); })); let ty = 3, inf = 1, con = 0, av = null; curseur(d, "Influence sur la gestion (1 faible, 2 moyenne, 3 forte)", 1, 3, 1, 1, 0, v => { inf = v; trace(); }); const K = bouton(d, "Contacts fréquents entre voisins", () => { con = 1 - con; trace(); }), o = sortie(d);
      function trace() {
        L.forEach((b, k) => b.setAttribute("aria-pressed", k === ty)); K.setAttribute("aria-pressed", !!con); const m = (inf > 1 ? B[inf - 2] : 0) + (ty ? B[1 + ty] : 0) + con * B[5], s = [-7, B[6], B[7], 7], P = [F(B[6] - m), F(B[7] - m) - F(B[6] - m), 1 - F(B[7] - m)], ligne = (a, b) => Array.from({ length: 81 }, (_, i) => { const v = a + (b - a) * i / 80; return [px(v), py(dens(v - m))]; });
        Z.forEach((z, j) => z.setAttribute("d", chemin([[px(s[j]), 276], ...ligne(s[j], s[j + 1]), [px(s[j + 1]), 276]]) + "Z")); C.setAttribute("d", chemin(ligne(-7, 7))); T.forEach((t, j) => { t.textContent = fr(100 * P[j], 0) + "\u00a0%"; });
        const e = av && P.map((p, j) => 100 * (p - av[j])), sg = v => (v < 0 ? "\u2212" : "+") + fr(Math.abs(v), 0); o.textContent = `Peu satisfait : ${fr(100 * P[0], 0)}\u00a0% ; moyen : ${fr(100 * P[1], 0)}\u00a0% ; très satisfait : ${fr(100 * P[2], 0)}\u00a0%. ` + (e && Math.abs(e[2]) > 0.05 ? `Votre dernier changement : ${sg(e[0])}, ${sg(e[1])} et ${sg(e[2])} points. ` : "") + "Les seuils ne bougent pas ; la courbe glisse."; av = P;
      }
      trace();
    },

    /* echelle : deux groupes de même moyenne, dispersion différente (4.9) */
    echelle(fig) {
      const W = 560, H = 320, svg = cadre(fig, W, H, "Deux villes de même satisfaction moyenne et de dispersion différente"), px = v => 14 + (v + 5) / 10 * (W - 28), py = v => 270 - v * 560, N = (v, s) => Math.exp(-v * v / (2 * s * s)) / (s * Math.sqrt(2 * Math.PI)), S = [0, 1].map(() => el("line", { y1: 46, y2: 270, class: "reference" }, svg)), A = el("path", { class: "courbe" }, svg), B = el("path", { class: "droite" }, svg); el("line", { x1: 14, x2: W - 14, y1: 270, y2: 270, class: "axe" }, svg); const T = ["peu", "moyen", "très"].map(n => txt(svg, 0, 32, n, { "text-anchor": "middle" })), LA = txt(svg, px(-1.1), 80, "ville A", { "text-anchor": "end" }), LB = txt(svg, 0, 0, "ville B", { "text-anchor": "start" }); txt(svg, W - 14, 300, "satisfaction cachée", { "text-anchor": "end" });
      /* aire de la loi normale par la méthode de Simpson */
      const Phi = z => { if (z < -8) return 0; if (z > 8) return 1; const n = 200, h = z / n; let s = N(0, 1) + N(z, 1); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * N(i * h, 1); return 0.5 + s * h / 3; }; let c = 1, e = 2; const d = commandes(fig), R = curseur(d, "Milieu des deux seuils (vers la droite : question exigeante)", -2, 2, 0.1, 1, 1, v => { c = v; trace(); }); curseur(d, "Dispersion de la ville B (ville A : 1)", 1, 3, 0.1, 2, 1, v => { e = v; trace(); }); [["Questionnaire exigeant", 1], ["Questionnaire facile", -1]].forEach(([n, v]) => bouton(d, n, () => { c = v; R(v); trace(); })); const o = sortie(d);
      function trace() {
        const k = [c - 0.5, c + 0.5], lig = s => Array.from({ length: 121 }, (_, i) => { const v = -5 + i / 12; return [px(v), py(N(v, s))]; }), P = s => [Phi(k[0] / s), 1 - Phi(k[1] / s)], a = P(1), b = P(e), note = p => 2 - p[0] + p[1], D = note(b) - note(a); A.setAttribute("d", chemin(lig(1))); B.setAttribute("d", chemin(lig(e))); S.forEach((l, j) => { l.setAttribute("x1", px(k[j])); l.setAttribute("x2", px(k[j])); }); [(px(k[0]) - 50), px(c), px(k[1]) + 50].forEach((x, j) => T[j].setAttribute("x", x)); LB.setAttribute("x", px(1.45 * e) + 8); LB.setAttribute("y", py(N(1.45 * e, e)) - 4);
        o.textContent = `Très satisfaits : ${fr(100 * a[1], 1)}\u00a0% dans A, ${fr(100 * b[1], 1)}\u00a0% dans B. Peu satisfaits : ${fr(100 * a[0], 1)}\u00a0% et ${fr(100 * b[0], 1)}\u00a0%. Note moyenne de 1 à 3 : ${fr(note(a), 2)} et ${fr(note(b), 2)}. ` + (Math.abs(D) < 0.005 ? "Les deux villes sont à égalité." : D > 0 ? "B paraît plus heureuse." : "A paraît plus heureuse.") + " La moyenne cachée est pourtant la même.";
      }
      trace();
    },

    /* busbleu : le bus rouge et le bus bleu, logit simple et logit emboîté (5.3) et (5.7) */
    busbleu(fig) {
      const W = 560, H = 330, svg = cadre(fig, W, H, "Part de la voiture et de chaque bus"), G = el("g", {}, svg), d = commandes(fig); let n = 2, l = 0.3, v = 0; curseur(d, "Nombre de bus identiques", 1, 6, 1, n, 0, x => { n = x; trace(); }); curseur(d, "λ du nid des bus (1 : logit simple)", 0.05, 1, 0.05, l, 2, x => { l = x; trace(); }); curseur(d, "Attrait de la voiture", -2, 2, 0.1, v, 1, x => { v = x; trace(); }); const o = sortie(d);
      function trace() {
        const b = Math.pow(n, l), c = Math.exp(v) / (Math.exp(v) + b), s = Math.exp(v) / (Math.exp(v) + n), B = [["voiture", c], ...Array.from({ length: n }, (_, i) => [`bus ${i + 1}`, (1 - c) / n])], h = 270 / B.length; G.replaceChildren(); B.forEach(([m, p], i) => { const y = 14 + i * h, w = p * (W - 160); el("rect", { x: 76, y, width: Math.max(1, w), height: h - 8, class: i ? "barres" : "barres b1" }, G); txt(G, 70, y + h / 2, m, { "text-anchor": "end" }); txt(G, 82 + w, y + h / 2, fr(100 * p, 0) + "\u00a0%"); }); el("line", { x1: 76, x2: 76, y1: 10, y2: 284, class: "axe" }, G); txt(G, W - 10, 312, "part de chaque choix", { "text-anchor": "end" });
        o.textContent = `Voiture : ${fr(100 * c, 1)}\u00a0%. Tous les bus : ${fr(100 * (1 - c), 1)}\u00a0%. Avec le logit simple, la voiture aurait ${fr(100 * s, 1)}\u00a0%. ` + (n === 1 ? "Avec un seul bus, les deux modèles sont d'accord." : l === 1 ? "Avec λ = 1, c'est le logit simple : chaque nouveau bus prend des clients à la voiture." : l <= 0.1 ? "Les bus sont presque la même chose : la voiture ne perd presque rien." : "Le nid limite la perte de la voiture.");
      }
      trace();
    },

    /* trainrapide : 210 voyages, logit conditionnel et logit emboîté, coefficients produits par choix.py */
    trainrapide(fig) {
      const W = 560, H = 310, M = ["avion", "train", "bus", "voiture"], C = [3.925904804, 3.871301304, 3.244442433, -5.747882418, -0.128289007, -0.24525666, 0.16475211], N = [0.784021607, 2.202936262, 1.867750734, -3.017186918, -0.095648397, -0.217534284, 0.18275057, 0.428565832], svg = cadre(fig, W, H, "Part de chaque moyen de transport, avant et après"), G = el("g", {}, svg), d = commandes(fig), sim = bouton(d, "Logit simple", () => { nid = false; trace(); }), emb = bouton(d, "Logit emboîté", () => { nid = true; trace(); }); let nid = true, h = -2, c = 0; curseur(d, "Durée du train, changement en heures", -4, 2, 0.5, h, 1, v => { h = v; trace(); }); curseur(d, "Prix du train, changement en dollars", -30, 30, 5, c, 0, v => { c = v; trace(); }); const o = sortie(d);
      function parts(dh, dc) {
        const b = nid ? N : C, s = [0, 0, 0, 0], [y, r, a, p, t] = BINAIRE.voyages; for (let i = 0; i < y.length; i++) { const v = M.map((_, j) => (j < 3 ? b[j] : 0) + b[3] * a[j][i] / 60 + b[4] * (p[j][i] + (j === 1 ? dc : 0)) / 10 + b[5] * (t[j][i] / 60 + (j === 1 ? dh : 0)) + (j ? 0 : b[6] * r[i] / 10)), l = nid ? b[7] : 1, m = Math.max(v[1], v[2], v[3]), e = v.slice(1).map(u => Math.exp((u - m) / l)), S = e[0] + e[1] + e[2], g = 1 / (1 + Math.exp(v[0] - m - l * Math.log(S))); s[0] += 1 - g; e.forEach((u, k) => { s[k + 1] += g * u / S; }); } return s.map(v => 100 * v / y.length);
      }
      function trace() {
        sim.setAttribute("aria-pressed", !nid); emb.setAttribute("aria-pressed", nid); if (!window.BINAIRE) return; const A = parts(0, 0), B = parts(h, c), k = (W - 150) / 80, E = B.map((v, j) => v - A[j]), sg = v => (v < -0.05 ? "\u2212" : v > 0.05 ? "+" : "") + fr(Math.abs(v), 1); G.replaceChildren(); M.forEach((m, j) => { const y = 16 + 62 * j; el("rect", { x: 76, y, width: B[j] * k, height: 40, class: j === 1 ? "barres b1" : "barres" }, G); el("line", { x1: 76 + A[j] * k, x2: 76 + A[j] * k, y1: y - 6, y2: y + 46, class: "reference" }, G); txt(G, 70, y + 26, m, { "text-anchor": "end" }); txt(G, 84 + Math.max(A[j], B[j]) * k, y + 26, `${fr(B[j], 0)}\u00a0% (${sg(E[j])})`); }); el("line", { x1: 76, x2: 76, y1: 8, y2: 254, class: "axe" }, G); txt(G, W - 10, 290, "trait : part avant le changement", { "text-anchor": "end" });
        const g = E[1], q = k => fr(-100 * E[k] / g, 0); o.textContent = (Math.abs(g) < 0.05 ? "Rien ne change pour le train. " : g > 0 ? `Le train gagne ${fr(g, 1)} points. Sur 100 nouveaux voyageurs, ${q(0)} viennent de l'avion, ${q(2)} du bus et ${q(3)} de la voiture. ` : `Le train perd ${fr(-g, 1)} points. Sur 100 voyageurs perdus, ${q(0)} vont vers l'avion, ${q(2)} vers le bus et ${q(3)} vers la voiture. `) + "Parts dans cet échantillon, pas dans le pays.";
      }
      binaire(trace);
    },

    /* prixtemps : qui paie pour gagner du temps (6.8) ; moyenne, dispersion et valeur du logit simple produites par gouts.py */
    prixtemps(fig) {
      const W = 560, H = 320, M = 14.242699, S = 16.263814, LS = 11.591076, svg = cadre(fig, W, H, "Loi de la valeur d'une heure et prix demandé"), px = v => 20 + (v + 40) / 110 * (W - 40), Z = el("path", { class: "aire" }, svg), C = el("path", { class: "courbe" }, svg), P = el("line", { y1: 34, y2: 262, class: "reference" }, svg), T = txt(svg, 0, 24, ""); el("line", { x1: 20, x2: W - 20, y1: 262, y2: 262, class: "axe" }, svg); [-30, 0, 30, 60].forEach(v => txt(svg, px(v), 282, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 20, 306, "valeur d'une heure, florins", { "text-anchor": "end" });
      const Phi = z => { if (z < -8) return 0; if (z > 8) return 1; const n = 200, h = z / n, g = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); let s = g(0) + g(z); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * g(i * h); return 0.5 + s * h / 3; }; let mn = 30, p = 15, s = S; const d = commandes(fig); curseur(d, "Minutes gagnées", 10, 90, 5, mn, 0, v => { mn = v; trace(); }); curseur(d, "Supplément de prix, en florins", 0, 40, 1, p, 0, v => { p = v; trace(); }); const R = curseur(d, "Dispersion des goûts", 2, 25, 0.1, Math.round(10 * S) / 10, 1, v => { s = v; trace(); }); bouton(d, "Dispersion estimée", () => { s = S; R(Math.round(10 * S) / 10); trace(); }); const o = sortie(d);
      function trace() {
        const w = 60 * p / mn, py = v => 262 - 215 * Math.min(1, 12 / s) * Math.exp(-((v - M) ** 2) / (2 * s * s)), lig = (a, b) => Array.from({ length: 121 }, (_, i) => { const v = a + (b - a) * i / 120; return [px(v), py(v)]; }), c = Math.min(70, Math.max(-40, w)), part = 1 - Phi((w - M) / s); C.setAttribute("d", chemin(lig(-40, 70))); Z.setAttribute("d", chemin([[px(c), 262], ...lig(c, 70), [px(70), 262]]) + "Z"); P.setAttribute("x1", px(c)); P.setAttribute("x2", px(c)); T.textContent = `prix demandé : ${fr(w, 0)}`; T.setAttribute("x", px(c)); T.setAttribute("text-anchor", c > 45 ? "end" : c < -15 ? "start" : "middle");
        o.textContent = `${fr(p, 0)} florins pour ${fr(mn, 0)} minutes, soit ${fr(w, 0)} florins l'heure. Part des voyageurs qui y gagnent : ${fr(100 * part, 0)}\u00a0%. Avec une seule valeur pour tous (${fr(LS, 1)}), le logit simple dit : ${w < LS ? "le voyageur moyen accepte" : "le voyageur moyen refuse"}.`;
      }
      trace();
    },

    /* nbtirages : probabilité (6.6) par la méthode GHK, tirages de Halton ou tirages au hasard ; valeur exacte de la proposition 1 */
    nbtirages(fig) {
      const W = 560, H = 330, N = 512, svg = cadre(fig, W, H, "Part de la voiture selon le nombre de tirages"), px = r => 62 + Math.log2(r) / 9 * (W - 82), y0 = 0.25, y1 = 0.6, py = v => 280 - (Math.min(y1, Math.max(y0, v)) - y0) / (y1 - y0) * 250; [0.3, 0.4, 0.5, 0.6].forEach(v => { el("line", { x1: 62, x2: W - 20, y1: py(v), y2: py(v), class: "grille" }, svg); txt(svg, 54, py(v) + 5, fr(100 * v, 0) + "\u00a0%", { "text-anchor": "end" }); }); el("line", { x1: 62, x2: W - 20, y1: 280, y2: 280, class: "axe" }, svg); [1, 8, 64, 512].forEach(r => txt(svg, px(r), 300, fr(r, 0), { "text-anchor": "middle" })); txt(svg, W - 20, 322, "nombre de tirages", { "text-anchor": "end" });
      const E = el("line", { x1: 62, x2: W - 20, class: "reference" }, svg), A = el("path", { class: "droite" }, svg), C = el("path", { class: "courbe" }, svg), G = el("circle", { r: 5, class: "point" }, svg); let rho = 0.8, R = 64, g = 20270306;
      const Phi = z => { if (z < -8) return 0; if (z > 8) return 1; const n = 60, h = z / n, q = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); let s = q(0) + q(z); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * q(i * h); return 0.5 + s * h / 3; };
      /* inverse de la loi normale par la méthode de Newton, pour u inférieur à un demi */
      const Inv = u => { let z = 0; for (let i = 0; i < 60; i++) { const s = (Phi(z) - u) / (Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI)), k = Math.max(-1, Math.min(1, s)); z -= k; if (Math.abs(k) < 1e-10) break; } return z; }, halton = i => { let f = 1, x = 0; while (i > 0) { f /= 2; x += f * (i % 2); i = Math.floor(i / 2); } return x; }, hasard = () => { const v = []; for (let i = 0; i < N; i++) { g = Number((BigInt(g) * 1664525n + 1013904223n) % 4294967296n); v.push(Inv((g + 0.5) / 4294967296 / 2)); } return v; }, HA = Array.from({ length: N }, (_, i) => Inv(halton(i + 1) / 2)); let AL = hasard();
      const suite = e => { const a = (1 + rho) / Math.SQRT2, b = Math.sqrt(2 - a * a); let s = 0; return e.map((v, i) => { s += 0.5 * Phi(-a * v / b); return s / (i + 1); }); };
      const d = commandes(fig); curseur(d, "Nombre de tirages, puissance de 2", 0, 9, 1, 6, 0, v => { R = 2 ** v; trace(); }); curseur(d, "Corrélation entre les deux bus", 0, 0.95, 0.05, rho, 2, v => { rho = v; trace(); }); bouton(d, "Autres tirages au hasard", () => { AL = hasard(); trace(); }); const o = sortie(d);
      function trace() { const x = 0.25 + Math.asin((1 + rho) / 2) / (2 * Math.PI), h = suite(HA), a = suite(AL), t = v => chemin(v.map((p, i) => [px(i + 1), py(p)])); E.setAttribute("y1", py(x)); E.setAttribute("y2", py(x)); C.setAttribute("d", t(h)); A.setAttribute("d", t(a)); G.setAttribute("cx", px(R)); G.setAttribute("cy", py(h[R - 1])); o.textContent = `Vraie part de la voiture : ${fr(100 * x, 2)}\u00a0%. Avec ${fr(R, 0)} tirage${R > 1 ? "s" : ""}, Halton donne ${fr(100 * h[R - 1], 2)}\u00a0% et le hasard ${fr(100 * a[R - 1], 2)}\u00a0%.`; }
      trace();
    },

    /* surdispersion : loi binomiale négative (7.7) et visites observées, chapitre 7 ; effectifs de 0 à 20 visites sur 4 406 personnes */
    surdispersion(fig) {
      const W = 560, H = 310, O = [683, 481, 428, 420, 383, 338, 268, 217, 188, 171, 128, 115, 86, 73, 76, 53, 47, 48, 30, 24, 16], N = 4406, svg = cadre(fig, W, H, "Part des personnes selon le nombre de visites"), px = k => 58 + k * (W - 82) / 20.6 + 6, py = p => 262 - Math.min(0.24, p) / 0.24 * 232; [0, 0.1, 0.2].forEach(v => { el("line", { x1: 50, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, svg); txt(svg, 44, py(v) + 5, fr(100 * v, 0) + "\u00a0%", { "text-anchor": "end" }); }); O.forEach((n, k) => { el("rect", { x: px(k) - 8, width: 16, y: py(n / N), height: 262 - py(n / N), class: "zone-hasard" }, svg); if (k % 5 === 0) txt(svg, px(k), 282, fr(k, 0), { "text-anchor": "middle" }); }); txt(svg, W - 14, 304, "nombre de visites", { "text-anchor": "end" });
      const C = el("path", { class: "courbe" }, svg), G = O.map(() => el("circle", { r: 4, class: "point" }, svg)); let m = 5.8, a = 0; const d = commandes(fig), M = curseur(d, "Moyenne", 1, 10, 0.1, m, 1, v => { m = v; trace(); }), A = curseur(d, "Dispersion en plus, alpha", 0, 2, 0.05, a, 2, v => { a = v; trace(); }); bouton(d, "Poisson", () => { a = 0; A(0); trace(); }); bouton(d, "Valeurs estimées", () => { m = 5.8; a = 1; M(5.8); A(1); trace(); }); const o = sortie(d);
      function trace() {
        const P = [a > 0 ? Math.exp(-Math.log(1 + a * m) / a) : Math.exp(-m)]; for (let k = 1; k <= 20; k++) P.push(P[k - 1] * m * (1 + a * (k - 1)) / (1 + a * m) / k); C.setAttribute("d", chemin(P.map((p, k) => [px(k), py(p)]))); G.forEach((c, k) => { c.setAttribute("cx", px(k)); c.setAttribute("cy", py(P[k])); }); const z = 100 * P[0];
        o.textContent = `Zéros prévus : ${fr(z, 1)}\u00a0% ; observés : 15,5\u00a0%. Variance prévue : ${fr(m + a * m * m, 1)} ; observée : 45,7. ` + (P[0] < 0.1 ? "Pas assez de zéros." : P[0] > 0.21 ? "Trop de zéros." : "Les zéros sont bien prévus, sans groupe spécial.");
      }
      trace();
    },

    /* partenaires : ventes observées et prévues par le PPML avec effets de pays, calculées par comptages.py ; 40 premiers acheteurs de six pays */
    partenaires(fig) {
      const NOMS = {"ARG":"Argentine","AUS":"Australie","AUT":"Autriche","BEL":"Belgique","BRA":"Brésil","CAN":"Canada","CHE":"Suisse","CHN":"Chine","CZE":"Tchéquie","DEU":"Allemagne","DNK":"Danemark","DZA":"Algérie","EGY":"Égypte","ESP":"Espagne","FIN":"Finlande","FRA":"France","GBR":"Royaume-Uni","GRC":"Grèce","HKG":"Hong Kong","HUN":"Hongrie","IDN":"Indonésie","IND":"Inde","IRL":"Irlande","IRN":"Iran","ITA":"Italie","JOR":"Jordanie","JPN":"Japon","KAZ":"Kazakhstan","KOR":"Corée du Sud","LBN":"Liban","LBY":"Libye","MAR":"Maroc","MEX":"Mexique","MYS":"Malaisie","NLD":"Pays-Bas","NOR":"Norvège","NZL":"Nouvelle-Zélande","PAK":"Pakistan","PHL":"Philippines","POL":"Pologne","PRT":"Portugal","ROM":"Roumanie","RUS":"Russie","SDN":"Soudan","SGP":"Singapour","SVK":"Slovaquie","SWE":"Suède","SYR":"Syrie","THA":"Thaïlande","TUN":"Tunisie","TUR":"Turquie","UKR":"Ukraine","USA":"États-Unis","VNM":"Viêt Nam","YEM":"Yémen","ZAF":"Afrique du Sud"}, D = {"DZA":[147,54,58518,"USA,16090,6657 ITA,10040,5327 ESP,5763,6204 FRA,5178,6149 DEU,1416,5729 CAN,4802,911.6 GBR,1761,3545 BEL,2538,1816 BRA,2174,437.5 NLD,2017,2129 TUR,1864,680.7 CHN,140.2,1600 PRT,1115,1011 JPN,126.1,950.8 AUT,149.7,794.3 CHE,103.9,752.3 RUS,0.3374,710.6 SWE,19.36,684.4 MAR,435.8,671.8 POL,0.0264,670.9 GRC,188.4,610.8 HUN,0.08,509.4 IRL,39.71,509.3 KOR,505.1,363.3 EGY,469.4,347.1 CZE,10.43,462.5 MEX,89.53,457.6 HKG,2.436,447.3 FIN,61.39,410.4 AUS,392.3,293.2 DNK,0.0355,388.6 TUN,170.2,377.6 IND,15.8,326.2 THA,308.9,200 SGP,0.1655,272.1 ROM,0.0157,268.9 ZAF,2.967,257.3 SVK,0,254 UKR,6.21,246.7 NOR,0.5605,234.2"],"MAR":[151,19,14107,"ESP,3003,1463 FRA,2986,1197 USA,559.1,2793 DEU,519.9,1154 ITA,680.8,851.5 GBR,699.9,808.4 IND,589.8,74.91 BEL,453.9,378.6 NLD,276.1,448.9 PRT,91.36,393.8 CHN,359.5,379.9 BRA,364.3,122.4 SGP,296.9,64.63 CAN,164.7,247.4 RUS,229.8,156.2 JPN,196.3,229.5 CHE,134.8,212.5 TUR,173.9,204.9 HKG,199.1,106.1 PAK,190.5,14.61 DZA,68.43,171.8 MEX,161.8,124.4 SWE,10.53,149 AUT,40.46,147.4 POL,56.28,134 IRL,15.45,124.8 GRC,48.61,109.3 NZL,106.8,13.52 HUN,2.658,94.96 FIN,16.4,90.18 CZE,3.254,89.35 KOR,78.37,86.99 DNK,7.586,82.92 NOR,50.01,81.14 TUN,74.25,30.27 AUS,40.98,71.62 EGY,30.98,69.16 THA,66.46,47.14 ZAF,7.392,64.41 ARG,63.41,28.63"],"TUN":[157,27,12385,"FRA,3772,1190 ITA,2656,1449 USA,524.3,1324 DEU,1127,1245 ESP,799.9,887.1 GBR,297.2,691 LBY,641.6,68.85 BEL,449.2,369.6 NLD,245.3,438.9 CHN,50.52,348.8 TUR,150.1,272.8 CHE,22.84,249.8 DZA,248.3,128.2 JPN,74.44,204.7 AUT,93.38,191.4 CAN,65.65,181 GRC,23.28,177.7 RUS,10.72,161.4 POL,26.84,156.5 MAR,154.1,40.19 PRT,35.35,152.2 SWE,25.39,148.9 IND,132.8,73.41 HUN,4.024,127.6 CZE,6.996,108 HKG,6.015,97.84 IRL,13.79,96.68 BRA,91.56,87.04 MEX,0,91.41 FIN,2.615,90.54 DNK,7.449,83.82 KOR,13.32,78.71 NOR,24.02,76.34 ROM,13.59,69.14 EGY,65.26,58.53 AUS,6.302,63.23 SVK,4.495,61.96 UKR,0.6797,59.74 SGP,23.09,59.71 ZAF,13.14,55.03"],"EGY":[159,23,18478,"ITA,2746,1356 USA,2574,2429 ESP,1966,871 DEU,948.1,1716 GBR,1250,928.7 FRA,1222,1023 SYR,1168,109.9 CHN,216.8,849.1 TUR,392.5,605.3 NLD,392.5,590.7 BEL,499.1,373.5 JPN,452.9,477.7 SDN,456.6,100.9 JOR,454.9,106.6 KOR,407.5,187.1 GRC,221.8,398.3 RUS,131.6,378.1 AUT,13.82,262.6 POL,24.09,260.3 CAN,135.7,257.8 SWE,16.1,254.2 IND,249.2,209.7 HKG,87.7,244.1 HUN,8.263,198.5 MAR,198.2,67.74 PRT,114.6,173.6 FIN,9.247,171.3 MEX,84.13,170.7 BRA,41.5,165.2 CZE,8.152,158.6 PAK,154.2,43.64 SGP,84.39,153.5 AUS,14.04,152.5 ROM,152.2,140.5 LBN,148.4,93.7 IRN,33.12,147.8 CHE,27.13,142.3 UKR,45.81,141.3 YEM,137.2,25.93 IRL,33.9,133.2"],"FRA":[164,1,523899,"DEU,84770,92470 ESP,52420,43520 ITA,48460,51920 GBR,45220,48670 USA,38090,45390 BEL,39520,38500 NLD,21940,26350 CHE,14340,25810 CHN,11300,10890 POL,9603,6340 JPN,8972,6519 TUR,7236,6801 SWE,6942,6676 PRT,6735,4916 AUT,5091,6617 RUS,6524,5367 CAN,5034,6343 DZA,5544,2330 SGP,5374,1746 IRL,3747,4908 CZE,4337,4755 MEX,2928,4694 GRC,4541,3102 MAR,4408,1774 HUN,3720,4398 DNK,4016,4248 TUN,4130,1328 KOR,3988,2487 HKG,3697,2979 IND,3646,2100 NOR,2528,3596 AUS,3510,1864 BRA,3506,2568 ROM,3351,3103 FIN,2636,3047 IRN,2624,1120 ZAF,2547,2249 SVK,1536,2295 MYS,2102,1180 UKR,1096,1872"],"CHN":[165,0,1204395,"USA,305800,206500 HKG,171000,163100 JPN,118400,157400 KOR,49010,88310 DEU,54450,43610 NLD,39010,15880 RUS,17410,34270 CAN,33480,21280 SGP,27240,31590 IND,16050,31220 GBR,28770,26650 MEX,26880,15240 ITA,22580,25930 FRA,19920,24860 MYS,15890,22020 THA,13800,21660 AUS,21060,20950 ESP,15250,20810 BEL,12840,9813 IDN,10400,12700 TUR,9657,11550 PHL,6312,11530 VNM,8215,10740 BRA,8788,9253 SWE,4921,7901 ZAF,7495,7227 ROM,6693,3889 POL,4497,6340 KAZ,5227,5874 FIN,5454,5808 AUT,3138,5694 IRN,4927,5464 HUN,5423,4047 PAK,4665,5276 CHE,3136,5046 UKR,4095,4847 GRC,2398,4703 PRT,1496,4525 DNK,4317,3746 IRL,4309,4044"]}, V = { DZA: "l'Algérie", MAR: "le Maroc", TUN: "la Tunisie", EGY: "l'Égypte", FRA: "la France", CHN: "la Chine" };
      const W = 560, H = 390, svg = cadre(fig, W, H, "Ventes observées et ventes prévues"), g = 66, L = v => (Math.log10(Math.max(v, 1)) - 0) / 5.6, px = v => g + 8 + L(v) * (W - g - 24), py = v => 332 - L(v) * 300; [1, 10, 100, 1000, 10000, 100000].forEach(v => { el("line", { x1: g, x2: W - 14, y1: py(v), y2: py(v), class: "grille" }, svg); txt(svg, g - 6, py(v) + 5, fr(v, 0), { "text-anchor": "end" }); if (v > 1 && v < 1e5) txt(svg, px(v), 354, fr(v, 0), { "text-anchor": "middle" }); }); el("line", { x1: px(1), y1: py(1), x2: px(4e5), y2: py(4e5), class: "reference" }, svg); txt(svg, g, 18, "observé, millions de dollars"); txt(svg, W - 14, 382, "prévu", { "text-anchor": "end" });
      const G = el("g", {}, svg), T = txt(svg, 0, 0, "", { class: "etiquette" }); let q = "DZA", r = 1, P = []; const d = commandes(fig), l = document.createElement("label"), s = document.createElement("span"), e = document.createElement("select"); l.className = "champ"; s.textContent = "Pays vendeur"; Object.keys(V).forEach(k => { const c = document.createElement("option"); c.value = k; c.textContent = NOMS[k]; e.append(c); }); l.append(s, e); d.append(l); const R = curseur(d, "Acheteur, du plus grand au plus petit", 1, 40, 1, 1, 0, v => { r = v; montre(); }); e.addEventListener("change", () => { q = e.value; r = 1; R(1); lit(); }); const o = sortie(d);
      function lit() { P = D[q][3].split(" ").map(t => { const [c, a, b] = t.split(","); return { c, y: +a, m: +b }; }); G.replaceChildren(); P.forEach((p, i) => { p.e = el("circle", { cx: px(p.m), cy: py(p.y), r: 5, class: "point" }, G); p.e.addEventListener("click", () => { r = i + 1; R(r); montre(); }); }); montre(); }
      function montre() {
        P.forEach((p, i) => { p.e.setAttribute("class", i === r - 1 ? "point-est" : "point"); p.e.setAttribute("r", i === r - 1 ? 8 : 5); }); const p = P[r - 1], x = px(p.m), f = p.y / p.m, v = z => fr(z, z && z < 10 ? 1 : 0); T.textContent = NOMS[p.c]; T.setAttribute("x", x > 400 ? x - 14 : x + 14); T.setAttribute("text-anchor", x > 400 ? "end" : "start"); T.setAttribute("y", py(p.y) + (f > 1 ? -10 : 22)); const maj = V[q][0].toUpperCase() + V[q].slice(1);
        o.textContent = `${NOMS[p.c]} : ${v(p.y)} observés, ${v(p.m)} prévus, en millions de dollars. ` + (p.y === 0 ? "Aucune vente déclarée. " : f > 1.25 ? `C'est ${fr(f, 1)} fois la prévision. ` : f < 0.8 ? `C'est ${fr(100 * f, 0)}\u00a0% de la prévision. ` : "La prévision est proche. ") + `${maj} vend pour ${fr(D[q][2] / 1000, 1)} milliards en tout, comme le modèle. ` + (D[q][1] ? `Flux nuls : ${fr(D[q][1], 0)} sur ${fr(D[q][0], 0)}.` : `Aucun des ${fr(D[q][0], 0)} flux n'est nul.`);
      }
      lit();
    },

    /* deuxreponses : probabilités des quatre cas (8.5) pour deux réponses par oui ou non ; intégrale (8.6) par la règle de Simpson */
    deuxreponses(fig) {
      const W = 560, H = 330, g = 40, L = 440, T = 30, B = 250, svg = cadre(fig, W, H, "Quatre cas pour deux réponses"), R = [0, 1, 2, 3].map(i => el("rect", { class: i % 3 ? "zone-hasard" : "barre-acf" }, svg)), X = R.map(() => txt(svg, 0, 0, "", { "text-anchor": "middle" })), I = el("line", { x1: g, x2: g + L, class: "reference" }, svg); txt(svg, g, 20, "seconde réponse : oui en haut, non en bas"); const bas = [0, 1].map(() => txt(svg, 0, B + T + 22, "", { "text-anchor": "middle" }));
      const Phi = z => { if (z < -8) return 0; if (z > 8) return 1; const n = 100, h = z / n, q = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); let s = q(0) + q(z); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * q(i * h); return 0.5 + s * h / 3; }, Inv = p => { let a = -8, b = 8; for (let i = 0; i < 60; i++) { const m = (a + b) / 2; if (Phi(m) < p) a = m; else b = m; } return (a + b) / 2; }, Phi2 = (a, b, r) => { const t = Math.asin(r), n = 80, q = x => Math.exp(-(a * a + b * b - 2 * a * b * Math.sin(x)) / (2 * Math.cos(x) ** 2)); let s = q(0) + q(t); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * q(t * i / n); return Phi(a) * Phi(b) + s * t / n / 3 / (2 * Math.PI); };
      let p = 0.5, q = 0.5, r = 0.5; const d = commandes(fig); curseur(d, "Oui à la première, en %", 10, 90, 5, 50, 0, v => { p = v / 100; trace(); }); curseur(d, "Oui à la seconde, en %", 10, 90, 5, 50, 0, v => { q = v / 100; trace(); }); curseur(d, "Lien rho", -0.95, 0.95, 0.05, r, 2, v => { r = v; trace(); }); const o = sortie(d), pc = x => fr(100 * x, 0) + "\u00a0%";
      function trace() {
        const c = Phi2(Inv(p), Inv(q), r), P = [c, q - c, p - c, 1 - p - q + c], x = [g, g + p * L], w = [p * L, (1 - p) * L], h = [c / p * B, (q - c) / (1 - p) * B];
        [0, 1].forEach(j => { [[j, T, h[j]], [j + 2, T + h[j], B - h[j]]].forEach(([k, y, z]) => { R[k].setAttribute("x", x[j] + 1); R[k].setAttribute("width", Math.max(0, w[j] - 2)); R[k].setAttribute("y", y + 1); R[k].setAttribute("height", Math.max(0, z - 2)); X[k].setAttribute("x", x[j] + w[j] / 2); X[k].setAttribute("y", y + z / 2 + 5); X[k].textContent = z > 22 ? pc(P[k]) : ""; X[k].setAttribute("class", k % 3 ? "" : "sur-barre"); }); bas[j].setAttribute("x", x[j] + w[j] / 2); bas[j].textContent = w[j] > 90 ? (j ? "première : non" : "première : oui") : j ? "non" : "oui"; }); I.setAttribute("y1", T + q * B); I.setAttribute("y2", T + q * B);
        o.textContent = `Oui deux fois : ${fr(100 * c, 1)}\u00a0%, contre ${fr(100 * p * q, 1)}\u00a0% sans lien. Oui à la seconde : ${pc(c / p)} chez ceux qui disent oui à la première, ${pc((q - c) / (1 - p))} chez les autres.`;
      }
      trace();
    },

    /* causechoisie : modèle récursif (8.7) sans autre variable, instrument à deux valeurs ; écart simple, effet avec l'instrument (8.9) et vrai effet moyen (8.8), calculés dans la population */
    causechoisie(fig) {
      const W = 560, H = 250, svg = cadre(fig, W, H, "Trois réponses à la même question, en points"), g = 170, px = v => g + (Math.max(-90, Math.min(90, v)) + 90) / 180 * (W - g - 20), N = ["vrai effet moyen", "écart simple", "avec l'instrument"], Y = [52, 112, 172]; [-80, -40, 0, 40, 80].forEach(v => { el("line", { x1: px(v), x2: px(v), y1: 24, y2: 200, class: v ? "grille" : "axe" }, svg); txt(svg, px(v), 222, fr(v, 0), { "text-anchor": "middle" }); }); N.forEach((n, i) => txt(svg, g - 12, Y[i] + 5, n, { "text-anchor": "end" })); const S = el("line", { y1: Y[2], y2: Y[2], class: "courbe" }, svg), P = [0, 1, 2].map(i => el("circle", { cy: Y[i], r: 8, class: i === 1 ? "point-est" : "point" }, svg));
      const Phi = z => { if (z < -8) return 0; if (z > 8) return 1; const n = 100, h = z / n, q = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); let s = q(0) + q(z); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * q(i * h); return 0.5 + s * h / 3; }, Inv = p => { let a = -8, b = 8; for (let i = 0; i < 60; i++) { const m = (a + b) / 2; if (Phi(m) < p) a = m; else b = m; } return (a + b) / 2; }, Phi2 = (a, b, r) => { const t = Math.asin(r), n = 80, q = x => Math.exp(-(a * a + b * b - 2 * a * b * Math.sin(x)) / (2 * Math.cos(x) ** 2)); let s = q(0) + q(t); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * q(t * i / n); return Phi(a) * Phi(b) + s * t / n / 3 / (2 * Math.PI); };
      let e = -15, r = 0.5, f = 30; const d = commandes(fig); curseur(d, "Vrai effet moyen, en points", -40, 40, 5, e, 0, v => { e = v; trace(); }); curseur(d, "Lien caché rho", -0.9, 0.9, 0.1, r, 1, v => { r = v; trace(); }); curseur(d, "Force de l'instrument, en points", 5, 60, 5, f, 0, v => { f = v; trace(); }); const o = sortie(d);
      function trace() {
        const a = Inv(0.5 + e / 200), b = Inv(0.5 + f / 200), y1 = (Phi2(a, b, r) + Phi2(a, -b, r)), y0 = 2 * Phi(-a) - Phi2(-a, b, r) - Phi2(-a, -b, r), naif = 100 * (y1 - y0), loc = 100 * (Phi2(a, b, r) - Phi2(a, -b, r) - Phi2(-a, b, r) + Phi2(-a, -b, r)) / (f / 100), et = 100 * 2 * 0.5 / Math.sqrt(1000) / (f / 100); [e, naif, loc].forEach((v, i) => P[i].setAttribute("cx", px(v))); S.setAttribute("x1", px(loc - 1.96 * et)); S.setAttribute("x2", px(loc + 1.96 * et)); const sg = v => (v > 0.5 ? "+" : "") + fr(Math.abs(v) < 0.5 ? 0 : v, 0);
        o.textContent = `Vrai effet : ${sg(e)}. Écart simple : ${sg(naif)}. Avec l'instrument : ${sg(loc)}, à ${fr(1.96 * et, 0)} points près avec 1 000 personnes. ` + (Math.abs(naif - e) < 3 ? "L'écart simple est bon." : naif * e < 0 ? "L'écart simple a le mauvais signe." : "L'écart simple se trompe.") + (1.96 * et > 25 ? " L'instrument est faible : l'intervalle est très large." : "");
      }
      trace();
    },

    /* wilayaspme : créations d'entreprises pour 10 000 habitants (recensement de 2008), 48 wilayas, d'après manuels/g-bin/donnees/pme.csv ; années 2015, 2016 et 2018 absentes */
    wilayaspme(fig) {
      const Y = [2003,2004,2005,2006,2007,2008,2009,2010,2011,2012,2013,2014,2017,2019,2020,2021,2022], D = {"Adrar":[399714,209,180,179,286,194,211,266,229,207,331,301,316,244,260,106,233,275],"Chlef":[1002088,486,413,441,530,462,556,691,572,568,658,857,793,583,588,361,562,636],"Laghouat":[455602,309,294,234,254,220,293,305,276,267,317,666,349,234,205,137,153,260],"Oum El Bouaghi":[621612,209,174,181,254,224,377,423,392,360,366,543,425,463,367,259,499,414],"Batna":[1119791,520,438,560,856,749,893,877,751,773,819,840,954,1008,1136,855,795,1016],"Béjaïa":[912577,856,1014,1181,1198,1346,1481,1598,1448,1392,1588,2283,1888,1715,1304,1034,1291,1673],"Biskra":[721356,398,335,307,368,351,396,445,334,311,361,424,409,337,407,267,316,431],"Béchar":[270061,254,198,179,232,245,296,306,269,248,251,466,264,209,128,35,177,252],"Blida":[1002937,690,695,608,682,779,827,965,828,882,1087,1465,1429,1306,1167,784,1128,1476],"Bouira":[695583,372,389,454,633,567,580,764,737,678,749,1071,982,960,741,410,677,1019],"Tamanrasset":[176637,136,79,108,181,205,178,143,159,117,177,222,234,101,119,98,104,135],"Tébessa":[648703,283,210,193,350,286,349,320,330,266,253,382,417,413,252,216,286,470],"Tlemcen":[949135,515,321,440,533,617,638,736,628,577,690,941,989,1222,714,555,626,1152],"Tiaret":[846823,332,248,178,295,373,309,325,338,321,298,257,530,311,275,220,295,406],"Tizi Ouzou":[1127607,1028,1037,1218,1295,1624,1745,1900,1873,1695,1669,2324,2469,2380,1488,1018,1392,1810],"Alger":[2988145,2494,2400,2655,2699,2518,2805,2954,2451,2495,2857,4194,3677,3142,3066,1769,2927,3903],"Djelfa":[1092184,351,283,410,341,292,381,428,374,299,482,508,663,401,352,98,303,404],"Jijel":[636948,368,340,422,485,557,536,625,656,581,766,821,841,790,454,290,440,409],"Sétif":[1489979,889,789,901,972,1186,1279,1373,1319,1157,1642,1789,1549,1624,1293,949,1538,1763],"Saïda":[330641,186,125,120,196,199,255,229,267,160,173,314,221,217,174,155,176,275],"Skikda":[898680,401,445,414,517,633,769,704,744,639,623,797,750,725,588,396,483,839],"Sidi Bel Abbes":[604744,425,370,321,401,340,482,533,546,474,550,638,716,480,387,320,377,742],"Annaba":[609499,514,420,452,560,529,527,637,582,527,615,779,632,698,545,399,486,1134],"Guelma":[482430,267,202,244,311,293,348,402,414,361,475,592,550,420,395,130,252,354],"Constantine":[938475,687,611,678,981,931,1099,869,866,866,955,1213,1339,966,919,581,689,1443],"Médéa":[819932,348,306,396,491,528,596,613,588,486,626,661,647,712,378,296,434,503],"Mostaganem":[737118,419,332,305,451,447,389,470,385,441,458,674,751,523,423,345,406,514],"M'Sila":[990591,349,345,383,403,384,459,548,457,460,551,732,1081,758,594,494,761,854],"Mascara":[784073,288,206,239,217,198,254,276,336,403,575,775,880,508,414,273,374,481],"Ouargla":[558558,367,395,445,509,455,553,631,592,571,528,509,606,498,436,229,449,440],"Oran":[1454078,994,774,1047,1093,1202,1348,1474,1420,1324,1569,2112,2509,1991,1556,1207,1713,2322],"El Bayadh":[228624,154,94,125,118,108,153,140,192,152,101,140,239,168,114,0,96,110],"Illizi":[52333,106,98,117,108,100,124,152,102,82,102,142,129,76,64,64,70,122],"Bordj Bou Arreridj":[628475,445,452,419,606,593,678,633,485,540,794,887,888,860,655,512,710,822],"Boumerdès":[802083,678,731,808,888,941,962,1129,963,990,1280,1608,1579,1600,1306,960,1366,1716],"El Tarf":[408414,183,149,190,185,169,195,274,264,203,370,321,339,231,217,149,182,271],"Tindouf":[49149,37,35,33,38,51,87,83,100,119,128,126,110,64,50,10,63,94],"Tissemsilt":[294476,194,160,159,159,153,132,215,157,128,143,228,261,241,235,116,158,409],"El Oued":[647548,306,294,269,262,266,388,455,359,373,478,582,640,478,448,365,580,464],"Khenchela":[386683,261,207,255,290,255,306,321,332,273,233,244,357,248,229,152,246,522],"Souk Ahras":[438127,200,117,202,240,211,320,280,255,168,215,290,333,241,237,132,205,245],"Tipaza":[591010,1013,895,945,1117,1222,1371,1703,1471,1434,1490,2149,2075,2076,1834,1240,1716,2503],"Mila":[766886,297,289,405,430,488,471,597,578,543,583,743,618,584,551,148,466,730],"Aïn Defla":[766013,266,224,241,272,280,357,352,344,335,404,515,562,464,328,261,301,411],"Naâma":[192891,265,152,156,135,130,132,136,162,179,200,255,220,186,167,98,114,246],"Aïn Témouchent":[371239,226,223,250,238,255,290,300,295,252,251,257,320,349,243,166,243,389],"Ghardaïa":[363598,435,308,315,385,339,468,638,438,317,403,380,349,371,346,279,307,399],"Relizane":[726180,234,191,236,307,340,307,303,285,245,296,338,464,466,279,222,278,307]}, K = Object.keys(D), W = 560, H = 330, svg = cadre(fig, W, H, "Créations d'entreprises pour 10 000 habitants"), tot = Y.map((_, i) => K.reduce((s, k) => s + D[k][i + 1], 0)), hab = K.reduce((s, k) => s + D[k][0], 0), px = a => 48 + (a - 2003) / 19 * (W - 66), F = el("g", {}, svg), A = el("g", {}, svg), Z = el("g", {}, svg); [2003, 2008, 2013, 2018, 2022].forEach(a => txt(svg, px(a), 300, String(a), { "text-anchor": a === 2022 ? "end" : "middle" })); txt(svg, 48, 18, "créations pour 10 000 habitants");
      let q = "Béjaïa"; const d = commandes(fig), l = document.createElement("label"), s = document.createElement("span"), e = document.createElement("select"); l.className = "champ"; s.textContent = "Wilaya"; K.forEach(k => { const c = document.createElement("option"); c.value = k; c.textContent = k; e.append(c); }); e.value = q; l.append(s, e); d.append(l); let an = 2021; const pas = curseur(d, "Rang de l'année, de 2003 à 2022", 1, Y.length, 1, Y.indexOf(an) + 1, 0, v => { an = Y[v - 1]; trace(); }); e.addEventListener("change", () => { q = e.value; trace(); }); const o = sortie(d);
      /* une ligne par suite d'années sans trou */
      const ligne = (g, v, cl, py) => { let P = []; const pose = () => { if (P.length > 1) el("path", { class: cl, d: chemin(P) }, g); if (P.length === 1) el("circle", { cx: P[0][0], cy: P[0][1], r: 2.5, class: cl === "droite" ? "point-est" : "point" }, g); P = []; }; Y.forEach((a, i) => { if (i && a !== Y[i - 1] + 1) pose(); P.push([px(a), py(v[i])]); }); pose(); };
      function trace() {
        const w = D[q].slice(1).map(c => 1e4 * c / D[q][0]), n = tot.map(c => 1e4 * c / hab), max = Math.max(12, ...w), py = v => 276 - v / max * 240, i = Y.indexOf(an), pasy = max > 25 ? 10 : max > 14 ? 5 : 4; [F, A, Z].forEach(g => g.replaceChildren()); for (let v = 0; v <= max; v += pasy) { el("line", { x1: 48, x2: W - 14, y1: py(v), y2: py(v), class: v ? "grille" : "axe" }, F); txt(F, 42, py(v) + 5, fr(v, 0), { "text-anchor": "end" }); } ligne(A, n, "droite", py); ligne(Z, w, "courbe", py); el("circle", { cx: px(an), cy: py(w[i]), r: 6, class: "point-est" }, Z);
        const rang = K.filter(k => D[k][i + 1] / D[k][0] > D[q][i + 1] / D[q][0]).length + 1; o.textContent = `${q}, ${an} : ${fr(D[q][i + 1], 0)} entreprises créées, soit ${fr(w[i], 1)} pour 10\u202f000 habitants, contre ${fr(n[i], 1)} en Algérie. Rang : ${rang}${rang === 1 ? "re" : "e"} wilaya sur 48.`;
      }
      trace();
    },

    /* quatreformes : fourche, chaîne, collision, forme en M (H-CAU, chapitre 1) ; 200 points simulés ; avec un contrôle, on trace ce qui reste de d et de y une fois x retiré */
    quatreformes(fig) {
      const W = 560, H = 330, svg = cadre(fig, W, H, "Un nuage de points, sans puis avec contrôle"), G = el("g", {}, svg), L = el("line", { class: "courbe" }, svg), V = el("line", { class: "reference" }, svg), px = v => 40 + (v + 5) / 10 * (W - 60), py = v => 292 - (v + 6) / 12 * 270; el("line", { x1: 40, x2: W - 20, y1: 292, y2: 292, class: "axe" }, svg); el("line", { x1: 40, x2: 40, y1: 22, y2: 292, class: "axe" }, svg); txt(svg, 46, 18, "résultat y"); txt(svg, W - 20, 314, "cause d", { "text-anchor": "end" });
      const F = { fourche: ["Fourche : x agit sur d et sur y", "x est une cause commune : il faut la contrôler."], chaine: ["Chaîne : d agit sur y par m", "m est une étape de l'effet : la contrôler efface l'effet."], collision: ["Collision : d et y agissent sur c", "c est une conséquence commune : la contrôler crée un faux lien."], m: ["Forme en M : x existe avant d", "x est une collision entre deux causes cachées : il ne faut pas la contrôler."] }; let k = "fourche", b = 1, c = 0, g = 20270401, e = [];
      const u = () => { g = Number((BigInt(g) * 1664525n + 1013904223n) % 4294967296n); return (g + 0.5) / 4294967296; }, N = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()), tirer = () => { e = Array.from({ length: 200 }, () => [N(), N(), N(), N(), N()]); }; tirer();
      const d = commandes(fig), liste = (nom, L, f) => { const l = document.createElement("label"), s = document.createElement("span"), o = document.createElement("select"); l.className = "champ"; s.textContent = nom; L.forEach(([v, t]) => o.append(new Option(t, v))); l.append(s, o); d.append(l); o.addEventListener("change", () => { f(o.value); trace(); }); }; liste("Graphe", Object.entries(F).map(([v, t]) => [v, t[0]]), v => { k = v; }); liste("Troisième variable", [["0", "non contrôlée"], ["1", "contrôlée"]], v => { c = +v; }); curseur(d, "Vrai effet total", 0, 2, 0.25, b, 2, v => { b = v; trace(); }); bouton(d, "Autre échantillon", () => { tirer(); trace(); }); const o = sortie(d);
      const moy = v => v.reduce((s, a) => s + a, 0) / v.length, reste = (v, x) => { const mv = moy(v), mx = moy(x), p = x.reduce((s, a, i) => s + (a - mx) * (v[i] - mv), 0) / x.reduce((s, a) => s + (a - mx) ** 2, 0); return v.map((a, i) => a - mv - p * (x[i] - mx)); };
      function trace() {
        const T = e.map(z => { if (k === "fourche") { const x = z[0], D = x + z[1]; return [D, b * D + x + z[2], x]; } if (k === "chaine") { const m = z[0] + z[1]; return [z[0], b * m + z[2], m]; } if (k === "collision") { const y = b * z[0] + z[1]; return [z[0], y, z[0] + y + z[2]]; } const D = z[0] + z[1]; return [D, b * D + z[2] + z[3], z[0] + z[2] + z[4]]; }); let D = T.map(t => t[0]), Y = T.map(t => t[1]); if (c) { const X = T.map(t => t[2]); D = reste(D, X); Y = reste(Y, X); } const mD = moy(D), mY = moy(Y), p = D.reduce((s, a, i) => s + (a - mD) * (Y[i] - mY), 0) / D.reduce((s, a) => s + (a - mD) ** 2, 0), borne = (l, q) => { const x = 4.8; l.setAttribute("x1", px(-x)); l.setAttribute("x2", px(x)); l.setAttribute("y1", py(Math.max(-6, Math.min(6, -q * x)))); l.setAttribute("y2", py(Math.max(-6, Math.min(6, q * x)))); if (Math.abs(q) * x > 6) { l.setAttribute("x1", px(-6 / Math.abs(q))); l.setAttribute("x2", px(6 / Math.abs(q))); } };
        G.replaceChildren(); D.forEach((a, i) => { const y = Y[i] - mY; if (Math.abs(a - mD) < 5 && Math.abs(y) < 6) el("circle", { cx: px(a - mD), cy: py(y), r: 3, class: "point", "fill-opacity": 0.5 }, G); }); borne(L, p); borne(V, b); o.textContent = `Pente : ${fr(p, 2)}. Vrai effet : ${fr(b, 2)}. ${F[k][1]}`;
      }
      trace();
    },

    /* semblables : le paradoxe de Simpson et la formule de la porte arrière (1.6) et (1.7), cent fermes inventées */
    semblables(fig) {
      const W = 560, H = 320, svg = cadre(fig, W, H, "Récolte sans et avec subvention"), X = [170, 420], py = v => 270 - (v - 2) / 8 * 230, Q = [["petites fermes", 3, 5], ["grandes fermes", 8, 9]]; [2, 4, 6, 8, 10].forEach(v => { el("line", { x1: 50, x2: W - 14, y1: py(v), y2: py(v), class: v === 2 ? "axe" : "grille" }, svg); txt(svg, 44, py(v) + 5, fr(v, 0), { "text-anchor": "end" }); }); txt(svg, 50, 20, "tonnes par hectare"); txt(svg, X[0], 294, "sans subvention", { "text-anchor": "middle" }); txt(svg, X[1], 294, "avec subvention", { "text-anchor": "middle" });
      const S = Q.map(([n, a, b]) => { el("line", { x1: X[0], y1: py(a), x2: X[1], y2: py(b), class: "courbe" }, svg); txt(svg, X[0], py(a) - 24, n, { "text-anchor": "middle" }); return [el("circle", { cx: X[0], cy: py(a), class: "point" }, svg), el("circle", { cx: X[1], cy: py(b), class: "point" }, svg)]; }), M = el("line", { x1: X[0], x2: X[1], class: "droite" }, svg), P = [0, 1].map(i => el("circle", { cx: X[i], r: 6, class: "point-est" }, svg));
      let p = 80, q = 20; const d = commandes(fig); curseur(d, "Petites fermes parmi les 50 aidées, en %", 0, 100, 10, p, 0, v => { p = v; trace(); }); curseur(d, "Petites fermes parmi les 50 autres, en %", 0, 100, 10, q, 0, v => { q = v; trace(); }); const o = sortie(d);
      function trace() {
        const a = p / 100, b = q / 100, avec = 5 * a + 9 * (1 - a), sans = 3 * b + 8 * (1 - b), e = avec - sans, w = (a + b) / 2, sg = v => (v > 0.004 ? "+" : "") + fr(Math.abs(v) < 0.005 ? 0 : v, 1); [[0, 0, b], [0, 1, a], [1, 0, 1 - b], [1, 1, 1 - a]].forEach(([i, j, z]) => S[i][j].setAttribute("r", z ? 3 + 13 * Math.sqrt(z) : 0)); M.setAttribute("y1", py(sans)); M.setAttribute("y2", py(avec)); P[0].setAttribute("cy", py(sans)); P[1].setAttribute("cy", py(avec));
        const vide = (a === 0) !== (b === 0) || (a === 1) !== (b === 1);
        o.textContent = `Écart simple : ${sg(e)} tonne${Math.abs(e) >= 2 ? "s" : ""}. ` + (vide ? "Une sorte de ferme n'a personne à qui se comparer : l'effet moyen n'est pas calculable." : `À taille égale : ${sg(2 * w + (1 - w))} pour toutes, ${sg(2 * a + (1 - a))} pour les fermes aidées. ` + (e < 0 ? "L'écart simple a le mauvais signe." : Math.abs(a - b) < 0.01 ? "Les deux groupes se ressemblent : l'écart simple est juste." : "L'écart simple se trompe."));
      }
      trace();
    },

    /* hasardtirage : test de Fisher (2.3) sur les 445 candidats du National Supported Work ; les 185 premiers revenus sont ceux des formés */
    hasardtirage(fig) {
      const Y = [9930, 3596, 24909, 7506, 290, 4056, 0, 8472, 2164, 12418, 8174, 17095, 0, 18740, 3024, 3229, 14582, 7693, 10804, 10747, 0, 5150, 6409, 1991, 11163, 9643, 9897, 11143, 16218, 996, 0, 6552, 1574, 0, 3192, 20506, 6182, 5912, 3094, 0, 1255, 13189, 8061, 2788, 3973, 0, 0, 0, 12187, 4843, 0, 8087, 0, 2349, 591, 0, 1068, 7285, 13168, 1048, 0, 1924, 4666, 549, 763, 10694, 0, 0, 8547, 7480, 0, 647, 0, 11966, 9599, 18783, 18678, 0, 23006, 6457, 0, 2321, 4942, 0, 0, 0, 3881, 17231, 8049, 0, 14510, 0, 0, 9984, 0, 5588, 4483, 2456, 0, 26818, 0, 9266, 485, 4815, 7458, 0, 34099, 1953, 0, 0, 8882, 6211, 0, 930, 0, 12558, 22163, 1653, 8125, 671, 17815, 9737, 17685, 0, 4322, 1773, 0, 11233, 559, 1085, 5445, 60308, 1460, 6943, 4033, 10363, 4232, 11141, 0, 13386, 4850, 0, 1661, 0, 2485, 4147, 9971, 0, 26372, 5615, 3197, 6168, 7536, 8484, 1294, 0, 5010, 9371, 0, 4280, 3463, 7383, 0, 0, 10977, 13830, 6788, 9559, 13228, 744, 5523, 1425, 1359, 0, 673, 0, 10093, 6281, 12591, 5112, 15953, 36647, 12804, 3787, 4182, 0, 12384, 0, 10740, 11796, 9227, 10569, 6040, 3881, 0, 5775, 0, 0, 0, 0, 2114, 7619, 9921, 4196, 0, 16658, 9722, 3784, 3516, 17015, 0, 0, 5970, 1859, 6192, 7284, 446, 0, 0, 7367, 0, 2016, 15791, 1135, 6379, 7176, 0, 7953, 0, 7152, 8330, 0, 12430, 0, 5089, 4374, 1553, 0, 1698, 0, 11295, 0, 14626, 12898, 5767, 6528, 3931, 20942, 0, 0, 14690, 0, 3418, 11197, 0, 0, 0, 1456, 1891, 4486, 13613, 1391, 5844, 8599, 2920, 0, 6735, 0, 0, 0, 45, 0, 0, 3702, 6930, 3796, 5193, 2194, 11121, 7610, 2169, 0, 1264, 0, 0, 0, 0, 5713, 0, 0, 0, 1185, 10226, 0, 4715, 290, 0, 8190, 4813, 7345, 0, 0, 0, 0, 4351, 7813, 0, 3645, 4845, 0, 0, 0, 14793, 0, 0, 3747, 1568, 7010, 3812, 10799, 4657, 8552, 4310, 5286, 12486, 10877, 202, 2658, 4133, 11303, 0, 0, 0, 2189, 0, 10211, 11048, 0, 8994, 5072, 3194, 0, 5193, 0, 276, 3591, 0, 12798, 2036, 2390, 0, 8469, 0, 1143, 5115, 781, 3343, 9602, 0, 16462, 6772, 0, 11012, 0, 0, 0, 4251, 2892, 5514, 4859, 4813, 0, 604, 14528, 0, 7300, 0, 4160, 0, 5498, 0, 0, 0, 16477, 0, 39484, 11306, 6672, 9379, 5089, 2639, 9496, 20893, 0, 10362, 1740, 0, 0, 6354, 7171, 5574, 440, 16970, 5344, 2725, 9772, 0, 0, 1721, 0, 18860, 1325, 285, 11196, 0, 0, 7565, 0, 0, 0, 4975, 12780, 3524, 0, 10275, 4780, 16988, 499, 3084, 3709, 7659, 20858, 7078, 0, 1240, 3983, 0, 0, 7095, 12359, 0, 0, 16900, 7344, 5449], n = Y.length, k = 185, S = Y.reduce((a, b) => a + b, 0), vrai = Y.slice(0, k).reduce((a, b) => a + b, 0) / k - Y.slice(k).reduce((a, b) => a + b, 0) / (n - k), W = 560, H = 300, svg = cadre(fig, W, H, "Écarts obtenus en refaisant le tirage"), px = v => 20 + (v + 2600) / 5200 * (W - 40), N = 26; el("line", { x1: 20, x2: W - 20, y1: 250, y2: 250, class: "axe" }, svg); [-2000, -1000, 0, 1000, 2000].forEach(v => txt(svg, px(v), 270, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 20, 292, "écart entre les deux groupes, en dollars", { "text-anchor": "end" });
      const B = Array.from({ length: N }, (_, i) => el("rect", { x: px(-2600 + 200 * i) + 1, width: (W - 40) / N - 2, class: "barre-acf" }, svg)); el("line", { x1: px(vrai), x2: px(vrai), y1: 48, y2: 250, class: "droite" }, svg); txt(svg, px(vrai), 38, `observé : ${fr(vrai, 0)}`, { "text-anchor": "middle" });
      let K = Array(N).fill(0), T = 0, loin = 0, g = 20270402, dernier = 0; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; };
      const d = commandes(fig), tirer = m => { for (let r = 0; r < m; r++) { const v = Y.slice(); let s = 0; for (let i = 0; i < k; i++) { const j = i + Math.floor(u() * (n - i)); [v[i], v[j]] = [v[j], v[i]]; s += v[i]; } dernier = s / k - (S - s) / (n - k); T++; loin += Math.abs(dernier) >= Math.abs(vrai) - 1e-9; K[Math.max(0, Math.min(N - 1, Math.floor((dernier + 2600) / 200)))]++; } trace(); };
      bouton(d, "Un tirage", () => tirer(1)); bouton(d, "Cent tirages", () => tirer(100)); bouton(d, "Mille tirages", () => tirer(1000)); bouton(d, "Recommencer", () => { K.fill(0); T = loin = 0; trace(); }); const o = sortie(d);
      function trace() { const M = Math.max(8, ...K); B.forEach((b, i) => { const h = K[i] / M * 190; b.setAttribute("y", 250 - h); b.setAttribute("height", h); }); o.textContent = T ? `${fr(T, 0)} tirage${T > 1 ? "s" : ""} refait${T > 1 ? "s" : ""}. Dernier écart : ${fr(dernier, 0)}. Aussi loin de zéro que l'écart observé\u00a0: ${fr(loin, 0)} fois, soit ${fr(100 * loin / T, 1)}\u00a0%.` : "Appuyez sur un bouton pour refaire le tirage au sort."; }
      tirer(100);
    },

    /* exageration : puissance et exagération des résultats significatifs, loi normale, deux groupes égaux (H-CAU, chapitre 2) */
    exageration(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Résultats possibles d'une expérience"), px = v => 20 + (v + 1) / 2.4 * (W - 40), f = z => Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI), F = z => { const t = 1 / (1 + 0.2316419 * Math.abs(z)), q = f(z) * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return z > 0 ? 1 - q : q; }, Z = [0, 1].map(() => el("path", { class: "zone-hasard" }, svg)), C = el("path", { class: "courbe" }, svg), V = el("line", { y1: 52, y2: 250, class: "reference" }, svg), P = el("line", { y1: 52, y2: 250, class: "droite" }, svg); el("line", { x1: 20, x2: W - 20, y1: 250, y2: 250, class: "axe" }, svg); [-1, -0.5, 0, 0.5, 1].forEach(v => txt(svg, px(v), 270, fr(v, v % 1 ? 1 : 0), { "text-anchor": v === -1 ? "start" : "middle" })); txt(svg, W - 20, 292, "effet mesuré, en écarts-types", { "text-anchor": "end" }); const tv = txt(svg, 0, 42, "vrai", { "text-anchor": "end" }), tp = txt(svg, 0, 42, "publié", {});
      let e = 0.2, n = 100; const d = commandes(fig); curseur(d, "Vrai effet, en écarts-types", 0.05, 0.8, 0.05, e, 2, v => { e = v; trace(); }); curseur(d, "Nombre de personnes", 40, 2000, 20, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() {
        const s = 2 / Math.sqrt(n), l = e / s, a = 1 - F(1.959964 - l), b = 1 - F(1.959964 + l), w = a + b, m = s * (f(1.959964 - l) + l * a + f(1.959964 + l) - l * b) / w, X = Array.from({ length: 481 }, (_, i) => -1 + i * 0.005), y = v => 250 - f((v - e) / s) / f(0) * 190, aire = Q => Q.length ? `M${px(Q[0])},250` + Q.map(v => `L${px(v)},${y(v)}`).join("") + `L${px(Q[Q.length - 1])},250Z` : ""; C.setAttribute("d", chemin(X.map(v => [px(v), y(v)]))); Z[0].setAttribute("d", aire(X.filter(v => v >= 1.959964 * s))); Z[1].setAttribute("d", aire(X.filter(v => v <= -1.959964 * s))); [[V, e], [P, m]].forEach(([L, v]) => { L.setAttribute("x1", px(v)); L.setAttribute("x2", px(v)); }); tv.setAttribute("x", px(e) - 4); tp.setAttribute("x", px(m) + 4);
        o.textContent = `Chance de voir l'effet : ${fr(100 * w, 0)}\u00a0%. Effet publié en moyenne : ${fr(m, 2)}, soit ${fr(m / e, 1)} fois le vrai. ` + (w < 0.5 ? "L'expérience est trop petite : un résultat significatif est trompeur." : w < 0.795 ? "L'expérience est encore un peu petite." : "La taille est suffisante.");
      }
      trace();
    },

    /* poidsscore : 160 personnes simulées ; poids d'entropie des non-traités (3.9), équilibre (3.7) et personnes utiles (3.10) ; vrai effet 1 */
    poidsscore(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Traités et non-traités le long de x"), px = v => 20 + (v + 3.2) / 6.4 * (W - 40), n = 160, L = [70, 180]; txt(svg, 20, 24, "traités"); txt(svg, 20, 134, "non-traités"); el("line", { x1: 20, x2: W - 20, y1: 236, y2: 236, class: "axe" }, svg); [-3, -2, -1, 0, 1, 2, 3].forEach(v => txt(svg, px(v), 256, fr(v, 0), { "text-anchor": "middle" }));
      let g = 20270403; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; }, N = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()), E = Array.from({ length: n }, () => [N(), u(), N(), u()]), C = E.map(e => el("circle", { cx: px(Math.max(-3.2, Math.min(3.2, e[0]))), class: "point", "fill-opacity": 0.45 }, svg)), M = [0, 1].map(i => el("line", { y1: L[i] - 34, y2: L[i] + 34, class: "droite" }, svg));
      let k = 1.2, avec = 1; const d = commandes(fig); curseur(d, "Force du choix : x pousse vers le traitement", 0, 2.4, 0.2, k, 1, v => { k = v; trace(); }); const l = document.createElement("label"), s = document.createElement("span"), q = document.createElement("select"); l.className = "champ"; s.textContent = "Poids des non-traités"; q.append(new Option("poids d'entropie (3.9)", "1"), new Option("tous égaux", "0")); l.append(s, q); d.append(l); q.addEventListener("change", () => { avec = +q.value; trace(); }); const o = sortie(d);
      function trace() {
        const D = E.map(e => e[1] < 1 / (1 + Math.exp(0.4 - k * e[0])) ? 1 : 0); const X1 = E.filter((_, i) => D[i]).map(e => e[0]), cible = X1.reduce((p, c) => p + c, 0) / X1.length; let b = 0; for (let t = 0; t < 60; t++) { let s0 = 0, s1 = 0, s2 = 0; E.forEach((e, i) => { if (!D[i]) { const w = Math.exp(b * e[0]); s0 += w; s1 += w * e[0]; s2 += w * e[0] ** 2; } }); const m = s1 / s0, pas = (cible - m) / (s2 / s0 - m * m); b += Math.max(-1, Math.min(1, pas)); }
        const w = E.map((e, i) => D[i] || !avec ? 1 : Math.exp(b * e[0])), S = [1, 0].map(z => { let s0 = 0, s1 = 0, s2 = 0, y = 0; E.forEach((e, i) => { if (D[i] === z) { s0 += w[i]; s1 += w[i] * e[0]; s2 += w[i] ** 2; y += w[i] * (2 * e[0] + z + e[2]); } }); return { x: s1 / s0, u: s0 * s0 / s2, y: y / s0, s0, nb: D.filter(v => v === z).length }; }), v = z => { const X = E.filter((_, i) => D[i] === z).map(e => e[0]), m = X.reduce((p, c) => p + c, 0) / X.length; return X.reduce((p, c) => p + (c - m) ** 2, 0) / (X.length - 1); };
        C.forEach((c, i) => { const z = 1 - D[i]; c.setAttribute("cy", L[z] - 20 + 40 * E[i][3]); c.setAttribute("r", D[i] ? 4 : 4 * Math.sqrt(w[i] * S[1].nb / S[1].s0)); }); M.forEach((m, i) => { m.setAttribute("x1", px(S[i].x)); m.setAttribute("x2", px(S[i].x)); }); const e = (S[0].x - S[1].x) / Math.sqrt((v(1) + v(0)) / 2);
        o.textContent = `Écart réduit de x : ${fr(Math.abs(e) < 0.005 ? 0 : e, 2)}. Personnes utiles : ${fr(S[1].u, 0)} sur ${fr(S[1].nb, 0)}. Effet mesuré : ${fr(S[0].y - S[1].y, 2)}, pour un vrai effet de 1. ` + (Math.abs(e) > 0.1 ? "Les groupes ne se ressemblent pas : l'effet est faux." : S[1].u < 0.25 * S[1].nb ? "Les groupes se ressemblent, mais quelques personnes portent tout le poids." : "Les groupes se ressemblent.");
      }
      trace();
    },

    /* doublerobuste : estimateur (3.8) sur 200 échantillons de 300 personnes ; le modèle faux oublie x² ; vrai effet 1 */
    doublerobuste(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Effet mesuré dans 200 échantillons"), px = v => 20 + (v - 0.3) / 1.8 * (W - 40), N = 36; el("line", { x1: 20, x2: W - 20, y1: 240, y2: 240, class: "axe" }, svg); [0.5, 1, 1.5, 2].forEach(v => txt(svg, px(v), 260, fr(v, 1), { "text-anchor": "middle" })); txt(svg, W - 20, 282, "effet mesuré", { "text-anchor": "end" }); const B = Array.from({ length: N }, (_, i) => el("rect", { x: 20 + i * (W - 40) / N + 1, width: (W - 40) / N - 2, class: "barre-acf" }, svg)); el("line", { x1: px(1), x2: px(1), y1: 40, y2: 240, class: "droite" }, svg); txt(svg, px(1), 28, "vrai effet : 1", { "text-anchor": "middle" });
      let g = 20270403; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; }, Z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()), res = (A, b) => { const n = b.length, M = A.map((r, i) => [...r, b[i]]); for (let i = 0; i < n; i++) for (let k = i + 1; k < n; k++) { const q = M[k][i] / M[i][i]; for (let j = i; j <= n; j++) M[k][j] -= q * M[i][j]; } const x = []; for (let i = n - 1; i >= 0; i--) { x[i] = M[i][n]; for (let j = i + 1; j < n; j++) x[i] -= M[i][j] * x[j]; x[i] /= M[i][i]; } return x; }, norm = (X, w, r) => { const k = X[0].length, A = Array.from({ length: k }, () => Array(k).fill(0)), b = Array(k).fill(0); X.forEach((x, i) => { for (let a = 0; a < k; a++) { b[a] += x[a] * r[i]; for (let c = 0; c < k; c++) A[a][c] += w[i] * x[a] * x[c]; } }); return res(A, b); }, pr = (X, b) => X.map(x => x.reduce((s, v, j) => s + v * b[j], 0));
      const R = [[[], []], [[], []]]; let pret = false;
      function simuler() { for (let r = 0; r < 200; r++) { const x = Array.from({ length: 300 }, () => 4 * u() - 2), d = x.map(v => u() < 1 / (1 + Math.exp(0.5 - 0.5 * v - 0.3 * v * v)) ? 1 : 0), y = x.map((v, i) => d[i] + v + v * v + Z()), F = [x.map(v => [1, v, v * v]), x.map(v => [1, v])], M = F.map(X => [1, 0].map(z => { const w = d.map(v => v === z ? 1 : 0); return pr(X, norm(X, w, w.map((v, i) => v * y[i]))); })), P = F.map(X => { let b = X[0].map(() => 0); for (let t = 0; t < 8; t++) { const p = pr(X, b).map(v => 1 / (1 + Math.exp(-v))), s = norm(X, p.map(v => v * (1 - v)), p.map((v, i) => d[i] - v)); b = b.map((v, j) => v + s[j]); } return pr(X, b).map(v => 1 / (1 + Math.exp(-v))); }); M.forEach(([a, b], i) => P.forEach((p, j) => R[i][j].push(y.reduce((s, v, k) => s + a[k] - b[k] + (d[k] ? (v - a[k]) / p[k] : -(v - b[k]) / (1 - p[k])), 0) / 300))); } pret = true; }
      let m = 1, e = 1; const d = commandes(fig), liste = (nom, v0, f) => { const l = document.createElement("label"), s = document.createElement("span"), q = document.createElement("select"); l.className = "champ"; s.textContent = nom; q.append(new Option("juste", "0"), new Option("faux : il oublie x²", "1")); q.value = v0; l.append(s, q); d.append(l); q.addEventListener("change", () => { f(+q.value); trace(); }); }; liste("Modèle du résultat", m, v => { m = v; }); liste("Modèle du score", e, v => { e = v; }); const o = sortie(d);
      function trace() { if (!pret) simuler(); const V = R[m][e], K = Array(N).fill(0); V.forEach(v => K[Math.max(0, Math.min(N - 1, Math.floor((v - 0.3) / 1.8 * N)))]++); B.forEach((b, i) => { const h = K[i] / 60 * 190; b.setAttribute("y", 240 - Math.min(195, h)); b.setAttribute("height", Math.min(195, h)); }); o.textContent = `Moyenne des 200 effets mesurés : ${fr(V.reduce((a, b) => a + b, 0) / 200, 2)}. ` + (m && e ? "Les deux modèles sont faux : l'effet est faux." : m || e ? "Un modèle est faux, mais l'autre le rattrape." : "Les deux modèles sont justes."); }
      trace();
    },

    /* tendances : double différence (4.1) quand les tendances ne sont pas parallèles ; huit dates, politique à la cinquième */
    tendances(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Deux groupes, avant et après une politique"), px = t => 50 + (t - 1) / 7 * (W - 130), py = v => 262 - v / 60 * 236; el("line", { x1: 40, x2: W - 70, y1: 262, y2: 262, class: "axe" }, svg); el("line", { x1: px(4.5), x2: px(4.5), y1: 30, y2: 262, class: "grille" }, svg); txt(svg, px(4.5), 20, "politique", { "text-anchor": "middle" }); [1, 4, 5, 8].forEach(t => txt(svg, px(t), 282, fr(t, 0), { "text-anchor": "middle" }));
      const A = el("path", { class: "courbe" }, svg), B = el("path", { class: "droite", fill: "none" }, svg), C = el("path", { class: "reference" }, svg), ta = txt(svg, 0, 0, "autre"), tb = txt(svg, 0, 0, "touché"), tc = txt(svg, 0, 0, "sans elle"); let e = 6, g = 0, n = 12; const d = commandes(fig); curseur(d, "Vrai effet", -10, 10, 1, e, 0, v => { e = v; trace(); }); curseur(d, "Écart entre les tendances, par date", -2, 2, 0.5, g, 1, v => { g = v; trace(); }); curseur(d, "Écart de départ", 0, 20, 2, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() {
        const T = [1, 2, 3, 4, 5, 6, 7, 8], a = T.map(t => 34 + 1.2 * t), z = T.map(t => 34 - n + (1.2 + g) * t), b = z.map((v, i) => v + (i > 3 ? e : 0)), moy = v => v.reduce((p, q) => p + q, 0) / v.length, dd = moy(b.slice(4)) - moy(b.slice(0, 4)) - moy(a.slice(4)) + moy(a.slice(0, 4)), l = v => chemin(v.map((y, i) => [px(T[i]), py(y)])); A.setAttribute("d", l(a)); B.setAttribute("d", l(b)); C.setAttribute("d", chemin([4, 5, 6, 7].map(i => [px(T[i]), py(z[i])])));
        const Y = [[ta, py(a[7]) + 5], [tb, py(b[7]) + 5], [tc, py(z[7]) + 5]].sort((p, q) => p[1] - q[1]); for (let i = 1; i < 3; i++) Y[i][1] = Math.max(Y[i][1], Y[i - 1][1] + 17); Y.forEach(([t, y]) => { t.setAttribute("x", px(8) + 8); t.setAttribute("y", y); }); tc.setAttribute("visibility", e ? "visible" : "hidden"); C.setAttribute("visibility", e ? "visible" : "hidden");
        o.textContent = `Double différence : ${fr(dd, 1)}, pour un vrai effet de ${fr(e, 0)}. ` + (g ? `Les tendances ne sont pas parallèles : l'erreur est de ${fr(dd - e, 1)}, et on le voit déjà avant la politique.` : "Les tendances sont parallèles : la réponse est juste, quel que soit l'écart de départ.");
      }
      trace();
    },

    /* fausseslois : lois inventées sur les créations d'entreprises de 48 wilayas, 2003 à 2014 (bulletins de la PME) ; écart-type naïf et écart-type par wilaya */
    fausseslois(fig) {
      const Y = "209 180 179 286 194 211 266 229 207 331 301 316|266 224 241 272 280 357 352 344 335 404 515 562|226 223 250 238 255 290 300 295 252 251 257 320|2494 2400 2655 2699 2518 2805 2954 2451 2495 2857 4194 3677|514 420 452 560 529 527 637 582 527 615 779 632|520 438 560 856 749 893 877 751 773 819 840 954|254 198 179 232 245 296 306 269 248 251 466 264|856 1014 1181 1198 1346 1481 1598 1448 1392 1588 2283 1888|398 335 307 368 351 396 445 334 311 361 424 409|690 695 608 682 779 827 965 828 882 1087 1465 1429|445 452 419 606 593 678 633 485 540 794 887 888|372 389 454 633 567 580 764 737 678 749 1071 982|678 731 808 888 941 962 1129 963 990 1280 1608 1579|486 413 441 530 462 556 691 572 568 658 857 793|687 611 678 981 931 1099 869 866 866 955 1213 1339|351 283 410 341 292 381 428 374 299 482 508 663|154 94 125 118 108 153 140 192 152 101 140 239|306 294 269 262 266 388 455 359 373 478 582 640|183 149 190 185 169 195 274 264 203 370 321 339|435 308 315 385 339 468 638 438 317 403 380 349|267 202 244 311 293 348 402 414 361 475 592 550|106 98 117 108 100 124 152 102 82 102 142 129|368 340 422 485 557 536 625 656 581 766 821 841|261 207 255 290 255 306 321 332 273 233 244 357|309 294 234 254 220 293 305 276 267 317 666 349|288 206 239 217 198 254 276 336 403 575 775 880|297 289 405 430 488 471 597 578 543 583 743 618|419 332 305 451 447 389 470 385 441 458 674 751|348 306 396 491 528 596 613 588 486 626 661 647|349 345 383 403 384 459 548 457 460 551 732 1081|265 152 156 135 130 132 136 162 179 200 255 220|994 774 1047 1093 1202 1348 1474 1420 1324 1569 2112 2509|367 395 445 509 455 553 631 592 571 528 509 606|209 174 181 254 224 377 423 392 360 366 543 425|234 191 236 307 340 307 303 285 245 296 338 464|186 125 120 196 199 255 229 267 160 173 314 221|889 789 901 972 1186 1279 1373 1319 1157 1642 1789 1549|425 370 321 401 340 482 533 546 474 550 638 716|401 445 414 517 633 769 704 744 639 623 797 750|200 117 202 240 211 320 280 255 168 215 290 333|136 79 108 181 205 178 143 159 117 177 222 234|283 210 193 350 286 349 320 330 266 253 382 417|332 248 178 295 373 309 325 338 321 298 257 530|37 35 33 38 51 87 83 100 119 128 126 110|1013 895 945 1117 1222 1371 1703 1471 1434 1490 2149 2075|194 160 159 159 153 132 215 157 128 143 228 261|1028 1037 1218 1295 1624 1745 1900 1873 1695 1669 2324 2469|515 321 440 533 617 638 736 628 577 690 941 989".split("|").map(l => l.split(" ").map(v => Math.log(+v))), N = 48, K = 12, W = 560, H = 290, svg = cadre(fig, W, H, "Créations d'entreprises : dix wilayas tirées au sort et les 38 autres"), px = t => 46 + t / 11 * (W - 150), M = Y[0].map((_, t) => Y.reduce((s, r) => s + r[t], 0) / N), Z = Y.map(r => { const m = r.reduce((a, b) => a + b, 0) / K, g = M.reduce((a, b) => a + b, 0) / K; return r.map((v, t) => v - m - M[t] + g); }); el("line", { x1: 36, x2: W - 96, y1: 248, y2: 248, class: "axe" }, svg); [0, 4, 8, 11].forEach(t => txt(svg, px(t), 268, String(2003 + t), { "text-anchor": "middle" })); txt(svg, 36, 24, "créations, en logarithme");
      const L = el("line", { y1: 38, y2: 248, class: "reference" }, svg), A = el("path", { class: "courbe" }, svg), B = el("path", { class: "droite", fill: "none" }, svg), ta = txt(svg, 0, 0, "38 autres"), tb = txt(svg, 0, 0, "dix tirées"); let h = 20270404, n = 0, a = 0, b = 0, der; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; };
      function loi() { const v = Array.from({ length: N }, (_, i) => i); for (let i = 0; i < 10; i++) { const j = i + Math.floor(u() * (N - i)); [v[i], v[j]] = [v[j], v[i]]; } const T = Array(N).fill(0); v.slice(0, 10).forEach(i => { T[i] = 1; }); const c = 3 + Math.floor(u() * 6), p = (K - c) / K, g = 10 / N; let q = 0, s = 0; const D = (i, t) => (T[i] - g) * ((t >= c ? 1 : 0) - p); for (let i = 0; i < N; i++) for (let t = 0; t < K; t++) { const d = D(i, t); q += d * d; s += d * Z[i][t]; } const e = s / q; let r2 = 0, G = 0; for (let i = 0; i < N; i++) { let k = 0; for (let t = 0; t < K; t++) { const d = D(i, t), r = Z[i][t] - e * d; r2 += r * r; k += d * r; } G += k * k; } const n1 = Math.sqrt(r2 / (N * K - N - K) / q), n2 = Math.sqrt(G * N / (N - 1)) / q; n++; a += Math.abs(e / n1) > 1.96; b += Math.abs(e / n2) > 2.01; der = { T, c, e, t1: e / n1, t2: e / n2 }; }
      const d = commandes(fig); bouton(d, "Une fausse loi", () => { loi(); trace(); }); bouton(d, "Cent fausses lois", () => { for (let i = 0; i < 100; i++) loi(); trace(); }); bouton(d, "Recommencer", () => { n = a = b = 0; loi(); trace(); }); const o = sortie(d);
      function trace() { const m = g => Y[0].map((_, t) => { const V = Y.filter((_, i) => der.T[i] === g); return V.reduce((s, r) => s + r[t], 0) / V.length; }), x = m(1), y = m(0), py = v => 236 - (v - 4.4) / 3 * 196; A.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)]))); B.setAttribute("d", chemin(x.map((v, t) => [px(t), py(v)]))); L.setAttribute("x1", px(der.c - 0.5)); L.setAttribute("x2", px(der.c - 0.5)); let p = py(y[11]) + 5, q = py(x[11]) + 5; if (Math.abs(p - q) < 17) { const k = (p + q) / 2; [p, q] = p < q ? [k - 9, k + 9] : [k + 9, k - 9]; } ta.setAttribute("x", px(11) + 8); ta.setAttribute("y", p); tb.setAttribute("x", px(11) + 8); tb.setAttribute("y", q);
        o.textContent = `Loi inventée en ${2003 + der.c} : « effet » de ${der.e > 0 ? "+" : ""}${fr(der.e, 2)}. Avec l'écart-type naïf, t = ${fr(der.t1, 1)} ; par wilaya, t = ${fr(der.t2, 1)}. ` + (n > 1 ? `Sur ${fr(n, 0)} fausses lois, ${fr(100 * a / n, 0)}\u00a0% paraissent efficaces avec le calcul naïf, et ${fr(100 * b / n, 0)}\u00a0% avec le calcul par wilaya.` : "Cette loi n'a jamais existé."); }
      loi(); trace();
    },

    /* interdite : adoption échelonnée, dix régions tôt (date 3), dix tard (date 6), et des régions jamais touchées ; deux effets fixes (5.2) et part interdite (5.5) */
    interdite(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Trois groupes de régions et une réforme"), T = [1, 2, 3, 4, 5, 6, 7, 8], px = t => 40 + (t - 1) / 7 * (W - 130), py = v => 240 - v / 24 * 200; el("line", { x1: 30, x2: W - 78, y1: 240, y2: 240, class: "axe" }, svg); T.forEach(t => txt(svg, px(t), 260, fr(t, 0), { "text-anchor": "middle" })); txt(svg, 30, 22, "effet de la réforme"); const L = [["droite", "tôt"], ["courbe", "tard"], ["reference", "jamais"]].map(([c, n]) => [el("path", { class: c, fill: "none" }, svg), txt(svg, 0, 0, n)]);
      let a = 2, c = 2, n = 0; const d = commandes(fig); curseur(d, "Effet la première année", 0, 4, 1, a, 0, v => { a = v; trace(); }); curseur(d, "Hausse de l'effet chaque année", 0, 4, 0.5, c, 1, v => { c = v; trace(); }); curseur(d, "Régions jamais touchées", 0, 40, 5, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() {
        const N = [10, 10, n], g = [3, 6, 99], D = g.map(q => T.map(t => t >= q ? 1 : 0)), Y = g.map(q => T.map(t => t >= q ? a + c * (t - q) : 0)), S = 20 + n, bi = D.map(v => v.reduce((p, q) => p + q, 0) / 8), bt = T.map((_, j) => D.reduce((s, v, i) => s + N[i] * v[j], 0) / S), b = bi.reduce((s, v, i) => s + N[i] * v, 0) / S; let q = 0, s = 0, e = 0, m = 0; D.forEach((v, i) => v.forEach((x, j) => { const z = x - bi[i] - bt[j] + b; q += N[i] * z * z; s += N[i] * z * Y[i][j]; if (x) { e += N[i] * Y[i][j]; m += N[i]; } })); const w = 100 * (bi[0] - bi[1]) * bi[1], w1 = 100 * (bi[0] - bi[1]) * (1 - bi[0]), w0 = 10 * n * (bi[0] * (1 - bi[0]) + bi[1] * (1 - bi[1])), r = s / q, v = e / m;
        const F = [py(Y[0][7]) + 5, py(Y[1][7]) + 5, py(0) - 6]; F[1] = Math.min(F[1], F[2] - 17); F[0] = Math.min(F[0], F[1] - 17); L.forEach(([p, t], i) => { p.setAttribute("d", chemin(Y[i].map((y, j) => [px(T[j]), py(y)]))); t.setAttribute("x", px(8) + 8); t.setAttribute("y", F[i]); [p, t].forEach(z => z.setAttribute("visibility", i === 2 && !n ? "hidden" : "visible")); });
        o.textContent = `Modèle à deux effets fixes : ${fr(r, 2)}. Vrai effet moyen : ${fr(v, 2)}. Comparaisons interdites : ${fr(100 * w / (w + w1 + w0), 0)}\u00a0%. ` + (Math.abs(r - v) < 0.005 ? "L'effet est constant : le modèle est juste." : r < -0.005 ? "Tous les effets sont positifs, et le modèle dit le contraire." : n >= 20 ? "Les régions jamais touchées réduisent l'erreur, sans l'effacer." : "Le modèle retire une partie de l'effet.");
      }
      trace();
    },

    /* carrepoids : signe des poids (5.4) pour quatre groupes de régions et huit dates */
    carrepoids(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Poids de chaque case touchée dans le modèle à deux effets fixes"), C = [0, 1, 2, 3].map(i => Array.from({ length: 8 }, (_, j) => { const r = el("rect", { x: 92 + j * 57, y: 34 + i * 50, width: 53, height: 46, rx: 3 }, svg), t = txt(svg, 118.5 + j * 57, 62 + i * 50, "", { "text-anchor": "middle" }); return [r, t]; })); ["tôt", "milieu", "tard", "jamais"].forEach((n, i) => txt(svg, 84, 62 + i * 50, n, { "text-anchor": "end" })); for (let j = 0; j < 8; j++) txt(svg, 118.5 + j * 57, 24, fr(j + 1, 0), { "text-anchor": "middle" }); txt(svg, 84, 24, "date", { "text-anchor": "end" });
      let a = 2, z = 6, n = 5; const d = commandes(fig); curseur(d, "Adoption du groupe tôt", 2, 4, 1, a, 0, v => { a = v; trace(); }); curseur(d, "Adoption du groupe tard", 6, 8, 1, z, 0, v => { z = v; trace(); }); curseur(d, "Régions jamais touchées, pour dix de chaque autre groupe", 0, 40, 5, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() {
        const N = [10, 10, 10, n], g = [a, 5, z, 99], S = 30 + n, D = g.map(q => Array.from({ length: 8 }, (_, j) => j + 1 >= q ? 1 : 0)), bi = D.map(v => v.reduce((p, q) => p + q, 0) / 8), bt = D[0].map((_, j) => D.reduce((s, v, i) => s + N[i] * v[j], 0) / S), b = bi.reduce((s, v, i) => s + N[i] * v, 0) / S, Z = D.map((v, i) => v.map((x, j) => x - bi[i] - bt[j] + b)); let q = 0, k = 0, m = 0; Z.forEach((v, i) => v.forEach(x => { q += N[i] * x * x; }));
        C.forEach((L, i) => L.forEach(([r, t], j) => { const w = 100 * N[i] * Z[i][j] / q, x = D[i][j]; r.setAttribute("class", !x ? "zone-hasard" : w < -1e-9 ? "barres b1" : "barres"); t.textContent = x ? (w > 0.5 ? "+" : "") + fr(w, 0) : ""; t.setAttribute("class", x ? "sur-barre" : ""); if (x) { m++; k += w < -1e-9; } if (i === 3) { r.setAttribute("visibility", n ? "visible" : "hidden"); } }));
        o.textContent = `Cases touchées : ${m}. Poids négatifs : ${k}. ` + (k ? "Dans ces cases, un bon effet fait baisser la réponse du modèle." : "Aucun effet ne compte à l'envers.") + " Les nombres sont en pour cent ; leur somme est 100.";
      }
      trace();
    },

    /* troisgroupes : triple différence, une aide aux jeunes et un choc local ; hypothèse (6.2) et catégorie non visée */
    troisgroupes(fig) {
      const W = 560, H = 262, svg = cadre(fig, W, H, "Double différence des jeunes, des adultes, triple différence et vrai effet"), x0 = 210, px = v => x0 + v * 17, N = ["jeunes : double différence", "adultes : double différence", "triple différence", "vrai effet de l'aide"], R = N.map((n, i) => { txt(svg, x0 + 8, 24 + i * 62, n); return [el("rect", { y: 32 + i * 62, height: 28, rx: 3, class: i === 2 ? "barres b1" : i === 3 ? "barres b2" : "barres" }, svg), txt(svg, 0, 52 + i * 62, "")]; }); el("line", { x1: x0, x2: x0, y1: 8, y2: 254, class: "axe" }, svg);
      let a = 4, c = 5, j = 0, s = 0; const d = commandes(fig); curseur(d, "Vrai effet de l'aide aux jeunes", 0, 8, 1, a, 0, v => { a = v; trace(); }); curseur(d, "Choc local, pour tout le monde", -6, 6, 1, c, 0, v => { c = v; trace(); }); curseur(d, "Choc local de plus, pour les jeunes seulement", -3, 3, 1, j, 0, v => { j = v; trace(); }); curseur(d, "Emplois pris aux adultes par l'aide", 0, 3, 1, s, 0, v => { s = v; trace(); }); const o = sortie(d);
      function trace() {
        const V = [a + c + j, c - s, a + j + s, a]; R.forEach(([r, t], i) => { const v = V[i]; r.setAttribute("x", Math.min(px(0), px(v))); r.setAttribute("width", Math.max(Math.abs(v) * 17, 1.5)); t.textContent = fr(v, 0); t.setAttribute("x", px(v) + (v < 0 ? -8 : 8)); t.setAttribute("text-anchor", v < 0 ? "end" : "start"); });
        o.textContent = `Double différence : ${fr(V[0], 0)}. Triple différence : ${fr(V[2], 0)}. Vrai effet : ${fr(a, 0)}. ` + (!j && !s ? (c ? "Le choc local frappe tout le monde : la triple différence le retire." : "Sans choc local, les deux méthodes sont justes.") : V[2] === a ? "Les deux défauts se compensent, par chance." : j && s ? "Deux défauts : le choc diffère entre les catégories, et les adultes sont touchés." : j ? "Le choc n'est pas le même pour les deux catégories : l'hypothèse (6.2) est fausse." : "L'aide touche aussi les adultes : la triple différence compte cet effet en plus.");
      }
      trace();
    },

    /* secousses : intervalle (6.7) et point de rupture (6.8) d'une étude d'événement */
    secousses(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Étude d'événement, avec l'intervalle de chaque effet"), T = [-4, -3, -2, -1, 0, 1, 2, 3], P = [-0.3, 0.2, -0.8, 0], F = [0.6, 1, 1.1, 1.2], px = t => 60 + (t + 4) / 7 * (W - 100), py = v => 140 - v * 11, borne = v => Math.max(14, Math.min(258, v)), Z = T.slice(4).map(() => el("rect", { width: 30, rx: 3, class: "zone-hasard" }, svg)); el("line", { x1: 36, x2: W - 14, y1: py(0), y2: py(0), class: "axe" }, svg); el("line", { x1: px(-0.5), x2: px(-0.5), y1: 14, y2: 258, class: "grille" }, svg); T.forEach(t => txt(svg, px(t), 280, fr(t, 0), { "text-anchor": "middle" })); txt(svg, 28, py(0) + 5, "0", { "text-anchor": "end" }); const C = T.map(t => el("circle", { cx: px(t), r: 5, class: t < 0 ? "barres" : "barres b1" }, svg));
      let e = 5, v = 1, m = 1; const d = commandes(fig); curseur(d, "Taille des effets estimés", 0, 8, 1, e, 0, x => { e = x; trace(); }); curseur(d, "Plus grande secousse d'avant, V", 0.5, 4, 0.5, v, 1, x => { v = x; trace(); }); curseur(d, "Force des secousses d'après, M", 0, 3, 0.25, m, 2, x => { m = x; trace(); }); const o = sortie(d);
      function trace() {
        const Y = [...P.map(p => p * v), ...F.map(p => p * e)]; let n = 0, r = 0; C.forEach((c, i) => c.setAttribute("cy", py(Y[i]))); Z.forEach((z, i) => { const l = (i + 1) * m * v, y = Y[4 + i], h = borne(py(y - l)), b = borne(py(y + l)); z.setAttribute("x", px(i) - 15); z.setAttribute("y", b); z.setAttribute("height", Math.max(h - b, 1)); n += y > l + 1e-9; r = Math.max(r, y / ((i + 1) * v)); });
        o.textContent = `Plus grand point de rupture : ${fr(r, 2)}. Avec M = ${fr(m, 2)}, zéro est hors de l'intervalle pour ${n} date${n > 1 ? "s" : ""} sur 4. ` + (!e ? "Sans effet estimé, il n'y a rien à défendre." : !m ? "M = 0 veut dire : les tendances sont parfaitement parallèles après la réforme." : n === 4 ? "Tous les effets résistent." : n ? "Les effets lointains tombent plus vite : les secousses s'ajoutent." : "Aucun effet ne résiste à de telles secousses.");
      }
      trace();
    },

    /* fenetreseuil : droites locales (7.4) sur 160 points, avec un vrai saut et une courbure à droite */
    fenetreseuil(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Points autour d'un seuil, et une droite de chaque côté"), N = 160; let g = 20270407; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; }, X = Array.from({ length: N }, (_, i) => (i + 0.5) / (N / 2) - 1), E = X.map(() => 0.7 * Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())), px = x => 30 + (x + 1) * 250, py = v => 250 - (v + 2) / 8.5 * 236, zone = el("rect", { y: 14, height: 246, class: "zone-hasard" }, svg), P = el("g", { class: "points" }, svg), C = X.map(x => el("circle", { cx: px(x), r: 3 }, P)); el("line", { x1: px(0), x2: px(0), y1: 14, y2: 260, class: "axe" }, svg); txt(svg, px(0), 282, "seuil", { "text-anchor": "middle" }); txt(svg, px(-0.98), 282, "aidés"); txt(svg, px(0.98), 282, "non aidés", { "text-anchor": "end" }); const G = el("line", { class: "droite" }, svg), D = el("line", { class: "droite" }, svg);
      let h = 0.4, s = 1.5, k = 0; const d = commandes(fig); curseur(d, "Fenêtre h", 0.1, 1, 0.05, h, 2, v => { h = v; trace(); }); curseur(d, "Vrai saut", 0, 3, 0.5, s, 1, v => { s = v; trace(); }); curseur(d, "Courbure à droite", 0, 4, 0.5, k, 1, v => { k = v; trace(); }); const o = sortie(d);
      function trace() {
        const Y = X.map((x, i) => E[i] + (x < 0 ? s : k * x * x)); zone.setAttribute("x", px(-h)); zone.setAttribute("width", px(h) - px(-h)); C.forEach((c, i) => c.setAttribute("cy", py(Y[i]))); const L = [G, D].map((l, j) => { let a = 0, b = 0, c = 0, p = 0, q = 0; X.forEach((x, i) => { if (Math.abs(x) < h && (x < 0) === !j) { const w = 1 - Math.abs(x) / h; a += w; b += w * x; c += w * x * x; p += w * Y[i]; q += w * x * Y[i]; } }); const e = a * c - b * b, m = (c * p - b * q) / e, t = (a * q - b * p) / e, z = j ? h : -h; [["x1", px(0)], ["y1", py(m)], ["x2", px(z)], ["y2", py(m + t * z)]].forEach(([n, v]) => l.setAttribute(n, v)); return m; }), r = L[0] - L[1], n = X.filter(x => Math.abs(x) < h).length, bi = k * h * h / 10;
        o.textContent = `Saut mesuré : ${fr(r, 2)}, pour un vrai saut de ${fr(s, 1)}. Points utilisés : ${n}. Biais attendu, d'après (7.5) : ${fr(bi, 2)}. ` + (n <= 40 ? "Peu de points : le hasard décide." : bi > 0.15 ? "La fenêtre est trop large pour cette courbe : la droite se trompe au seuil." : "La fenêtre est raisonnable.");
      }
      trace();
    },

    /* tricheurs : histogramme du revenu déclaré, saut de densité et faux effet */
    tricheurs(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Nombre de familles par tranche de revenu déclaré"), N = 3000; let g = 20270407; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; }, V = Array.from({ length: N }, () => { const x = 2 * u() - 1, r = u(), e = Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()); return [x, r, e]; }), B = Array.from({ length: 20 }, (_, i) => el("rect", { x: 31 + i * 25, width: 23, class: i < 10 ? "barres" : "barres b1" }, svg)); el("line", { x1: 28, x2: 534, y1: 230, y2: 230, class: "axe" }, svg); el("line", { x1: 280, x2: 280, y1: 14, y2: 236, class: "axe" }, svg); txt(svg, 280, 256, "seuil", { "text-anchor": "middle" }); txt(svg, 32, 256, "aidées"); txt(svg, 530, 256, "non aidées", { "text-anchor": "end" });
      let p = 30, z = 20; const d = commandes(fig); curseur(d, "Familles rusées, en %", 0, 60, 5, p, 0, v => { p = v; trace(); }); curseur(d, "Distance où l'on triche, en % de l'axe", 5, 50, 5, z, 0, v => { z = v; trace(); }); const o = sortie(d);
      function trace() {
        const c = Array(20).fill(0), S = [0, 1].map(() => [0, 0, 0, 0, 0]); let m = 0; V.forEach(([x0, r, e]) => { const q = r < p / 100; let x = x0; if (q && x > 0 && x < z / 100) { x = -x / 2; m++; } const y = 1 + 0.5 * x0 + q + e; c[Math.min(19, Math.floor((x + 1) * 10))]++; if (Math.abs(x) < 0.5) { const w = 1 - Math.abs(x) / 0.5, s = S[+(x > 0)]; s[0] += w; s[1] += w * x; s[2] += w * x * x; s[3] += w * y; s[4] += w * x * y; } }); const M = S.map(s => (s[2] * s[3] - s[1] * s[4]) / (s[0] * s[2] - s[1] * s[1])), n = c[9] + c[10], t = (c[9] - c[10]) / Math.sqrt(n); B.forEach((b, i) => { const l = Math.min(c[i], 420) / 420 * 212; b.setAttribute("y", 230 - l); b.setAttribute("height", l); });
        o.textContent = `Vrai effet de l'aide : 0. Saut mesuré : ${fr(M[0] - M[1], 2)}. Familles qui trichent : ${m} sur ${fr(N, 0)}. Tranche juste sous le seuil : ${c[9]}\u00a0; juste au-dessus : ${c[10]}. ` + (t > 1.96 ? "Il y a trop de monde sous le seuil : le comptage donne l'alerte." : m ? "Le comptage ne voit rien d'anormal, et pourtant des familles trichent." : "Personne ne triche : le saut vient du hasard.");
      }
      trace();
    },

    /* jumeau : deux donneurs, un poids, un vrai effet ; jumeau (8.2) et suivi d'avant (8.4) */
    jumeau(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Un pays touché, deux donneurs et leur mélange"), T = Array.from({ length: 12 }, (_, i) => i + 1), L = [0, 1.2, 0.6, 2.1, 1.7, 3.0, 2.4, 3.6, 4.4, 4.1, 5.2, 6.0], px = t => 30 + (t - 1) / 11 * (W - 120), py = v => 262 - v / 26 * 246, A = L.map(l => 4 + 0.6 * l), B = L.map(l => 12 + 1.8 * l), V = L.map(l => 0.4 * (4 + 0.6 * l) + 0.6 * (12 + 1.8 * l)); el("line", { x1: 20, x2: W - 84, y1: 262, y2: 262, class: "axe" }, svg); el("line", { x1: px(8.5), x2: px(8.5), y1: 30, y2: 262, class: "grille" }, svg); txt(svg, px(8.5), 22, "choc", { "text-anchor": "middle" }); [1, 8, 12].forEach(t => txt(svg, px(t), 284, fr(t, 0), { "text-anchor": "middle" })); const c = v => chemin(v.map((y, i) => [px(T[i]), py(y)])); [[A, "A"], [B, "B"]].forEach(([v, n]) => { el("path", { d: c(v), class: "reference", fill: "none" }, svg); txt(svg, px(12) + 8, py(v[11]) + 5, n); }); const J = el("path", { class: "courbe" }, svg), Z = el("path", { class: "droite", fill: "none" }, svg), tj = txt(svg, 0, 0, "jumeau"), tz = txt(svg, 0, 0, "touché");
      let w = 80, e = -4; const d = commandes(fig); curseur(d, "Poids du donneur A, en %", 0, 100, 5, w, 0, v => { w = v; trace(); }); curseur(d, "Vrai effet du choc", -6, 3, 1, e, 0, v => { e = v; trace(); }); const o = sortie(d);
      function trace() {
        const p = w / 100, j = A.map((a, i) => p * a + (1 - p) * B[i]), z = V.map((v, i) => v + (i > 7 ? e : 0)), g = z.map((v, i) => v - j[i]), er = Math.sqrt(g.slice(0, 8).reduce((s, v) => s + v * v, 0) / 8), ef = g.slice(8).reduce((s, v) => s + v, 0) / 4; J.setAttribute("d", c(j)); Z.setAttribute("d", c(z)); let y1 = py(j[11]) + 5, y2 = py(z[11]) + 5; if (Math.abs(y1 - y2) < 17) { const m = (y1 + y2) / 2, s = y1 <= y2 ? 1 : -1; y1 = m - 8.5 * s; y2 = m + 8.5 * s; } [[tj, y1], [tz, y2]].forEach(([t, y]) => { t.setAttribute("x", px(12) + 8); t.setAttribute("y", y); });
        o.textContent = `Erreur avant le choc : ${fr(er, 2)}. Effet mesuré : ${fr(ef, 1)}, pour un vrai effet de ${fr(e, 0)}. ` + (er < 0.01 ? "Le jumeau suit parfaitement le pays avant le choc, et l'effet est juste." : er < 1 ? "Le suivi est presque bon : l'erreur sur l'effet est petite." : "Le jumeau ne suit pas le pays avant le choc : l'effet mesuré ne vaut rien.");
      }
      trace();
    },

    /* surajustement : aucun effet, un facteur commun (8.3) ; poids calculés sur peu ou beaucoup de dates */
    surajustement(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Écart entre une unité et son jumeau, avant et après une date"), py = v => 130 - Math.max(-6, Math.min(6, v)) * 18; el("line", { x1: 30, x2: W - 14, y1: py(0), y2: py(0), class: "axe" }, svg); const V = el("line", { y1: 20, y2: 244, class: "grille" }, svg), tv = txt(svg, 0, 268, "fausse date du choc", { "text-anchor": "middle" }), C = el("path", { class: "courbe" }, svg), D = el("path", { class: "droite", fill: "none" }, svg); txt(svg, 24, py(0) + 5, "0", { "text-anchor": "end" });
      function poids(y, X) { const J = X.length, E = X.map(x => x.map((v, t) => v - y[t])), M = E.map(a => E.map(b => a.reduce((s, v, t) => s + v * b[t], 0))); let P = [0], w = Array(J).fill(0); M.forEach((r, i) => { if (r[i] < M[P[0]][P[0]]) P = [i]; }); w[P[0]] = 1; const tr = M.reduce((s, r, i) => s + r[i], 0) / J, res = A => { const n = A.length, Q = A.map(r => [...r, 1]); for (let i = 0; i < n; i++) { let p = i; for (let k = i + 1; k < n; k++) if (Math.abs(Q[k][i]) > Math.abs(Q[p][i])) p = k; [Q[i], Q[p]] = [Q[p], Q[i]]; for (let k = 0; k < n; k++) if (k !== i) { const m = Q[k][i] / Q[i][i]; for (let j = i; j <= n; j++) Q[k][j] -= m * Q[i][j]; } } return Q.map((r, i) => r[n] / r[i]); }; for (let n = 0; n < 200; n++) { const r = M.map(l => l.reduce((s, v, j) => s + v * w[j], 0)), q = r.reduce((s, v, j) => s + v * w[j], 0); let j = -1, m = -1e-9 * tr; r.forEach((v, i) => { if (!P.includes(i) && v - q < m) { m = v - q; j = i; } }); if (j < 0 || P.length >= y.length) break; P.push(j); for (let k = 0; k < 99; k++) { const z = res(P.map(a => P.map(b => M[a][b]))), t = z.reduce((a, b) => a + b, 0), s = z.map(v => v / t); if (!s.every(Number.isFinite)) { P.pop(); break; } if (Math.min(...s) > 1e-12) { w = Array(J).fill(0); P.forEach((p, i) => { w[p] = s[i]; }); break; } const v0 = P.map(p => w[p]), a = Math.min(...s.map((v, i) => v <= 1e-12 ? v0[i] / (v0[i] - v) : Infinity)), v = v0.map((b, i) => b + a * (s[i] - b)); w = Array(J).fill(0); P = P.filter((p, i) => { if (v[i] > 1e-12) { w[p] = v[i]; return true; } return false; }); } } return w; }
      let T = 4, J = 20, z = 1; const d = commandes(fig); curseur(d, "Dates avant", 3, 40, 1, T, 0, v => { T = v; trace(); }); curseur(d, "Nombre de donneurs", 2, 30, 1, J, 0, v => { J = v; trace(); }); curseur(d, "Numéro de l'échantillon", 1, 20, 1, z, 0, v => { z = v; trace(); }); const o = sortie(d);
      function tirer(z) {
        let g = 20270408 + 7919 * z; const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; }, nr = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); }, m = Array.from({ length: 31 }, () => 1 + 0.5 * nr()), Y = m.map(() => []); let l = 0; for (let t = 0; t < 45; t++) { l += nr(); m.forEach((c, i) => Y[i].push(l * c + nr())); } const S = Y.slice(0, J + 1).map(y => y.slice(40 - T)), w = poids(S[0].slice(0, T), S.slice(1).map(x => x.slice(0, T))), e = S[0].map((v, t) => v - w.reduce((s, p, j) => s + p * S[j + 1][t], 0)); return e;
      }
      function trace() {
        const e = tirer(z), n = T + 5, px = t => 34 + t / (n - 1) * (W - 56), er = v => Math.sqrt(v.reduce((s, x) => s + x * x, 0) / v.length), a = er(e.slice(0, T)), b = er(e.slice(T)), Q = Array.from({ length: 20 }, (_, i) => tirer(i + 1)), qa = Q.reduce((s, v) => s + er(v.slice(0, T)), 0) / 20, qb = Q.reduce((s, v) => s + er(v.slice(T)), 0) / 20, P = e.map((v, t) => [px(t), py(v)]); C.setAttribute("d", chemin(P.slice(0, T))); D.setAttribute("d", chemin(P.slice(T - 1))); const x = px(T - 0.5); V.setAttribute("x1", x); V.setAttribute("x2", x); tv.setAttribute("x", Math.min(x, 470));
        o.textContent = `Aucun choc n'a eu lieu. Erreur avant : ${fr(a, 2)}. Erreur après : ${fr(b, 2)}. En moyenne sur 20 échantillons : ${fr(qa, 2)} avant, ${fr(qb, 2)} après. ` + (qb > 2 * qa ? "Le suivi d'avant est trop beau : les poids copient du hasard." : qb > 1.3 * qa ? "L'erreur grandit après la date : le suivi d'avant est un peu trop beau." : "Le suivi d'avant annonce bien l'erreur d'après.");
      }
      trace();
    },

    /* exposer : deux régions, deux secteurs ; exposition (9.1) */
    exposer(fig) {
      const W = 560, H = 250, svg = cadre(fig, W, H, "Exposition de deux régions au même choc"), x0 = 96, px = v => x0 + v / 20 * (W - x0 - 60), R = [["Région A", 34], ["Région B", 134]].map(([n, y]) => { txt(svg, 8, y + 34, n); const a = el("rect", { x: x0, y, height: 52, class: "barres" }, svg), b = el("rect", { y, height: 52, class: "barres b1" }, svg), t = txt(svg, 0, y + 32, ""); return [a, b, t]; }); el("line", { x1: x0, x2: x0, y1: 20, y2: 200, class: "axe" }, svg); [0, 5, 10, 15, 20].forEach(v => txt(svg, px(v), 226, fr(v, 0), { "text-anchor": "middle" })); let a = 60, b = 20, g = 10, h = 2; const d = commandes(fig); curseur(d, "Part du textile en A, en %", 0, 100, 10, a, 0, v => { a = v; trace(); }); curseur(d, "Part du textile en B, en %", 0, 100, 10, b, 0, v => { b = v; trace(); }); curseur(d, "Choc du textile", 0, 20, 1, g, 0, v => { g = v; trace(); }); curseur(d, "Choc des machines", 0, 20, 1, h, 0, v => { h = v; trace(); }); const o = sortie(d);
      function trace() { const z = [a, b].map((s, i) => { const u = s * g / 100, v = (100 - s) * h / 100, [p, q, t] = R[i]; p.setAttribute("width", px(u) - x0); q.setAttribute("x", px(u)); q.setAttribute("width", px(u + v) - px(u)); t.setAttribute("x", px(u + v) + 6); t.textContent = fr(u + v, 1); return u + v; }), e = z[0] - z[1]; o.textContent = `Exposition de A : ${fr(z[0], 1)}. Exposition de B : ${fr(z[1], 1)}. ` + (Math.abs(e) < 0.05 ? (a === b ? "Les régions ont la même structure : l'instrument ne les distingue pas." : "Les deux chocs sont égaux : l'instrument ne distingue plus les régions.") : `Écart : ${fr(Math.abs(e), 1)}. Il vient de deux choses : des parts différentes, et des chocs différents.`); }
      trace();
    },

    /* fauxchocs : aucun effet, erreurs communes par secteur ; test habituel et test par secteur (9.7) */
    fauxchocs(fig) {
      const W = 560, H = 250, svg = cadre(fig, W, H, "Part des faux effets trouvés par deux tests"), py = v => 196 - v * 170, B = [["test habituel", 150, "barres b1"], ["test par secteur", 370, "barres"]].map(([n, x, c]) => { txt(svg, x + 45, 222, n, { "text-anchor": "middle" }); return [el("rect", { x, width: 90, class: c }, svg), txt(svg, x + 45, 0, "", { "text-anchor": "middle" })]; }); el("line", { x1: 50, x2: W - 14, y1: 196, y2: 196, class: "axe" }, svg); el("line", { x1: 50, x2: W - 14, y1: py(0.05), y2: py(0.05), class: "reference" }, svg); txt(svg, 44, py(0.05) + 5, "5 %", { "text-anchor": "end" });
      let K = 10, q = 80; const d = commandes(fig); curseur(d, "Nombre de secteurs", 5, 150, 5, K, 0, v => { K = v; trace(); }); curseur(d, "Erreur commune aux mêmes secteurs, en %", 0, 100, 10, q, 0, v => { q = v; trace(); }); const o = sortie(d);
      function trace() {
        let s = 20270409; const u = () => { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; return (s + 0.5) / 4294967296; }, nr = () => { const a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); }, n = 100, N = 300, k = Math.sqrt(K), P = Array.from({ length: n }, () => { const l = Array.from({ length: K }, () => { const a = -Math.log(u()); return u() < 0.5 ? a : 1e-9; }), t = l.reduce((a, b) => a + b, 0); return l.map(v => v / t * k); }), m = P[0].map((_, j) => P.reduce((a, l) => a + l[j], 0)), M = m.reduce((a, b) => a + b, 0), c = v => { const a = v.reduce((x, y) => x + y, 0) / n; return v.map(x => x - a); }, f = [0, 0], a1 = Math.sqrt(q / 100), a2 = Math.sqrt(1 - q / 100);
        for (let b = 0; b < N; b++) { const g = Array.from({ length: K }, nr), e = Array.from({ length: K }, nr), z = c(P.map(l => l.reduce((t, v, j) => t + v * g[j], 0))), y = c(P.map(l => a1 * l.reduce((t, v, j) => t + v * e[j], 0) + a2 * nr())), D = z.reduce((t, v) => t + v * v, 0), h = z.reduce((t, v, i) => t + v * y[i], 0) / D, r = y.map((v, i) => v - h * z[i]), mg = g.reduce((t, v, j) => t + v * m[j], 0) / M; let A = 0, C = 0; z.forEach((v, i) => { A += (v * r[i]) ** 2; }); g.forEach((v, j) => { let t = 0; for (let i = 0; i < n; i++) t += P[i][j] * r[i]; C += ((v - mg) * t) ** 2; }); [A * n / (n - 2), C].forEach((v, i) => { if (Math.abs(h) * D > 1.96 * Math.sqrt(v)) f[i]++; }); }
        const p = f.map(v => v / N); B.forEach(([b, t], i) => { b.setAttribute("y", py(p[i])); b.setAttribute("height", 196 - py(p[i])); t.setAttribute("y", py(p[i]) - 8); t.textContent = fr(100 * p[i], 0) + "\u00a0%"; });
        o.textContent = `Le choc n'a aucun effet, mais le test habituel en trouve un ${fr(100 * p[0], 0)} fois sur 100. ` + (q === 0 ? "Sans erreur commune, le test habituel fait à peu près ce qu'il promet. " + (p[1] > 0.12 ? "Mais le test par secteur se trompe : il y a trop peu de secteurs." : "") : p[1] > 0.12 ? "Le test par secteur se trompe trop aussi : il y a trop peu de secteurs." : p[0] > 0.12 ? "Le test par secteur est bien plus proche des 5 % promis." : "Avec beaucoup de secteurs, l'écart entre les deux tests devient petit.");
      }
      trace();
    },

    /* valeure : liens nécessaires pour expliquer un rapport de risques (10.9) */
    valeure(fig) {
      const W = 560, H = 320, M = 30, lg = v => Math.log(v) / Math.log(M), px = v => 50 + lg(v) * (W - 74), py = v => H - 46 - lg(v) * (H - 80), svg = cadre(fig, W, H, "Liens qu'une cause cachée devrait avoir pour expliquer tout le risque"); el("line", { x1: 50, x2: W - 24, y1: py(1), y2: py(1), class: "axe" }, svg); el("line", { x1: 50, x2: 50, y1: 30, y2: py(1), class: "axe" }, svg); [1, 2, 5, 10, 30].forEach(v => { txt(svg, px(v), H - 28, fr(v, 0), { "text-anchor": "middle" }); txt(svg, 44, py(v) + 5, fr(v, 0), { "text-anchor": "end" }); }); txt(svg, W - 24, H - 8, "lien avec l'exposition (fois)", { "text-anchor": "end" }); txt(svg, 50, 20, "lien avec le risque (fois)"); const C = el("path", { class: "courbe" }, svg), E = el("circle", { r: 5, class: "points" }, el("g", { class: "points" }, svg)), P = el("circle", { r: 6, class: "cible" }, svg);
      let r = 9, a = 4, b = 4; const d = commandes(fig); curseur(d, "Rapport de risques observé", 1.2, 12, 0.2, r, 1, v => { r = v; trace(); }); curseur(d, "Lien de la cause cachée avec l'exposition", 1, 30, 0.5, a, 1, v => { a = v; trace(); }); curseur(d, "Lien de la cause cachée avec le risque", 1, 30, 0.5, b, 1, v => { b = v; trace(); }); const o = sortie(d);
      function trace() { const L = []; for (let i = 0; i <= 200; i++) { const x = M ** (i / 200), y = r * (x - 1) / (x - r); if (x > r && y <= M && y >= 1) L.push([px(x), py(y)]); } C.setAttribute("d", chemin(L)); const e = r + Math.sqrt(r * (r - 1)), m = a * b / (a + b - 1); E.setAttribute("cx", px(e)); E.setAttribute("cy", py(e)); P.setAttribute("cx", px(a)); P.setAttribute("cy", py(b)); o.textContent = `Valeur E : ${fr(e, 1)}. Votre cause cachée peut créer, au plus, un rapport de ${fr(m, 1)}. ` + (m >= r ? `C'est assez pour expliquer les ${fr(r, 1)} observés.` : `Il en faut ${fr(r, 1)} : elle ne suffit pas.`); }
      trace();
    },

    /* truquees : n paires, tirage truqué de cote Gamma (10.10) */
    truquees(fig) {
      const W = 560, H = 278, svg = cadre(fig, W, H, "Nombre de paires favorables sans effet, dans le pire des cas"), G = el("g", {}, svg); el("line", { x1: 30, x2: W - 14, y1: 220, y2: 220, class: "axe" }, svg); const t0 = txt(svg, 30, 242, "0", { "text-anchor": "middle" }), t1 = txt(svg, 0, 242, "", { "text-anchor": "middle" }), t2 = txt(svg, 0, 242, "", { "text-anchor": "middle" }); txt(svg, W - 14, 264, "paires où la traitée fait mieux", { "text-anchor": "end" });
      const loi = (n, q) => { const L = [(1 - q) ** n]; for (let i = 1; i <= n; i++) L.push(L[i - 1] * (n - i + 1) / i * q / (1 - q)); return L; }, queue = (n, m, g) => loi(n, g / (1 + g)).slice(m).reduce((s, v) => s + v, 0); let n = 10, q = 90, g = 1; const d = commandes(fig); curseur(d, "Nombre de paires", 10, 100, 10, n, 0, v => { n = v; trace(); }); curseur(d, "Part des paires favorables, en %", 50, 100, 5, q, 0, v => { q = v; trace(); }); curseur(d, "Tirage truqué, Γ", 1, 6, 0.1, g, 1, v => { g = v; trace(); }); const o = sortie(d);
      function trace() { const m = Math.round(n * q / 100), L = loi(n, g / (1 + g)), h = Math.max(...L), w = (W - 60) / (n + 1); G.replaceChildren(); L.forEach((v, i) => { const y = v / h * 190; if (y > 0.3) el("rect", { x: 34 + i * w, y: 220 - y, width: Math.max(1, w - 1.5), height: y, class: i >= m ? "barres b1" : "barres" }, G); }); const c = i => 34 + (i + 0.5) * w; t0.setAttribute("x", c(0)); t1.setAttribute("x", c(m)); t1.textContent = fr(m, 0); t2.setAttribute("x", c(n)); t2.textContent = n - m > n / 12 ? fr(n, 0) : ""; const p = queue(n, m, g); let a = 1, z = 200; if (queue(n, m, 1) < 0.05) for (let i = 0; i < 60; i++) { const k = (a + z) / 2; if (queue(n, m, k) < 0.05) a = k; else z = k; } o.textContent = `La traitée fait mieux dans ${fr(m, 0)} paires sur ${fr(n, 0)}. Dans le pire des cas, p = ${p < 0.001 ? "moins de 0,001" : fr(p, 3)}. ` + (queue(n, m, 1) >= 0.05 ? "Même avec un tirage honnête, le hasard suffit." : `La conclusion tient jusqu'à Γ = ${fr(a, 2)}.` + (p >= 0.05 ? " Ici, elle est tombée." : "")); }
      trace();
    },

    /* pertes : cinq nombres, trois pertes (D-EST, chapitre 1) */
    pertes(fig) {
      const W = 560, H = 260, svg = cadre(fig, W, H, "Cinq nombres, et trois façons de les résumer"), px = v => 30 + (v + 10) / 40 * (W - 60), Y = [1, 2, 3, 4]; el("line", { x1: 24, x2: W - 24, y1: 196, y2: 196, class: "axe" }, svg); [-10, 0, 10, 20, 30].forEach(v => txt(svg, px(v), 220, fr(v, 0), { "text-anchor": "middle" })); const g = el("g", { class: "points" }, svg); Y.forEach(v => el("circle", { cx: px(v), cy: 196, r: 5 }, g)); const P = el("circle", { cy: 196, r: 7, class: "cible" }, svg), M = [["moyenne", 40, "courbe"], ["Huber", 84, "droite"], ["médiane", 128, "reference"]].map(([n, y, c]) => [el("line", { y1: y + 6, y2: 196, class: c }, svg), txt(svg, 0, y, n)]);
      let a = 20, c = 3; const d = commandes(fig); curseur(d, "Cinquième nombre", -10, 30, 0.5, a, 1, v => { a = v; trace(); }); curseur(d, "Limite c de Huber", 0.5, 30, 0.5, c, 1, v => { c = v; trace(); }); const o = sortie(d);
      function trace() { const y = [...Y, a], m = y.reduce((s, v) => s + v, 0) / 5, q = [...y].sort((u, v) => u - v)[2]; let lo = -10, hi = 30; for (let i = 0; i < 60; i++) { const t = (lo + hi) / 2; if (y.reduce((s, v) => s + Math.max(-c, Math.min(v - t, c)), 0) > 0) lo = t; else hi = t; } const h = (lo + hi) / 2; [m, h, q].forEach((v, i) => { M[i][0].setAttribute("x1", px(v)); M[i][0].setAttribute("x2", px(v)); const g = i ? v < m : m < h; M[i][1].setAttribute("x", px(v) + (g ? -6 : 6)); M[i][1].setAttribute("text-anchor", g ? "end" : "start"); }); P.setAttribute("cx", px(a)); const k = y.filter(v => Math.abs(v - h) > c + 1e-9).length; o.textContent = `Moyenne : ${fr(m, 2)}. Huber : ${fr(h, 2)}. Médiane : ${fr(q, 2)}. ` + (k ? `Huber coupe ${k === 1 ? "un écart" : k + " écarts"}.` : "Huber ne coupe rien : il donne la moyenne."); }
      trace();
    },

    /* newtonpas : Newton sur ln cosh, départ et longueur du pas (1.9) */
    newtonpas(fig) {
      const W = 560, H = 270, X = 4, svg = cadre(fig, W, H, "Pas de Newton sur la courbe de la perte"), Q = v => Math.abs(v) + Math.log1p(Math.exp(-2 * Math.abs(v))) - Math.LN2, px = v => W / 2 + v / X * (W / 2 - 24), py = v => 214 - v / 3.6 * 186; el("line", { x1: 24, x2: W - 24, y1: 214, y2: 214, class: "axe" }, svg); [-4, -2, 0, 2, 4].forEach(v => txt(svg, px(v), 238, fr(v, 0), { "text-anchor": "middle" })); el("path", { class: "courbe", d: chemin(Array.from({ length: 161 }, (_, i) => { const v = -X + i / 160 * 2 * X; return [px(v), py(Q(v))]; })) }, svg); const T = el("path", { class: "droite" }, svg), G = el("g", { class: "points" }, svg), D = el("circle", { r: 7, class: "cible" }, svg);
      let s = 1, p = 1, n = 3; const d = commandes(fig); curseur(d, "Point de départ", -3, 3, 0.1, s, 1, v => { s = v; trace(); }); curseur(d, "Longueur du pas", 0.1, 1, 0.1, p, 1, v => { p = v; trace(); }); curseur(d, "Nombre de pas", 0, 10, 1, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() { const L = [s]; let fui = false; for (let i = 0; i < n; i++) { const t = L[L.length - 1], u = t - p * Math.sinh(2 * t) / 2; L.push(u); if (Math.abs(u) > X) { fui = true; break; } } const V = L.filter(v => Math.abs(v) <= X); G.replaceChildren(); V.slice(1).forEach(v => el("circle", { cx: px(v), cy: py(Q(v)), r: 4.5 }, G)); T.setAttribute("d", chemin(V.map(v => [px(v), py(Q(v))]))); D.setAttribute("cx", px(s)); D.setAttribute("cy", py(Q(s))); const z = L[L.length - 1], e = Math.abs(z), g = v => Math.abs(v) >= 1000 ? "plus de 1\u202f000 en taille" : fr(v, 2); o.textContent = "Chemin : " + L.slice(0, 5).map(g).join(" ; ") + (L.length > 5 ? " ; …" : "") + ". " + (fui ? "Newton sort du dessin : il s'éloigne du minimum. Prenez un pas plus court, ou un départ plus proche." : e < 0.005 ? "Newton est arrivé au minimum." : `Distance au minimum : ${fr(e, 2)}.`); }
      trace();
    },

    /* vraisemblable : trois durées et une loi exponentielle (D-EST, chapitre 2) */
    vraisemblable(fig) {
      const W = 560, H = 330, svg = cadre(fig, W, H, "Densité de trois observations, et log-vraisemblance"), Y = [2, 3, 7], px = v => 40 + v / 12 * (W - 60), py = v => 140 - v / 0.6 * 110, qx = v => 40 + (v - 1) / 11 * (W - 60), qy = v => 296 - (v + 12) / 5 * 100, l = m => -3 * Math.log(m) - 12 / m; el("line", { x1: 40, x2: W - 20, y1: 140, y2: 140, class: "axe" }, svg); el("line", { x1: 40, x2: W - 20, y1: 296, y2: 296, class: "axe" }, svg); [0, 2, 3, 7, 12].forEach(v => txt(svg, px(v), 160, fr(v, 0), { "text-anchor": "middle" })); [1, 4, 8, 12].forEach(v => txt(svg, qx(v), 316, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 20, 20, "densité des trois durées", { "text-anchor": "end" }); txt(svg, W - 20, 186, "log-vraisemblance, selon la durée moyenne", { "text-anchor": "end" });
      const C = el("path", { class: "courbe" }, svg), T = Y.map(y => el("line", { x1: px(y), x2: px(y), y1: 140, class: "droite" }, svg)); el("path", { class: "courbe", d: chemin(Array.from({ length: 150 }, (_, i) => { const m = 1 + i / 149 * 11; return [qx(m), qy(Math.max(-12, l(m)))]; }).filter(p => p[1] < 296)) }, svg); const P = el("circle", { r: 7, class: "cible" }, svg);
      let m = 2; const d = commandes(fig); curseur(d, "Durée moyenne supposée, en mois", 1, 12, 0.1, m, 1, v => { m = v; trace(); }); const o = sortie(d);
      function trace() { const g = y => Math.exp(-y / m) / m; C.setAttribute("d", chemin(Array.from({ length: 121 }, (_, i) => [px(i / 10), py(Math.min(0.6, g(i / 10)))]))); T.forEach((t, i) => t.setAttribute("y2", py(g(Y[i])))); P.setAttribute("cx", qx(m)); P.setAttribute("cy", qy(Math.max(-12, l(m)))); o.textContent = `Densités : ${Y.map(y => fr(g(y), 3)).join(" ; ")}. Log-vraisemblance : ${fr(l(m), 2)}. ` + (Math.abs(m - 4) < 0.05 ? "C'est le sommet : la durée moyenne la plus vraisemblable est de 4 mois." : m < 4 ? "La durée de 7 mois devient presque impossible : essayez une moyenne plus grande." : "Les durées de 2 et 3 mois deviennent moins probables : essayez une moyenne plus petite."); }
      trace();
    },

    /* colline : log-vraisemblance d'une proportion selon n */
    colline(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Log-vraisemblance d'une proportion, comparée à son maximum"), px = v => 40 + v * (W - 74), py = v => 30 + Math.min(6, -v) / 6 * 190, X = [0, 0.25, 0.5, 0.75, 1]; el("line", { x1: 40, x2: W - 20, y1: 220, y2: 220, class: "axe" }, svg); X.forEach(v => txt(svg, px(v), 242, fr(100 * v, 0) + "\u00a0%", { "text-anchor": "middle" })); el("line", { x1: 40, x2: W - 20, y1: py(-1.92), y2: py(-1.92), class: "reference" }, svg); const Q = el("path", { class: "trajet" }, svg), C = el("path", { class: "courbe" }, svg), I = el("line", { y1: 220, y2: 220, class: "accepte" }, svg), M = el("circle", { cy: 30, r: 6, class: "cible" }, svg);
      let n = 20, q = 30; const d = commandes(fig); curseur(d, "Nombre d'observations", 10, 1000, 10, n, 0, v => { n = v; trace(); }); curseur(d, "Part de oui, en %", 10, 90, 10, q, 0, v => { q = v; trace(); }); const o = sortie(d);
      function trace() { const p = q / 100, l = v => n * (p * Math.log(v / p) + (1 - p) * Math.log((1 - v) / (1 - p))), s = Math.sqrt(p * (1 - p) / n), D = F => { const L = []; for (let i = 1; i < 1000; i++) { const v = i / 1000, y = F(v); if (y > -6) L.push([px(v), py(y)]); } return chemin(L); }, z = (a, b) => { for (let i = 0; i < 60; i++) { const m = (a + b) / 2; if (l(m) < -1.92) a = m; else b = m; } return (a + b) / 2; }; C.setAttribute("d", D(l)); Q.setAttribute("d", D(v => -(((v - p) / s) ** 2) / 2)); const a = z(1e-9, p), b = z(1 - 1e-9, p); I.setAttribute("x1", px(a)); I.setAttribute("x2", px(b)); M.setAttribute("cx", px(p)); o.textContent = `Écart-type : ${fr(100 * s, 1)} points. Valeurs vraisemblables, à 95 % : de ${fr(100 * a, 1)} à ${fr(100 * b, 1)} %. ` + (n < 60 ? "La colline est large et penchée : la parabole la suit mal." : n < 300 ? "La colline ressemble à une parabole." : "La colline est pointue : les données parlent fort."); }
      trace();
    },

    /* troismesures : distance, pente et hauteur sur la même colline (D-EST, chapitre 3) */
    troismesures(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Log-vraisemblance d'une part, avec les trois mesures entre le sommet et la valeur testée"), px = v => 40 + v * (W - 72); el("line", { x1: 40, x2: W - 20, y1: 250, y2: 250, class: "axe" }, svg); [0, 0.25, 0.5, 0.75, 1].forEach(v => txt(svg, px(v), 274, fr(100 * v, 0) + "\u00a0%", { "text-anchor": "middle" })); const cp = el("clipPath", { id: "coupe-mesures" }, svg); el("rect", { x: 40, y: 0, width: W - 60, height: 250 }, cp); const C = el("path", { class: "courbe" }, svg), Z = el("g", { "clip-path": "url(#coupe-mesures)" }, svg), D = el("line", { y1: 34, y2: 34, class: "accepte" }, svg), P = el("path", { class: "trajet" }, Z), V = el("line", { y1: 40, class: "droite" }, svg), M = el("circle", { r: 6, cy: 40, class: "cible" }, svg), Q = el("circle", { r: 6, class: "cible" }, svg);
      let p = 30, q = 50, n = 20; const d = commandes(fig); curseur(d, "Part observée, en %", 10, 90, 5, p, 0, v => { p = v; trace(); }); curseur(d, "Part testée, en %", 10, 90, 5, q, 0, v => { q = v; trace(); }); curseur(d, "Nombre d'observations", 20, 200, 20, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() { const a = p / 100, b = q / 100, l = v => n * (a * Math.log(v / a) + (1 - a) * Math.log((1 - v) / (1 - a))), h = l(b), B = Math.max(3, -1.35 * h), py = v => 40 + Math.min(1, -v / B) * 210, s = n * (a / b - (1 - a) / (1 - b)), w = (a - b) ** 2 * n / (a * (1 - a)), m = (a - b) ** 2 * n / (b * (1 - b)), r = Math.max(0, -2 * h), L = []; for (let i = 1; i < 500; i++) { const v = i / 500, y = l(v); if (y > -B) L.push([px(v), py(y)]); } C.setAttribute("d", chemin(L)); D.setAttribute("x1", px(a)); D.setAttribute("x2", px(b)); V.setAttribute("x1", px(b)); V.setAttribute("x2", px(b)); V.setAttribute("y2", py(h)); M.setAttribute("cx", px(a)); Q.setAttribute("cx", px(b)); Q.setAttribute("cy", py(h)); const t = v => 40 - (h + s * (v - b)) / B * 210; P.setAttribute("d", chemin([b - 0.12, b + 0.12].map(v => [px(v), t(v)]))); const k = [w, m, r].filter(v => v > 3.8415).length; o.textContent = `Wald, la distance : ${fr(w, 2)}. Score, la pente : ${fr(m, 2)}. Rapport, la hauteur : ${fr(r, 2)}. ` + (a === b ? "Vous testez le sommet : les trois tests sont nuls." : k === 3 ? "Les trois dépassent 3,84 : on rejette." : k ? "Les tests ne sont pas d'accord : le seuil de 3,84 passe entre eux." : "Aucun ne dépasse 3,84 : on ne rejette pas."); }
      trace();
    },

    /* ecritures : une même hypothèse, trois écritures pour Wald (loi exponentielle, moyenne observée de 4 mois) */
    ecritures(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Statistiques de test pour une même hypothèse, écrite de trois façons"), N = ["Wald, durée", "Wald, logarithme", "Wald, taux", "rapport"], g = 190, px = v => g + Math.min(1, v / 12) * (W - g - 80), R = N.map((t, i) => { txt(svg, g - 10, 48 + 48 * i, t, { "text-anchor": "end" }); return [el("rect", { x: g, y: 28 + 48 * i, height: 28, class: "barres" + (i === 3 ? " b1" : "") }, svg), txt(svg, W - 8, 48 + 48 * i, "", { "text-anchor": "end" })]; }); el("line", { x1: g, x2: g, y1: 16, y2: 214, class: "axe" }, svg); el("line", { x1: px(3.8415), x2: px(3.8415), y1: 16, y2: 220, class: "reference" }, svg); txt(svg, px(3.8415), 244, "seuil : 3,84", { "text-anchor": "middle" });
      let m = 8, n = 3; const d = commandes(fig); curseur(d, "Durée moyenne testée, en mois", 1, 16, 0.5, m, 1, v => { m = v; trace(); }); curseur(d, "Nombre d'observations", 3, 60, 1, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() { const T = [n * (1 - m / 4) ** 2, n * Math.log(4 / m) ** 2, n * (1 - 4 / m) ** 2, 2 * n * (Math.log(m / 4) + 4 / m - 1)].map(v => Math.max(0, v)), k = T.slice(0, 3).filter(v => v > 3.8415).length; T.forEach((v, i) => { R[i][0].setAttribute("width", Math.max(1, px(v) - g)); R[i][1].textContent = fr(v, 1); }); o.textContent = "Durée observée : 4 mois en moyenne. " + (m === 4 ? "Vous testez la valeur observée : tout est nul." : k === 0 ? "Les trois écritures de Wald ne rejettent pas. " : k === 3 ? "Les trois écritures de Wald rejettent. " : "Les trois écritures de Wald ne donnent pas la même décision. ") + (m === 4 ? "" : `Le rapport de vraisemblance donne ${fr(T[3], 1)}, quelle que soit l'écriture.`); }
      trace();
    },

    /* croyance : erreur que la loi croit, erreur réelle, selon la dispersion (D-EST, chapitre 4) */
    croyance(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Distribution de l'estimation : celle que la loi croit, et la vraie"), px = v => W / 2 + v / 7 * (W / 2 - 24), py = v => 220 - v / 0.82 * 170, phi = (v, s) => Math.exp(-((v / s) ** 2) / 2) / (s * Math.sqrt(2 * Math.PI)), pts = (s, a, b) => Array.from({ length: 161 }, (_, i) => { const v = a + i / 160 * (b - a); return [px(v), py(phi(v, s))]; }); const G = el("path", { class: "aire-diagonale" }, svg), D = el("path", { class: "aire-diagonale" }, svg); [G, D].forEach(p => p.setAttribute("fill-opacity", 0.35)); el("line", { x1: 20, x2: W - 20, y1: 220, y2: 220, class: "axe" }, svg); [-1.96, 1.96].forEach(v => el("line", { x1: px(v), x2: px(v), y1: 40, y2: 220, class: "reference" }, svg)); el("path", { class: "reference", d: chemin(pts(1, -7, 7)) }, svg); const C = el("path", { class: "courbe" }, svg); txt(svg, px(-1.96), 242, "\u22121,96", { "text-anchor": "middle" }); txt(svg, px(1.96), 242, "1,96", { "text-anchor": "middle" }); txt(svg, W / 2, 272, "erreur, en écarts-types de la loi", { "text-anchor": "middle" }); txt(svg, 20, 24, "tirets : ce que la loi croit"); txt(svg, W - 20, 24, "trait plein : la vérité", { "text-anchor": "end" });
      let f = 4; const d = commandes(fig); curseur(d, "Dispersion : variance réelle, divisée par celle de la loi", 0.5, 9, 0.5, f, 1, v => { f = v; trace(); }); const o = sortie(d), P = x => { let s = 0; const h = x / 400; for (let i = 0; i <= 400; i++) s += (i === 0 || i === 400 ? 1 : i % 2 ? 4 : 2) * phi(i * h, 1); return 2 * s * h / 3; };
      function trace() { const s = Math.sqrt(f), q = (a, b) => chemin([[px(a), py(0)], ...pts(s, a, b), [px(b), py(0)]]) + "Z", c = P(1.96 / s); C.setAttribute("d", chemin(pts(s, -7, 7))); G.setAttribute("d", q(-7, -1.96)); D.setAttribute("d", q(1.96, 7)); o.textContent = `Le vrai écart-type vaut ${fr(s, 2)} fois celui de la loi. L'intervalle à 95 % contient la vraie valeur dans ${fr(100 * c, 0)} % des cas. Un effet nul est déclaré « significatif » dans ${fr(100 * (1 - c), 0)} % des cas. ` + (f === 1 ? "La loi dit vrai." : f < 1 ? "La loi est trop prudente." : "La loi est trop sûre d'elle."); }
      trace();
    },

    /* moyennesurvit : vraie loi gamma de moyenne 1 ; loi exponentielle ou lognormale estimée */
    moyennesurvit(fig) {
      const W = 560, H = 300, svg = cadre(fig, W, H, "Vraie densité, et deux lois estimées, avec leurs moyennes"), px = v => 30 + v / 3.2 * (W - 56), py = v => 236 - Math.min(1.35, v) / 1.35 * 190, monte = (x, g, h) => { let s = 0; while (x < 12) { s += g(x); x += 1; } return s + h(x, 1 / (x * x)); }, lg = x => monte(x, v => -Math.log(v), (v, z) => (v - 0.5) * Math.log(v) - v + 0.5 * Math.log(2 * Math.PI) + (1 / 12 - z * (1 / 360 - z / 1260)) / v), dg = x => monte(x, v => -1 / v, (v, z) => Math.log(v) - 0.5 / v - z * (1 / 12 - z * (1 / 120 - z / 252))), tg = x => monte(x, v => 1 / (v * v), (v, z) => 1 / v + z / 2 + z / v * (1 / 6 - z * (1 / 30 - z / 42)));
      const G = el("path", { class: "aire" }, svg), E = el("path", { class: "trajet", d: chemin(Array.from({ length: 161 }, (_, i) => { const v = i / 50; return [px(v), py(Math.exp(-v))]; })) }, svg), N = el("path", { class: "reference" }, svg); el("line", { x1: 30, x2: W - 20, y1: 236, y2: 236, class: "axe" }, svg); [0, 1, 2, 3].forEach(v => txt(svg, px(v), 258, fr(v, 0), { "text-anchor": "middle" })); el("line", { x1: px(1), x2: px(1), y1: 60, y2: 236, class: "droite" }, svg); const L = el("line", { y1: 60, y2: 236, class: "reference" }, svg); txt(svg, W - 20, 24, "surface : la vraie loi", { "text-anchor": "end" }); txt(svg, W - 20, 46, "trait fin : exponentielle ; tirets : lognormale", { "text-anchor": "end" });
      let k = 2; const d = commandes(fig); curseur(d, "Forme de la vraie loi, k", 0.75, 6, 0.25, k, 2, v => { k = v; trace(); }); const o = sortie(d);
      function trace() { const u = dg(k) - Math.log(k), s = Math.sqrt(tg(k)), m = Math.exp(u + s * s / 2), g = v => Math.exp(k * Math.log(k) + (k - 1) * Math.log(v) - k * v - lg(k)), l = v => Math.exp(-(((Math.log(v) - u) / s) ** 2) / 2) / (v * s * Math.sqrt(2 * Math.PI)), T = F => Array.from({ length: 320 }, (_, i) => { const v = (i + 1) / 100; return [px(v), py(F(v))]; }), A = T(g); G.setAttribute("d", chemin([[px(0.01), py(0)], ...A, [px(3.2), py(0)]]) + "Z"); N.setAttribute("d", chemin(T(l))); L.setAttribute("x1", px(Math.min(3.2, m))); L.setAttribute("x2", px(Math.min(3.2, m))); o.textContent = `Vraie moyenne : 1. Loi exponentielle : 1,00, toujours juste. Loi lognormale : ${fr(m, 2)}. ` + (k === 1 ? "Ici, la loi exponentielle est la vraie loi." : k > 1 ? "La loi exponentielle a une mauvaise forme, mais une bonne moyenne." : "Les petites valeurs sont très nombreuses : la loi lognormale se trompe beaucoup."); }
      trace();
    },

    /* deuxsources : deux sources, leur combinaison et le test J (D-EST, chapitre 5) */
    deuxsources(fig) {
      const W = 560, H = 240, svg = cadre(fig, W, H, "Intervalles de deux sources et de leur combinaison"), px = v => 130 + (v - 2) / 24 * (W - 156), N = ["source A", "source B", "combinaison"], R = N.map((t, i) => { const y = 36 + 56 * i; txt(svg, 116, y + 5, t, { "text-anchor": "end" }); return [el("line", { y1: y, y2: y, class: i < 2 ? "droite" : "accepte" }, svg), el("circle", { cy: y, r: 6, class: "cible" }, svg)]; }), V = el("line", { y1: 14, y2: 180, class: "reference" }, svg); el("line", { x1: 130, x2: W - 26, y1: 186, y2: 186, class: "axe" }, svg); [5, 10, 15, 20, 25].forEach(v => txt(svg, px(v), 210, fr(v, 0), { "text-anchor": "middle" }));
      let b = 13, s = 2; const d = commandes(fig); curseur(d, "Valeur de la source B", 8, 18, 0.5, b, 1, v => { b = v; trace(); }); curseur(d, "Écart-type de la source B", 0.5, 4, 0.5, s, 1, v => { s = v; trace(); }); const o = sortie(d);
      function trace() { const w = s * s / (1 + s * s), m = 10 * w + b * (1 - w), e = Math.sqrt(1 / (1 + 1 / s / s)), J = (b - 10) ** 2 / (1 + s * s); [[10, 1], [b, s], [m, e]].forEach((v, i) => { R[i][0].setAttribute("x1", px(v[0] - 1.96 * v[1])); R[i][0].setAttribute("x2", px(v[0] + 1.96 * v[1])); R[i][1].setAttribute("cx", px(v[0])); }); V.setAttribute("x1", px(m)); V.setAttribute("x2", px(m)); o.textContent = `Source A : 10, écart-type 1. Elle pèse ${fr(100 * w, 0)} %. Combinaison : ${fr(m, 1)}, écart-type ${fr(e, 2)}. J = ${fr(J, 2)}. ` + (J > 3.8415 ? "J dépasse 3,84 : les sources se contredisent. Il ne faut pas les combiner." : "J ne dépasse pas 3,84 : les sources sont compatibles."); }
      trace();
    },

    /* poidsgmm : variance d'une combinaison selon le poids de la première condition */
    poidsgmm(fig) {
      const W = 560, H = 270, svg = cadre(fig, W, H, "Écart-type de la combinaison selon le poids de la source A"), px = v => 50 + v * (W - 90), py = v => 214 - Math.min(v, 4) / 4 * 180; el("line", { x1: 50, x2: W - 40, y1: 214, y2: 214, class: "axe" }, svg); [0, 0.25, 0.5, 0.75, 1].forEach(v => txt(svg, px(v), 236, fr(100 * v, 0) + "\u00a0%", { "text-anchor": "middle" })); txt(svg, W / 2, 262, "poids de la source A", { "text-anchor": "middle" }); [1, 2, 3, 4].forEach(v => txt(svg, 40, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); el("line", { x1: 50, x2: W - 40, y1: py(1), y2: py(1), class: "reference" }, svg); const C = el("path", { class: "courbe" }, svg), B = el("line", { y2: 214, class: "trajet" }, svg), P = el("circle", { r: 7, class: "cible" }, svg);
      let w = 50, s = 2; const d = commandes(fig); curseur(d, "Poids de la source A, en %", 0, 100, 5, w, 0, v => { w = v; trace(); }); curseur(d, "Écart-type de la source B (celui de A vaut 1)", 0.5, 4, 0.5, s, 1, v => { s = v; trace(); }); const o = sortie(d);
      function trace() { const e = v => Math.sqrt(v * v + (1 - v) ** 2 * s * s), b = s * s / (1 + s * s), a = w / 100; C.setAttribute("d", chemin(Array.from({ length: 101 }, (_, i) => [px(i / 100), py(e(i / 100))]))); B.setAttribute("x1", px(b)); B.setAttribute("x2", px(b)); B.setAttribute("y1", py(e(b))); P.setAttribute("cx", px(a)); P.setAttribute("cy", py(e(a))); o.textContent = `Votre combinaison a un écart-type de ${fr(e(a), 2)}. Le meilleur poids est ${fr(100 * b, 0)} %, avec un écart-type de ${fr(e(b), 2)}. ` + (Math.abs(a - b) < 0.026 ? "Vous y êtes." : e(a) > Math.min(1, s) + 1e-9 ? "Vous faites moins bien que la meilleure source seule." : "Vous faites mieux qu'une source seule, mais il reste de la marge."); }
      trace();
    },

    /* courbeces : 144 pays et une fonction CES (D-EST, chapitre 6) */
    courbeces(fig) {
      const P = "4.36,2.60 5.34,3.52 6.64,4.69 5.04,3.86 4.57,3.81 6.12,4.66 6.36,4.66 1.25,0.61 6.44,4.67 2.97,2.19 2.49,1.83 3.73,2.45 4.84,3.78 6.31,4.64 4.04,2.64 3.61,2.88 4.91,3.49 5.40,3.30 6.74,4.94 5.25,3.72 2.76,0.93 6.08,4.57 6.33,4.86 5.50,4.00 4.82,3.23 3.49,2.85 3.12,2.21 2.37,1.26 4.23,2.50 4.58,3.51 4.57,3.73 6.28,4.35 5.95,4.29 6.08,4.56 6.21,4.65 5.02,3.63 5.31,3.80 4.87,3.16 4.11,3.81 6.35,4.55 5.70,4.20 2.38,1.66 6.14,4.54 4.46,3.69 6.37,4.64 5.22,3.92 6.06,4.51 3.42,2.51 2.79,2.11 6.30,4.22 4.09,2.96 6.38,4.66 4.05,2.63 5.68,4.09 3.53,1.36 5.66,4.10 4.91,3.17 4.23,2.91 6.68,5.39 5.58,3.79 4.86,3.96 6.12,4.55 5.61,4.36 6.51,4.57 4.76,3.01 4.97,3.80 5.83,4.28 4.77,4.08 3.00,2.19 3.42,2.69 3.09,2.14 5.98,4.39 5.95,4.67 3.96,2.71 2.52,1.18 4.60,3.55 3.69,2.17 5.53,4.18 6.24,4.80 6.15,4.14 6.28,5.04 4.83,3.22 4.19,3.29 1.89,1.09 5.72,4.01 5.24,3.77 2.45,2.06 5.61,4.37 3.60,2.53 4.79,3.32 2.33,1.22 4.45,2.93 5.08,3.94 1.04,1.01 5.38,3.99 4.62,3.46 2.62,1.16 3.71,2.61 3.85,2.52 6.14,4.61 6.35,4.91 3.06,1.89 5.49,4.38 3.28,2.85 5.58,4.19 4.44,3.16 4.13,3.07 5.18,4.32 6.27,4.19 4.39,3.25 6.64,5.01 5.28,4.13 5.51,4.05 2.24,1.70 6.18,4.85 3.34,2.87 3.22,2.16 6.28,4.84 1.82,1.76 4.06,2.86 5.21,3.73 5.64,4.12 6.07,4.22 6.17,4.66 4.52,3.37 4.43,3.26 2.66,1.74 4.78,3.46 4.83,2.61 4.80,4.17 4.48,3.57 5.84,4.38 5.78,4.56 2.81,1.73 2.44,1.79 5.98,3.56 5.27,3.78 6.08,4.87 2.85,-0.49 3.66,2.66 4.56,2.24 5.02,3.67 4.00,2.39 2.16,1.79".split(" ").map(p => p.split(",").map(Number)), K = 4.7100, W = 560, H = 310, svg = cadre(fig, W, H, "Production et capital par travailleur de 144 pays, en logarithme, avec une courbe CES"), px = v => 50 + (v - 0.8) / 6.2 * (W - 76), py = v => 262 - (v + 0.8) / 6.6 * 240; el("line", { x1: 50, x2: W - 26, y1: 262, y2: 262, class: "axe" }, svg); [2, 4, 6].forEach(v => txt(svg, px(v), 282, fr(v, 0), { "text-anchor": "middle" })); [0, 2, 4].forEach(v => txt(svg, 40, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); txt(svg, W - 26, 304, "capital par travailleur (logarithme)", { "text-anchor": "end" }); P.forEach(p => el("circle", { cx: px(p[0]), cy: py(p[1]), r: 3, class: "point", "fill-opacity": 0.4 }, svg)); const C = el("path", { class: "droite" }, svg);
      let q = 0.5, s = 0.4; const d = commandes(fig); curseur(d, "Effet du capital au point moyen, \u03b4", 0.1, 0.95, 0.05, q, 2, v => { q = v; trace(); }); curseur(d, "Substitution, \u03c3", 0.2, 3, 0.1, s, 1, v => { s = v; trace(); }); const o = sortie(d);
      function trace() { const r = 1 - 1 / s, h = k => Math.abs(r) < 1e-6 ? q * (k - K) : Math.log(q * Math.exp(r * (k - K)) + 1 - q) / r, a = P.reduce((t, p) => t + p[1] - h(p[0]), 0) / P.length, S = P.reduce((t, p) => t + (p[1] - a - h(p[0])) ** 2, 0); C.setAttribute("d", chemin(Array.from({ length: 90 }, (_, i) => { const k = 1 + i / 89 * 5.8; return [px(k), Math.min(262, Math.max(4, py(a + h(k))))]; }))); o.textContent = `Somme des carrés : ${fr(S, 1)}. Le minimum est 21,9, pour \u03b4 = 0,81 et \u03c3 = 1,17. ` + (S < 22.75 ? "Vous êtes dans la zone que les données ne rejettent pas. Changez \u03c3 : cette zone est large." : s < 0.7 ? "Avec une substitution faible, la courbe plie trop." : "Vous êtes encore loin du fond."); }
      trace();
    },

    /* vallees : somme des carrés selon la durée d'un cycle, et départs */
    vallees(fig) {
      const Y = [0.08,1.2,1.25,-0.04,-0.37,-0.63,0.62,-1.25,0.23,-0.33,-0.58,-0.42,-0.41,-1.18,0.35,0.64,0.34,0.57,0.85,-0.41,2.21,2.17,2.9,0.05,-0.02,0.54,-0.73,-0.1,-0.58,-1.21,0.3,-1.59,0.1,-0.43,-0.02,-0.0,0.13,-0.27,1.86,1.52,2.5,-0.3,0.35,1.5,0.13,0.67,-0.18,-1.15,-1.33,-1.49,0.45,-0.9,-1.3,-0.68,1.19,-1.45,0.24,0.43,0.34,1.21,0.76,0.6,0.56,0.56,-0.81,-0.14,0.8,-1.0,-0.62,-2.37,-0.52,0.04,-1.61,0.45,1.52,1.3,0.49,0.95,1.14,1.64], W = 560, H = 290, svg = cadre(fig, W, H, "Somme des carrés selon la durée supposée du cycle"), px = v => 50 + (v - 8) / 62 * (W - 76), py = v => 240 - (v - 42) / 44 * 210;
      const S = p => { const A = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]; let y2 = 0; Y.forEach((y, t) => { const a = 2 * Math.PI * (t + 1) / p, x = [1, Math.cos(a), Math.sin(a)]; y2 += y * y; for (let i = 0; i < 3; i++) { for (let k = 0; k < 3; k++) A[i][k] += x[i] * x[k]; A[i][3] += x[i] * y; } }); const B = A.map(r => [...r]); for (let c = 0; c < 3; c++) { const v = B[c][c]; for (let k = c; k < 4; k++) B[c][k] /= v; for (let i = 0; i < 3; i++) if (i !== c) { const z = B[i][c]; for (let k = c; k < 4; k++) B[i][k] -= z * B[c][k]; } } return y2 - B.reduce((t, r, i) => t + r[3] * A[i][3], 0); };
      const G = Array.from({ length: 621 }, (_, i) => S(8 + i / 10)); el("line", { x1: 50, x2: W - 26, y1: 240, y2: 240, class: "axe" }, svg); [10, 20, 30, 40, 50, 60, 70].forEach(v => txt(svg, px(v), 262, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 26, 284, "durée supposée du cycle, en trimestres", { "text-anchor": "end" }); [46, 82].forEach(v => txt(svg, 40, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); el("path", { class: "courbe", d: chemin(G.map((v, i) => [px(8 + i / 10), py(v)])) }, svg); const T = el("path", { class: "trajet" }, svg), A = el("circle", { r: 6, class: "point" }, svg), B = el("circle", { r: 7, class: "cible" }, svg);
      let p = 30; const d = commandes(fig); curseur(d, "Départ, en trimestres", 8, 70, 1, p, 0, v => { p = v; trace(); }); const o = sortie(d);
      function trace() { let i = Math.round((p - 8) * 10); const c = [[px(8 + i / 10), py(G[i])]]; for (;;) { const g = i > 0 ? G[i - 1] : Infinity, h = i < 620 ? G[i + 1] : Infinity; if (g < G[i] && g <= h) i--; else if (h < G[i]) i++; else break; c.push([px(8 + i / 10), py(G[i])]); } T.setAttribute("d", chemin(c.length > 1 ? c : [c[0], c[0]])); A.setAttribute("cx", c[0][0]); A.setAttribute("cy", c[0][1]); const e = c[c.length - 1]; B.setAttribute("cx", e[0]); B.setAttribute("cy", e[1]); const f = 8 + i / 10; o.textContent = `Départ : ${fr(p, 0)}. Arrivée : ${fr(f, 1)} trimestres, avec une somme des carrés de ${fr(G[i], 1)}. ` + (Math.abs(f - 19.6) < 0.15 ? "C'est la bonne vallée. La vraie durée était de 20." : i === 0 || i === 620 ? "La pente vous fait sortir du dessin." : "C'est un faux minimum : ailleurs, la somme descend à 46,2."); }
      trace();
    },

    /* deuxprix : cinq nombres et la perte à deux prix (D-EST, chapitre 7) */
    deuxprix(fig) {
      const Y = [1, 2, 3, 4, 20], W = 560, H = 300, svg = cadre(fig, W, H, "Perte totale selon la valeur essayée"), px = v => 40 + v / 22 * (W - 70), py = v => 236 - v / 46 * 200, S = (v, t) => Y.reduce((s, y) => s + (y >= v ? t * (y - v) : (1 - t) * (v - y)), 0); el("line", { x1: 30, x2: W - 20, y1: 236, y2: 236, class: "axe" }, svg); [0, 5, 10, 15, 20].forEach(v => txt(svg, px(v), 262, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 20, 288, "valeur essayée", { "text-anchor": "end" }); txt(svg, 34, 20, "perte totale"); const C = el("path", { class: "courbe" }, svg), g = el("g", { class: "points" }, svg); Y.forEach(v => el("circle", { cx: px(v), cy: 236, r: 5 }, g)); const L = el("line", { y2: 236, class: "reference" }, svg), P = el("circle", { r: 7, class: "cible" }, svg);
      let t = 0.5, v = 6; const d = commandes(fig); curseur(d, "Part visée, \u03c4", 0.05, 0.95, 0.05, t, 2, z => { t = z; trace(); }); curseur(d, "Valeur essayée", 0, 22, 0.5, v, 1, z => { v = z; trace(); }); const o = sortie(d);
      function trace() { C.setAttribute("d", chemin(Array.from({ length: 111 }, (_, i) => [px(i / 5), py(S(i / 5, t))]))); const s = S(v, t), m = Math.min(...Y.map(y => S(y, t))), B = Y.filter(y => S(y, t) < m + 1e-9); [L, P].forEach((e, i) => e.setAttribute(i ? "cx" : "x1", px(v))); L.setAttribute("x2", px(v)); L.setAttribute("y1", py(s)); P.setAttribute("cy", py(s)); const n = Y.filter(y => y < v).length; o.textContent = `Un nombre au-dessus coûte ${fr(t, 2)} par unité, un nombre en dessous ${fr(1 - t, 2)}. Perte : ${fr(s, 2)}. Nombres en dessous : ${n} sur 5. ` + (s < m + 1e-9 ? "C'est le minimum." : B.length > 1 ? `Le minimum, ${fr(m, 2)}, est atteint partout entre ${fr(B[0], 0)} et ${fr(B[1], 0)}.` : `Le minimum, ${fr(m, 2)}, est en ${fr(B[0], 0)}.`); }
      trace();
    },

    /* eventailengel : 234 ménages d'Engel et la droite d'ordre tau */
    eventailengel(fig) {
      const P = "420,256 541,311 901,486 639,403 751,496 946,634 829,631 979,700 1310,831 1492,815 503,338 617,412 791,520 556,452 713,513 839,659 535,393 596,444 925,640 488,334 693,467 998,543 507,318 654,424 934,519 434,338 588,420 896,476 454,386 585,423 801,503 502,355 714,497 906,589 881,655 797,551 855,528 1167,640 524,401 671,436 377,277 852,588 1121,664 626,445 806,463 559,378 884,553 1257,811 2051,1068 1466,1050 730,523 801,572 1246,907 1201,812 634,428 956,650 1149,861 1769,1143 2823,2033 922,591 2293,1570 627,483 890,600 1162,696 1197,775 531,391 1142,613 1088,709 485,297 1536,1071 679,497 672,503 690,358 861,430 873,625 894,583 1149,580 927,544 839,589 829,628 1264,712 1938,968 699,483 920,593 1898,1034 892,694 890,694 1221,761 545,361 1031,628 1463,771 830,757 975,822 1338,1022 868,679 726,539 989,680 1525,977 672,561 923,728 472,372 591,362 941,518 643,460 2552,864 1795,831 1166,535 816,392 1264,935 1095,813 447,264 1179,769 976,631 1018,646 424,320 559,348 943,615 1348,662 2341,1504 587,406 1541,692 1116,588 1045,511 1390,701 2498,1301 1585,879 1862,913 2009,1510 697,484 571,400 598,444 461,249 977,528 884,501 718,437 544,375 1587,726 970,523 420,335 562,473 690,581 1399,930 821,591 875,638 1392,675 1256,777 1363,960 1999,1251 1209,738 1125,811 1827,983 1014,709 880,633 2432,1425 1178,831 1223,926 1520,1162 688,383 953,621 953,621 953,621 939,549 1283,745 1512,838 1343,795 512,419 690,509 1532,883 1056,743 387,242 387,242 411,266 833,615 615,385 887,516 1025,708 1006,734 726,433 494,327 749,429 988,620 788,401 832,621 1139,820 508,361 576,396 697,442 651,404 950,671 497,298 570,353 725,384 408,285 639,431 1226,801 715,448 800,578 976,571 1614,865 609,445 959,680 836,576 874,632 951,609 473,301 601,378 714,397 829,589 960,682 1213,807 959,697 1129,811 1943,1306 540,442 464,354 563,468 737,527 1415,890 2209,1319 636,331 759,416 1079,597 500,408 1020,775 1595,1138 777,486 1231,773 1808,994 415,305 441,307 541,299 581,468 743,523 1058,750".split(" ").map(p => p.split(",").map(Number)), B = [[124.88,0.34336],[110.14,0.40177],[111.69,0.42371],[102.31,0.44690],[95.48,0.47410],[99.11,0.48124],[105.84,0.48890],[101.96,0.50990],[81.08,0.55243],[81.48,0.56018],[89.66,0.56560],[79.70,0.58585],[74.03,0.60458],[79.28,0.60885],[62.40,0.64401],[58.01,0.65951],[52.27,0.67760],[67.35,0.68630],[64.10,0.70907]], W = 560, H = 310, svg = cadre(fig, W, H, "Revenu et dépense alimentaire, avec une droite de régression quantile"), px = v => 60 + (v - 300) / 2700 * (W - 86), py = v => 252 - v / 2150 * 236, Q = (k, x) => B[k][0] + B[k][1] * x; el("line", { x1: 60, x2: W - 20, y1: 252, y2: 252, class: "axe" }, svg); [500, 1000, 1500, 2000, 2500].forEach(v => txt(svg, px(v), 274, fr(v, 0), { "text-anchor": "middle" })); [0, 1000, 2000].forEach(v => txt(svg, 52, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); txt(svg, W - 20, 300, "revenu, en francs belges par an", { "text-anchor": "end" }); const G = P.map(p => el("circle", { cx: px(p[0]), cy: py(p[1]), r: 3, class: "point", "fill-opacity": 0.4 }, svg)), M = el("path", { class: "reference", d: chemin([350, 2900].map(x => [px(x), py(Q(9, x))])) }, svg), D = el("path", { class: "droite" }, svg);
      let k = 17; const d = commandes(fig); curseur(d, "Part visée, \u03c4", 0.05, 0.95, 0.05, 0.9, 2, v => { k = Math.round(v * 20) - 1; trace(); }); const o = sortie(d);
      function trace() { D.setAttribute("d", chemin([350, 2900].map(x => [px(x), py(Q(k, x))]))); const n = P.filter((p, i) => { const s = p[1] < Q(k, p[0]) - 1; G[i].setAttribute("fill-opacity", s ? 0.65 : 0.2); return s; }).length; o.textContent = `Pente : ${fr(B[k][1], 2)}. Ménages sous la droite : ${n} sur ${P.length}, soit ${fr(100 * n / P.length, 0)}\u00a0%. Pour un revenu de 500, la droite donne ${fr(Q(k, 500), 0)}\u00a0; pour 2\u202f000, elle donne ${fr(Q(k, 2000), 0)}.`; }
      trace();
    },

    /* unmenage : cinq élasticités selon la dépense d'un seul ménage (D-EST, chapitre 8) */
    unmenage(fig) {
      const T = [[0.671, 0.772, 0.842, 0.807, 0.877], [0.692, 0.783, 0.846, 0.822, 0.877], [0.714, 0.795, 0.85, 0.833, 0.877], [0.737, 0.807, 0.854, 0.841, 0.877], [0.76, 0.818, 0.858, 0.848, 0.877], [0.783, 0.829, 0.862, 0.854, 0.877], [0.807, 0.841, 0.866, 0.859, 0.877], [0.832, 0.852, 0.869, 0.864, 0.877], [0.858, 0.863, 0.873, 0.868, 0.877], [0.884, 0.874, 0.877, 0.871, 0.889], [0.91, 0.885, 0.88, 0.875, 0.889], [0.937, 0.896, 0.884, 0.878, 0.889], [0.965, 0.907, 0.887, 0.881, 0.889]], N = ["moindres carrés", "Poisson", "gamma", "logarithme", "médiane"], W = 560, H = 270, svg = cadre(fig, W, H, "Cinq estimations de l'élasticité"), px = v => 150 + (v - 0.65) / 0.35 * (W - 180), G = N.map((n, i) => { const y = 26 + i * 40; txt(svg, 138, y + 5, n, { "text-anchor": "end" }); el("line", { x1: 150, x2: W - 24, y1: y, y2: y, class: "axe", "stroke-opacity": 0.25 }, svg); return el("circle", { cy: y, r: 7, class: "point" }, svg); }); el("line", { x1: 150, x2: W - 24, y1: 216, y2: 216, class: "axe" }, svg); [0.7, 0.8, 0.9, 1].forEach(v => txt(svg, px(v), 238, fr(v, 1), { "text-anchor": "middle" })); txt(svg, W - 24, 262, "élasticité estimée", { "text-anchor": "end" });
      let v = 1750; const d = commandes(fig); curseur(d, "Dépense du ménage le plus riche", 500, 3500, 250, v, 0, z => { v = z; trace(); }); const o = sortie(d);
      function trace() { const t = T[(v - 500) / 250]; G.forEach((g, i) => g.setAttribute("cx", px(t[i]))); const a = Math.min(...t), b = Math.max(...t); o.textContent = `De ${fr(a, 2)} à ${fr(b, 2)}. ` + (b - a < 0.025 ? "Les méthodes sont presque d'accord." : "Les moindres carrés bougent le plus. La médiane ne bouge presque pas.") + (v === 1750 ? " La vraie dépense est proche : 1\u202f827 francs." : ""); }
      trace();
    },

    /* quatremondes : erreur de cinq méthodes dans quatre mondes simulés */
    quatremondes(fig) {
      const T = [[0.0866, 0.0684, 0.0632, 0.0597, 0.07648], [0.0123, 0.0131, 0.0159, 0.0197, 0.0169], [0.1472, 0.0996, 0.0764, 0.1602, 0.1549], [0.3344, 0.1804, 0.1671, 0.0659, 0.0317]], N = ["moindres carrés", "Poisson", "gamma", "logarithme", "médiane"], M = ["Le hasard multiplie, avec une dispersion constante.", "Le hasard s'ajoute.", "Le hasard multiplie, et grandit avec x.", "Une valeur sur vingt est multipliée par 10 par erreur."], W = 560, H = 270, svg = cadre(fig, W, H, "Erreur de cinq méthodes"), B = N.map((n, i) => { const y = 14 + i * 42; txt(svg, 138, y + 20, n, { "text-anchor": "end" }); return [el("rect", { x: 150, y, height: 28, rx: 3, class: "barres" }, svg), txt(svg, 0, y + 20, "")]; }); el("line", { x1: 150, x2: 150, y1: 6, y2: 224, class: "axe" }, svg); txt(svg, W - 24, 254, "erreur quadratique moyenne sur l'élasticité", { "text-anchor": "end" });
      let k = 1; const d = commandes(fig); curseur(d, "Monde", 1, 4, 1, k, 0, z => { k = z; trace(); }); const o = sortie(d);
      function trace() { const t = T[k - 1], m = Math.max(...t), b = t.indexOf(Math.min(...t)); B.forEach(([r, x], i) => { const w = t[i] / m * (W - 250); r.setAttribute("width", w); r.setAttribute("fill-opacity", i === b ? 1 : 0.4); x.setAttribute("x", 158 + w); x.textContent = fr(t[i], 3) + (i === b ? " : la meilleure" : ""); }); o.textContent = `${M[k - 1]} La meilleure méthode est « ${N[b]} ». La moins bonne se trompe ${fr(m / t[b], 1)} fois plus.`; }
      trace();
    },

    /* vardeux : deux séries et une surprise (F-MUL, chapitre 1) */
    vardeux(fig) {
      const W = 560, H = 270, N = 15, svg = cadre(fig, W, H, "Deux séries après une surprise de 1 sur la première"), px = t => 50 + t / N * (W - 80), py = v => 204 - Math.max(-0.4, Math.min(v, 2)) * 86; el("line", { x1: 50, x2: W - 26, y1: 204, y2: 204, class: "axe" }, svg); [0, 5, 10, 15].forEach(v => txt(svg, px(v), 252, fr(v, 0), { "text-anchor": "middle" })); [0, 1, 2].forEach(v => txt(svg, 40, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); txt(svg, W - 26, 268, "dates", { "text-anchor": "end" }); const X = el("path", { class: "courbe" }, svg), Z = el("path", { class: "droite" }, svg), tx = txt(svg, 0, 0, "première"), tz = txt(svg, 0, 0, "seconde");
      const a = [0.5, 0.2, 0.1, 0.4], d = commandes(fig); [["Mémoire de la première", 0, 1, 0], ["La seconde agit sur la première", -0.5, 0.5, 1], ["La première agit sur la seconde", -0.5, 0.5, 2], ["Mémoire de la seconde", 0, 1, 3]].forEach(([n, lo, hi, i]) => curseur(d, n, lo, hi, 0.05, a[i], 2, v => { a[i] = v; trace(); })); const o = sortie(d);
      function trace() { let x = 1, z = 0; const P = [[1, 0]]; for (let t = 0; t < N; t++) { [x, z] = [a[0] * x + a[1] * z, a[2] * x + a[3] * z]; P.push([x, z]); } X.setAttribute("d", chemin(P.map((p, t) => [px(t), py(p[0])]))); Z.setAttribute("d", chemin(P.map((p, t) => [px(t), py(p[1])]))); tx.setAttribute("x", px(0) + 10); tx.setAttribute("y", py(1) - 8); const k = 3; tz.setAttribute("x", px(k)); tz.setAttribute("y", py(P[k][1]) + (P[k][1] < P[k][0] ? 20 : -10)); const s = a[0] + a[3], q = a[0] * a[3] - a[1] * a[2], D = s * s - 4 * q, r = D >= 0 ? Math.max(Math.abs(s + Math.sqrt(D)), Math.abs(s - Math.sqrt(D))) / 2 : Math.sqrt(q); o.textContent = `Plus grande valeur propre : ${fr(r, 2)}. ` + (r > 1.0001 ? "Le système explose." : r > 0.9999 ? "La surprise ne s'efface jamais." : D < 0 ? "La surprise s'efface en tournant." : r > 0.9 ? "La surprise s'efface très lentement." : "La surprise s'efface.") + (Math.abs(a[2]) < 1e-9 ? " La seconde série n'écoute pas la première : elle reste à zéro." : ""); }
      trace();
    },

    /* surprises : VAR(2) de l'Algérie, effet cumulé d'une surprise */
    surprises(fig) {
      const T = [[[10.0, 11.915, 11.445, 11.573, 11.87, 12.095, 12.198, 12.28, 12.332, 12.375, 12.4, 12.42, 12.432, 12.442, 12.447, 12.452, 12.455], [0.0, 0.372, 0.627, 0.796, 0.887, 0.964, 1.012, 1.05, 1.072, 1.09, 1.101, 1.11, 1.115, 1.119, 1.122, 1.124, 1.125], [0.0, 0.057, 0.077, 0.095, 0.111, 0.122, 0.13, 0.136, 0.14, 0.142, 0.144, 0.146, 0.146, 0.147, 0.148, 0.148, 0.148]], [[0.0, -0.642, 0.605, 0.606, 1.054, 1.028, 1.241, 1.243, 1.339, 1.343, 1.387, 1.391, 1.411, 1.413, 1.422, 1.424, 1.428], [1.0, 0.965, 1.351, 1.349, 1.533, 1.54, 1.622, 1.628, 1.666, 1.67, 1.688, 1.69, 1.698, 1.7, 1.704, 1.704, 1.706], [0.0, 0.023, 0.049, 0.07, 0.083, 0.094, 0.1, 0.106, 0.109, 0.111, 0.113, 0.114, 0.115, 0.115, 0.116, 0.116, 0.116]], [[0.0, 0.698, 1.081, 0.654, 0.758, 0.612, 0.666, 0.595, 0.615, 0.583, 0.591, 0.577, 0.58, 0.574, 0.575, 0.573, 0.573], [0.0, -0.337, -0.245, -0.375, -0.337, -0.397, -0.382, -0.408, -0.402, -0.414, -0.412, -0.417, -0.416, -0.419, -0.418, -0.42, -0.419], [1.0, 1.14, 1.227, 1.244, 1.249, 1.249, 1.248, 1.247, 1.247, 1.246, 1.245, 1.245, 1.245, 1.245, 1.245, 1.245, 1.245]]], N = ["pétrole", "monnaie", "prix"], S = [10, 1, 1], W = 560, H = 290, svg = cadre(fig, W, H, "Effet cumulé d'une surprise en Algérie"), px = t => 62 + t / 16 * (W - 150); el("line", { x1: 62, x2: W - 84, y1: 232, y2: 232, class: "axe" }, svg); [0, 4, 8, 12, 16].forEach(v => txt(svg, px(v), 256, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 84, 280, "trimestres écoulés", { "text-anchor": "end" }); txt(svg, 62, 18, "effet cumulé, en %"); const Z = el("line", { x1: 62, x2: W - 84, class: "reference" }, svg), G = ["courbe", "droite"].map(c => [el("path", { class: c }, svg), txt(svg, W - 80, 0, "")]), Y = [0, 1].map(() => txt(svg, 54, 0, "", { "text-anchor": "end" }));
      let k = 1; const d = commandes(fig); curseur(d, "Qui surprend ? 1 pétrole, 2 monnaie, 3 prix", 1, 3, 1, k, 0, v => { k = v; trace(); }); const o = sortie(d);
      function trace() { const j = k - 1, A = [0, 1, 2].filter(i => i !== j), V = A.flatMap(i => T[j][i]), lo = Math.min(0, ...V), hi = Math.max(0, ...V), py = v => 218 - (v - lo) / (hi - lo) * 176; Z.setAttribute("y1", py(0)); Z.setAttribute("y2", py(0)); const F = A.map(i => T[j][i][16]), pos = F.map(py); if (Math.abs(pos[0] - pos[1]) < 18) { const m = (pos[0] + pos[1]) / 2, s = pos[0] < pos[1] ? 1 : -1; pos[0] = m - 9 * s; pos[1] = m + 9 * s; } A.forEach((i, q) => { G[q][0].setAttribute("d", chemin(T[j][i].map((v, t) => [px(t), py(v)]))); G[q][1].textContent = N[i]; G[q][1].setAttribute("y", pos[q] + 5); }); [lo, hi].forEach((v, q) => { Y[q].textContent = fr(v, 1); Y[q].setAttribute("y", py(v) + 5); }); o.textContent = `Surprise de ${S[j]}\u00a0% sur ${["le pétrole", "la monnaie", "les prix"][j]}. Après quatre ans : ` + A.map((i, q) => `${N[i]} ${F[q] >= 0 ? "+" : ""}${fr(F[q], 1)}\u00a0%`).join(", ") + ". " + (j === 0 ? "L'effet sur la monnaie est le seul que les données distinguent nettement du hasard." : j === 1 ? "La monnaie algérienne ne fait pas le prix mondial du pétrole : ce chiffre est du hasard." : "Ces effets sont très incertains."); }
      trace();
    },

    /* causecachee : deux séries sans lien, une cause commune, formule (2.12) (F-MUL, chapitre 2) */
    causecachee(fig) {
      const W = 560, H = 226, svg = cadre(fig, W, H, "Erreur de prévision sans et avec l'autre série"), px = v => 190 + v / 3 * (W - 250), R = ["seconde, toute seule", "avec la première", "première, toute seule", "avec la seconde"].map((n, i) => { const y = 34 + 40 * i + (i > 1 ? 18 : 0); txt(svg, 182, y + 16, n, { "text-anchor": "end" }); return [el("rect", { x: px(0), y, height: 22, class: i % 2 ? "barres" : "barres b1" }, svg), txt(svg, 0, y + 16, "")]; }); txt(svg, 182, 16, "Erreur sur la…", { "text-anchor": "end" });
      let a = 1, b = 2, s = 0.5; const d = commandes(fig); curseur(d, "La cause cachée touche la première après (dates)", 1, 4, 1, a, 0, v => { a = v; trace(); }); curseur(d, "Elle touche la seconde après (dates)", 1, 4, 1, b, 0, v => { b = v; trace(); }); curseur(d, "Bruit dans chaque série", 0.1, 2, 0.1, s, 1, v => { s = v; trace(); }); const o = sortie(d);
      function trace() { const t = 1 + s, m = s + s / (1 + s), V = [t, a < b ? m : t, t, b < a ? m : t]; V.forEach((v, i) => { R[i][0].setAttribute("width", px(v) - px(0)); R[i][1].setAttribute("x", px(v) + 8); R[i][1].textContent = fr(v, 2); }); const g = fr(100 * (1 - m / t), 0) + "\u00a0%"; o.textContent = a === b ? "La cause touche les deux séries en même temps. Le passé de l'une n'aide pas l'autre : le test ne trouve rien." : `La ${a < b ? "première" : "seconde"} série est touchée avant. Son passé réduit l'erreur sur l'autre de ${g}. Le test dit « oui », mais il n'y a aucun lien direct.`; }
      trace();
    },

    /* detour : z agit sur w, w agit sur x, formule (2.8) */
    detour(fig) {
      const W = 560, H = 280, N = 12, svg = cadre(fig, W, H, "Réponse de x à une surprise de 1 sur z, date après date"), px = t => 50 + t / N * (W - 90), py = v => 184 - v * 190; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [0, 2, 4, 6, 8, 10, 12].forEach(v => txt(svg, px(v), 246, fr(v, 0), { "text-anchor": "middle" })); [-0.2, 0, 0.4, 0.8].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 1), { "text-anchor": "end" })); txt(svg, W - 26, 268, "dates après la surprise", { "text-anchor": "end" }); txt(svg, 56, 20, "effet sur x"); const L = el("path", { class: "courbe" }, svg), P = Array.from({ length: N + 1 }, () => el("circle", { r: 4, class: "point" }, svg)), v = [0.4, 0.4, 0], d = commandes(fig);
      [["z agit sur w", 0], ["w agit sur x", 1], ["z agit directement sur x", 2]].forEach(([n, i]) => curseur(d, n, i === 2 ? -0.2 : 0, i === 2 ? 0.4 : 0.6, 0.1, v[i], 1, q => { v[i] = Math.round(q * 10) / 10; trace(); })); const o = sortie(d);
      function trace() { let x = 0, w = 0, z = 1; const R = [0]; for (let t = 0; t < N; t++) { [x, w, z] = [0.5 * x + v[1] * w + v[2] * z, 0.5 * w + v[0] * z, 0.5 * z]; R.push(x); } L.setAttribute("d", chemin(R.map((q, t) => [px(t), py(q)]))); P.forEach((c, t) => { c.setAttribute("cx", px(t)); c.setAttribute("cy", py(R[t])); }); o.textContent = (v[2] ? `Après une date, z change x de ${fr(v[2], 1)} : le test de Granger peut le voir. ` : "Après une date, z ne change pas x : le test de Granger dit « non ». ") + (v[2] ? `Après deux dates, l'effet vaut ${fr(R[2], 2)}.` : v[0] * v[1] ? `Pourtant, après deux dates, l'effet vaut ${fr(R[2], 2)}. Il est passé par w.` : "Et il n'y a aucun détour : x ne bouge jamais."); }
      trace();
    },

    /* rotation : une seule matrice de variances, beaucoup de matrices B, formules (3.4) et (3.10) (F-MUL, chapitre 3) */
    rotation(fig) {
      const W = 560, H = 236, svg = cadre(fig, W, H, "Effet immédiat de deux chocs sur le prix et la quantité"), px = v => 350 + v / 5 * 160, N = ["choc 1, prix", "choc 1, quantité", "choc 2, prix", "choc 2, quantité"], R = N.map((n, i) => { const y = 14 + 44 * i + (i > 1 ? 16 : 0); txt(svg, 140, y + 17, n, { "text-anchor": "end" }); return [el("rect", { x: px(0), y, height: 24, class: i < 2 ? "barres" : "barres b1" }, svg), txt(svg, 0, y + 17, "")]; }); el("line", { x1: px(0), x2: px(0), y1: 6, y2: 216, class: "axe" }, svg);
      const phi = Math.atan2(4, 3); let a = -25; const d = commandes(fig); curseur(d, "Angle de la rotation (degrés)", -90, 45, 1, a, 0, v => { a = v; trace(); }); const o = sortie(d);
      function trace() { const t = a * Math.PI / 180, V = [5 * Math.cos(t), 5 * Math.cos(t + phi), 5 * Math.sin(t), 5 * Math.sin(t + phi)].map(v => Math.abs(v) < 0.05 ? 0 : v); V.forEach((v, i) => { R[i][0].setAttribute("x", px(Math.min(0, v))); R[i][0].setAttribute("width", Math.abs(px(v) - px(0))); R[i][1].setAttribute("x", px(v) + (v < 0 ? -8 : 8)); R[i][1].setAttribute("text-anchor", v < 0 ? "end" : "start"); R[i][1].textContent = fr(v, 1); }); const ok = V[0] > 0 && V[1] > 0 && V[2] < 0 && V[3] > 0;
        o.textContent = "Les données sont les mêmes : variances 25 et 25, covariance 15. " + (a === 0 ? "Ici, le choc 2 n'agit pas sur le prix : c'est l'ordre «\u00a0prix d'abord\u00a0»." : a === -53 ? "Ici, le choc 2 n'agit presque pas sur la quantité : c'est l'ordre «\u00a0quantité d'abord\u00a0», au signe près." : ok ? `Les signes sont ceux d'une demande (choc 1) et d'une offre (choc 2). L'offre explique ${fr(100 * V[2] ** 2 / 25, 0)}\u00a0% de l'erreur sur le prix.` : "Les signes ne sont pas ceux d'une demande et d'une offre : cette solution est refusée."); }
      trace();
    },

    /* curseurcause : l'effet de x sur z dépend de l'effet supposé de z sur x, formule (3.12) */
    curseurcause(fig) {
      const W = 560, H = 290, svg = cadre(fig, W, H, "Effet trouvé de x sur z selon l'effet supposé de z sur x"), px = v => 70 + (v + 0.2) / 1.1 * (W - 110), py = v => 214 - (v + 0.4) / 1.4 * 184; el("line", { x1: 70, x2: W - 30, y1: py(0), y2: py(0), class: "axe" }, svg); [0, 0.3, 0.6, 0.9].forEach(v => txt(svg, px(v), 246, fr(v, 1), { "text-anchor": "middle" })); [-0.4, 0, 0.5, 1].forEach(v => txt(svg, 60, py(v) + 5, fr(v, 1), { "text-anchor": "end" })); txt(svg, W - 30, 272, "effet de z sur x, que vous supposez", { "text-anchor": "end" }); txt(svg, 76, 20, "effet de x sur z, que vous trouvez"); const L = el("path", { class: "courbe" }, svg), P = el("circle", { r: 7, class: "point" }, svg); let r = 0.6, a = 0; const g = () => (r - a) / (1 - a * r), d = commandes(fig); curseur(d, "Corrélation des surprises, dans les données", 0, 0.8, 0.1, r, 1, v => { r = Math.round(v * 10) / 10; trace(); }); curseur(d, "Votre hypothèse : effet de z sur x", -0.2, 0.9, 0.1, a, 1, v => { a = Math.round(v * 10) / 10; trace(); }); const o = sortie(d);
      function trace() { const Q = []; for (let v = -0.2; v <= 0.9001; v += 0.01) { const y = (r - v) / (1 - v * r); if (y >= -0.4) Q.push([px(v), py(y)]); } L.setAttribute("d", chemin(Q)); const b = g(), dedans = b >= -0.4; P.setAttribute("cx", px(a)); P.setAttribute("cy", py(Math.max(b, -0.4))); o.textContent = `Si z agit sur x avec une force de ${fr(a, 1)}, alors x agit sur z avec une force de ${fr(b, 2)}${dedans ? "" : ", en dehors du dessin"}. ` + (a === 0 ? "C'est l'ordre «\u00a0x d'abord\u00a0»." : Math.abs(b) < 0.005 ? "C'est l'ordre «\u00a0z d'abord\u00a0» : x n'agit pas sur z." : b < 0 ? "Le signe a changé, avec les mêmes données." : "Tous les points de la courbe respectent les données."); }
      trace();
    },

    /* prixprudence : écarts-types du VAR et de la projection locale, formule (4.9), 100 dates (F-MUL, chapitre 4) */
    prixprudence(fig) {
      const W = 560, H = 150, svg = cadre(fig, W, H, "Incertitude de l'effet après h dates, avec 100 dates"), px = v => 170 + v / 0.3 * (W - 230), R = ["VAR", "projection locale"].map((n, i) => { const y = 40 + 50 * i; txt(svg, 160, y + 21, n, { "text-anchor": "end" }); return [el("rect", { x: px(0), y, height: 30, class: i ? "barres" : "barres b1" }, svg), txt(svg, 0, y + 21, "")]; }); txt(svg, 170, 20, "écart-type de l'effet");
      let r = 0.5, h = 4; const d = commandes(fig); curseur(d, "Mémoire de la série", 0.1, 0.9, 0.1, r, 1, v => { r = Math.round(v * 10) / 10; trace(); }); curseur(d, "Délai (dates)", 1, 12, 1, h, 0, v => { h = v; trace(); }); const o = sortie(d);
      function trace() { const V = [h * r ** (h - 1) * Math.sqrt(1 - r * r) / 10, Math.sqrt((1 - r ** (2 * h)) / (1 - r * r)) / 10]; V.forEach((v, i) => { R[i][0].setAttribute("width", px(v) - px(0)); R[i][1].setAttribute("x", px(v) + 8); R[i][1].textContent = fr(v, 3); }); const q = V[1] / V[0]; o.textContent = `L'effet vrai est ${fr(r ** h, 3)}. ` + (q > 50 ? "Le VAR semble presque certain. Cette certitude vient de sa règle, pas des données." : q > 1.3 ? `La projection locale est ${fr(q, 1)} fois plus incertaine que le VAR. C'est le prix d'une hypothèse en moins.` : "Les deux méthodes ont presque la même incertitude."); }
      trace();
    },

    /* retardoublie : un effet arrive après D dates ; ce que trouvent, avec beaucoup de dates, un VAR à p retards et la projection locale */
    retardoublie(fig) {
      const W = 560, H = 280, N = 10, svg = cadre(fig, W, H, "Effet vrai et effet trouvé par le VAR"), px = t => 50 + t / N * (W - 90), py = v => 204 - v * 300; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [0, 2, 4, 6, 8, 10].forEach(v => txt(svg, px(v), 246, fr(v, 0), { "text-anchor": "middle" })); [0, 0.2, 0.4, 0.6].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 1), { "text-anchor": "end" })); txt(svg, W - 26, 268, "dates après le choc", { "text-anchor": "end" }); txt(svg, 56, 22, "effet (points : vérité et projection ; ligne : VAR)"); const L = el("path", { class: "droite" }, svg), P = Array.from({ length: N + 1 }, () => el("circle", { r: 5, class: "point" }, svg)); let D = 4, p = 2; const d = commandes(fig); curseur(d, "L'effet principal arrive après (dates)", 1, 6, 1, D, 0, v => { D = v; trace(); }); curseur(d, "Retards dans le VAR", 1, 6, 1, p, 0, v => { p = v; trace(); }); const o = sortie(d);
      const resoudre = (A, b) => { const n = b.length, M = A.map((r, i) => [...r, b[i]]); for (let c = 0; c < n; c++) { let q = c; for (let i = c + 1; i < n; i++) if (Math.abs(M[i][c]) > Math.abs(M[q][c])) q = i; [M[c], M[q]] = [M[q], M[c]]; for (let i = 0; i < n; i++) if (i !== c) { const k = M[i][c] / M[c][c]; for (let j = c; j <= n; j++) M[i][j] -= k * M[c][j]; } } return M.map((r, i) => r[n] / r[i]); };
      function trace() { const K = 70, a = [0]; for (let t = 1; t <= K; t++) a.push(0.5 * a[t - 1] + (t === 1 ? 0.2 : 0) + (t === D ? 0.4 : 0)); const yy = q => { let s = 0; for (let t = 0; t + q <= K; t++) s += a[t] * a[t + q] + 0.5 ** (2 * t + q); return s; }, yx = q => q < 0 ? 0 : a[q], A = Array.from({ length: 2 * p }, () => Array(2 * p).fill(0)), b = []; for (let i = 1; i <= p; i++) { b[i - 1] = yy(i); b[p + i - 1] = yx(i); for (let j = 1; j <= p; j++) { A[i - 1][j - 1] = yy(Math.abs(i - j)); A[p + i - 1][p + j - 1] = +(i === j); A[i - 1][p + j - 1] = A[p + j - 1][i - 1] = yx(j - i); } }
        const c = resoudre(A, b), v = [0]; for (let t = 1; t <= N; t++) { let s = t <= p ? c[p + t - 1] : 0; for (let i = 1; i <= p && i < t; i++) s += c[i - 1] * v[t - i]; v.push(s); } L.setAttribute("d", chemin(v.map((q, t) => [px(t), py(q)]))); P.forEach((q, t) => { q.setAttribute("cx", px(t)); q.setAttribute("cy", py(a[t])); }); o.textContent = `Après ${D} date${D > 1 ? "s" : ""}, l'effet vrai est ${fr(a[D], 2)}. Le VAR à ${p} retard${p > 1 ? "s" : ""} trouve ${fr(v[D], 2)}. ` + (p >= D ? "Il a assez de retards : il voit tout." : "Il lui manque des retards. Même avec beaucoup de dates, il se trompe. La projection locale tombe sur les points."); }
      trace();
    },

    /* promeneurs : deux marches au hasard, avec ou sans corde ; test d'Engle et Granger sans retard, 100 dates (F-MUL, chapitre 5) */
    promeneurs(fig) {
      const W = 560, H = 270, N = 100, svg = cadre(fig, W, H, "Deux promeneurs, avec ou sans corde"), px = t => 30 + t / (N - 1) * (W - 60); el("line", { x1: 30, x2: W - 26, y1: 236, y2: 236, class: "axe" }, svg); txt(svg, 30, 20, "ligne épaisse : x ; ligne fine : y"); txt(svg, W - 26, 258, "100 dates", { "text-anchor": "end" }); const A = el("path", { class: "droite" }, svg), B = el("path", { class: "courbe" }, svg);
      let c = 0, U = [], V = []; const g = () => Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random()), tirer = () => { U = Array.from({ length: N }, g); V = Array.from({ length: N }, g); }, d = commandes(fig); curseur(d, "Force de la corde", 0, 0.5, 0.05, c, 2, v => { c = v; trace(); }); bouton(d, "Une autre promenade", () => { tirer(); trace(); }); const o = sortie(d);
      function trace() {
        let a = 0, z = 0; const x = [], y = []; for (let t = 0; t < N; t++) { a += U[t]; z = (1 - c) * z + V[t]; x.push(a); y.push(c > 0 ? a + z : z); }
        const lo = Math.min(...x, ...y), hi = Math.max(...x, ...y), py = v => 226 - (v - lo) / (hi - lo) * 190; A.setAttribute("d", chemin(x.map((v, t) => [px(t), py(v)]))); B.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)])));
        const m = v => v.reduce((p, q) => p + q, 0) / N, mx = m(x), my = m(y); let sx = 0, sy = 0, sp = 0; x.forEach((v, t) => { sx += (v - mx) ** 2; sy += (y[t] - my) ** 2; sp += (v - mx) * (y[t] - my); }); const b = sp / sx, e = x.map((v, t) => y[t] - my - b * (v - mx)), r2 = sp * sp / sx / sy, tn = Math.abs(b) / Math.sqrt((1 - r2) * sy / (N - 2) / sx); let s = 0, q = 0, w = 0; for (let t = 1; t < N; t++) { const k = e[t] - e[t - 1]; s += e[t - 1] ** 2; q += k * e[t - 1]; w += k * k; } const T = q / s / Math.sqrt((w - q * q / s) / (N - 2) / s);
        o.textContent = `La régression donne |t| = ${fr(tn, 1)} : ${tn > 1.96 ? "elle croit voir un lien" : "elle ne voit pas de lien"}. Le test sur l'écart donne ${fr(T, 1)}, pour un seuil de ${fr(-3.4, 1)} : ${T < -3.398 ? "il trouve une corde" : "il ne trouve pas de corde"}. ` + (c ? `La vérité : il y a une corde, et ${fr(100 * c, 0)}\u00a0% de l'écart disparaît à chaque date.` : "La vérité : il n'y a aucune corde.");
      }
      tirer(); trace();
    },

    /* cordetendue : y est 10 % trop haut ; chaque série réagit à l'écart, formules (5.7) et (5.8) avec une pente égale à 1 */
    cordetendue(fig) {
      const W = 560, H = 270, N = 12, svg = cadre(fig, W, H, "Deux séries qui se rapprochent après un écart de 10 %"), px = t => 50 + t / N * (W - 90), py = v => 210 - v * 16; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [0, 5, 10].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); [0, 3, 6, 9, 12].forEach(v => txt(svg, px(v), 232, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 26, 256, "dates", { "text-anchor": "end" }); txt(svg, 50, 20, "ligne épaisse : x ; ligne fine : y, en\u00a0%"); const A = el("path", { class: "droite" }, svg), B = el("path", { class: "courbe" }, svg);
      let a = 0.2, b = 0.1; const d = commandes(fig); curseur(d, "Part de l'écart corrigée par y", 0, 0.5, 0.05, a, 2, v => { a = v; trace(); }); curseur(d, "Part de l'écart corrigée par x", 0, 0.4, 0.05, b, 2, v => { b = v; trace(); }); const o = sortie(d);
      function trace() { let x = 0, y = 10; const X = [[px(0), py(0)]], Y = [[px(0), py(10)]]; for (let t = 1; t <= N; t++) { const z = y - x; y -= a * z; x += b * z; X.push([px(t), py(x)]); Y.push([px(t), py(y)]); } A.setAttribute("d", chemin(X)); B.setAttribute("d", chemin(Y)); const s = a + b; o.textContent = s < 1e-9 ? "Personne ne se corrige : l'écart reste de 10\u00a0%. Il n'y a pas de corde." : `Il reste ${fr(100 * (1 - s), 0)}\u00a0% de l'écart après chaque date. La demi-vie est ${fr(Math.log(0.5) / Math.log(1 - s), 1)} date${Math.log(0.5) / Math.log(1 - s) >= 2 ? "s" : ""}. À la fin, les deux séries se retrouvent à ${fr(10 * b / s, 1)}\u00a0%. ` + (a < 1e-9 ? "C'est x qui fait tout le travail." : b < 1e-9 ? "C'est y qui fait tout le travail." : "Les deux séries font une partie du chemin."); }
      trace();
    },

    /* troispromeneurs : trois séries, de 0 à 3 cordes ; il reste 3 - r promenades (F-MUL, chapitre 6) */
    troispromeneurs(fig) {
      const W = 560, H = 270, N = 100, svg = cadre(fig, W, H, "Trois séries, et le nombre de cordes entre elles"), px = t => 30 + t / (N - 1) * (W - 60); el("line", { x1: 30, x2: W - 26, y1: 236, y2: 236, class: "axe" }, svg); txt(svg, W - 26, 258, "100 dates", { "text-anchor": "end" }); txt(svg, 30, 20, "trois séries : épaisse, fine, en tirets"); const P = [el("path", { class: "droite" }, svg), el("path", { class: "courbe" }, svg), el("path", { class: "courbe", style: "stroke-dasharray:6 5" }, svg)];
      let r = 0, U = []; const g = () => Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random()), tirer = () => { U = [0, 1, 2].map(() => Array.from({ length: N }, g)); }, d = commandes(fig); curseur(d, "Nombre de cordes", 0, 3, 1, r, 0, v => { r = v; trace(); }); bouton(d, "Une autre promenade", () => { tirer(); trace(); }); const o = sortie(d);
      function trace() {
        const z = U.map((u, j) => { let a = 0; const m = j < r ? 0.6 : 1; return u.map(v => a = m * a + v); }), Y = z.map((v, j) => v.map((a, t) => a + (j < r && r < 3 ? z[2][t] : 0))), lo = Math.min(...Y.flat()), hi = Math.max(...Y.flat()), py = v => 226 - (v - lo) / (hi - lo) * 190; Y.forEach((v, j) => P[j].setAttribute("d", chemin(v.map((a, t) => [px(t), py(a)]))));
        o.textContent = ["Aucune corde : il y a trois promenades. Chacune va où elle veut.", "Une corde : la série épaisse et la série en tirets restent ensemble. Il reste deux promenades.", "Deux cordes : les trois séries avancent en groupe. Il reste une seule promenade.", "Trois cordes : plus personne ne se promène. Les trois séries sont stationnaires."][r];
      }
      tirer(); trace();
    },

    /* compter : trace de deux séries selon les forces et le nombre de dates, formule (6.9), seuils du cas 3 */
    compter(fig) {
      const W = 560, H = 190, S = [15.49, 3.84], svg = cadre(fig, W, H, "Statistique de la trace et seuils à 5 %"), px = v => 150 + Math.min(v, 40) / 40 * (W - 220), R = ["aucune corde ?", "une au plus ?"].map((n, i) => { const y = 44 + 58 * i; txt(svg, 140, y + 21, n, { "text-anchor": "end" }); const b = el("rect", { x: px(0), y, height: 30, class: i ? "barres" : "barres b1" }, svg); el("line", { x1: px(S[i]), x2: px(S[i]), y1: y - 6, y2: y + 36, class: "axe", style: "stroke-width:2.5" }, svg); return [b, txt(svg, 0, y + 21, "")]; }); txt(svg, 150, 20, "trace (trait vertical : seuil)");
      let a = 0.67, b = 0.11, n = 8; const d = commandes(fig); curseur(d, "Force de la première corde", 0.01, 0.8, 0.01, a, 2, v => { a = v; trace(); }); curseur(d, "Force de la seconde", 0, 0.5, 0.01, b, 2, v => { b = v; trace(); }); curseur(d, "Nombre de dates", 8, 200, 4, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() { const l = [Math.max(a, b), Math.min(a, b)], u = -n * Math.log(1 - l[1]), V = [u - n * Math.log(1 - l[0]), u]; V.forEach((v, i) => { R[i][0].setAttribute("width", px(v) - px(0)); R[i][1].setAttribute("x", Math.max(px(v), px(S[i])) + 8); R[i][1].textContent = fr(v, 1); }); o.textContent = V[0] < S[0] ? `${fr(V[0], 1)} est sous le seuil de 15,5. On s'arrête : on ne trouve aucune corde.` : V[1] < S[1] ? `${fr(V[0], 1)} dépasse 15,5 : il y a au moins une corde. ${fr(V[1], 1)} est sous 3,8 : on s'arrête. Il y a une corde.` : `Les deux statistiques dépassent leur seuil : deux cordes pour deux séries. Les deux séries sont stationnaires.`; }
      trace();
    },

    /* bornesf : F et t face à leurs deux bornes, formule (7.7) (F-MUL, chapitre 7) */
    bornesf(fig) {
      const W = 560, H = 200, B = [, [4.94, 5.73, 2.86, 3.22], [3.79, 4.85, 2.86, 3.53], [3.23, 4.35, 2.86, 3.78]], svg = cadre(fig, W, H, "Les statistiques F et t, et leurs deux bornes"), M = [12, 6], px = (i, v) => 60 + Math.min(v, M[i]) / M[i] * (W - 90), L = ["F", "t"].map((n, i) => { const y = 70 + 80 * i, z = el("rect", { y: y - 18, height: 36, class: "zone-hasard" }, svg); el("line", { x1: 60, x2: W - 30, y1: y, y2: y, class: "axe" }, svg); txt(svg, 48, y + 5, n, { "text-anchor": "end" }); return { z, a: txt(svg, 0, y - 24, "", { "text-anchor": "end" }), b: txt(svg, 0, y - 24, ""), p: el("circle", { cy: y, r: 7, class: "point" }, svg) }; }); txt(svg, 60, 20, "bande grise : on ne sait pas");
      let F = 6.3, t = 3, k = 2; const d = commandes(fig); curseur(d, "Statistique F", 0, 12, 0.1, F, 1, v => { F = v; trace(); }); curseur(d, "Statistique t, avec un signe moins", 0, 6, 0.1, t, 1, v => { t = v; trace(); }); curseur(d, "Nombre de variables x", 1, 3, 1, k, 0, v => { k = v; trace(); }); const o = sortie(d);
      function trace() { const b = B[k], V = [F, t], R = V.map((v, i) => v > b[2 * i + 1] ? 2 : v < b[2 * i] ? 0 : 1), m = ["ne trouve pas de lien", "ne sait pas", "trouve un lien"]; L.forEach((l, i) => { const x = px(i, b[2 * i]), z = px(i, b[2 * i + 1]), g = i ? "\u2212" : ""; l.z.setAttribute("x", x); l.z.setAttribute("width", z - x); l.a.setAttribute("x", x); l.a.textContent = g + fr(b[2 * i], 2); l.b.setAttribute("x", z); l.b.textContent = g + fr(b[2 * i + 1], 2); l.p.setAttribute("cx", px(i, V[i])); }); o.textContent = `F ${m[R[0]]}, t ${m[R[1]]}. ` + (R[0] === 2 && R[1] === 2 ? "On conclut à un lien, si les erreurs sont propres." : R[0] === 0 ? "On n'a pas trouvé de lien." : R[0] === 2 && R[1] === 0 ? "x explique y, mais y ne corrige pas l'écart : on ne conclut pas à un lien." : "On ne peut pas conclure."); }
      trace();
    },

    /* longterme : x monte de 1 pour toujours ; chemin de y, formule (7.9) avec p = 1 et q = 1 */
    longterme(fig) {
      const W = 560, H = 270, N = 20, svg = cadre(fig, W, H, "Chemin de y après une hausse durable de x"), px = t => 50 + t / N * (W - 90), py = v => 220 - v * 60; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [0, 1, 2, 3].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); [0, 5, 10, 15, 20].forEach(v => txt(svg, px(v), 242, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 26, 262, "dates", { "text-anchor": "end" }); txt(svg, 50, 20, "y (tirets : long terme)"); const T = el("line", { x1: 50, x2: W - 26, class: "axe", style: "stroke-dasharray:6 5" }, svg), C = el("path", { class: "courbe" }, svg);
      let r = 0.25, l = 1.5, w = 0.2; const d = commandes(fig); curseur(d, "Part de l'écart corrigée par date", 0.05, 0.9, 0.05, r, 2, v => { r = v; trace(); }); curseur(d, "Effet de long terme", 0, 3, 0.1, l, 1, v => { l = v; trace(); }); curseur(d, "Effet tout de suite", 0, 2, 0.1, w, 1, v => { w = v; trace(); }); const o = sortie(d);
      function trace() { const y = [w]; for (let t = 1; t <= N; t++) y.push(y[t - 1] - r * (y[t - 1] - l)); C.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)]))); T.setAttribute("y1", py(l)); T.setAttribute("y2", py(l)); const h = Math.log(0.5) / Math.log(1 - r); o.textContent = `Dans l'équation : ρ = ${fr(-r, 2)}, δ = ${fr(r * l, 3)} et β = ${fr(l, 1)}. La moitié du chemin est faite en ${fr(h, 1)} date${h >= 2 ? "s" : ""}. ` + (Math.abs(w - l) < 0.05 ? "L'effet complet arrive tout de suite." : w > l ? "y monte trop, puis redescend." : r < 0.11 ? "Après 20 dates, on n'est pas encore arrivé : un lien lent se mesure mal." : "y monte peu à peu."); }
      trace();
    },

    /* escaliers : x coupé en hausses et baisses, y = effet des hausses + effet des baisses, formule (8.10) (F-MUL, chapitre 8) */
    escaliers(fig) {
      const W = 560, H = 298, X = [0]; [2, 1, -2, -1, 1, 2, 1, -3, -1, 2, 2, -1, -2, 1, 2, -2, -1, 2, 1, -2, 1, -2, 2, 1, -1, -2, 2, -1, 1, -1].forEach(v => X.push(X.at(-1) + v / 2)); const N = X.length - 1, svg = cadre(fig, W, H, "Une série x qui monte et descend, et y calculé avec deux effets"), px = t => 50 + t / N * (W - 90), py = v => 150 - v * 4.4; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [-20, -10, 0, 10, 20].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); [0, 10, 20, 30].forEach(v => txt(svg, px(v), 264, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 26, 284, "dates", { "text-anchor": "end" }); txt(svg, 50, 20, "trait plein : y ; tirets : x"); el("path", { d: chemin(X.map((v, t) => [px(t), py(v)])), class: "courbe", style: "stroke-dasharray:6 5" }, svg); const C = el("path", { class: "courbe" }, svg);
      let a = 1, b = 1; const d = commandes(fig); curseur(d, "Effet d'une hausse de 1", -1, 1, 0.1, a, 1, v => { a = v; trace(); }); curseur(d, "Effet d'une baisse de 1", -1, 1, 0.1, -b, 1, v => { b = -v; trace(); }); const o = sortie(d);
      function trace() { let h = 0, m = 0; const y = X.map((v, t) => { const e = t ? v - X[t - 1] : 0; if (e > 0) h += e; else m += e; return a * h + b * m; }); C.setAttribute("d", chemin(y.map((v, t) => [px(t), py(v)]))); const g = Math.round(10 * (a - b)) / 10, f = y[N]; o.textContent = `x est revenu à ${fr(X[N], 1)} après avoir parcouru ${fr(h - m, 1)}. y finit à ${fr(f, 1)}. ` + (g === 0 ? "Une hausse et une baisse ont le même effet, au signe près : y suit x." : g > 0 ? "y monte peu à peu, comme si le temps le poussait. Une série qui monte toute seule donnerait la même courbe." : "y descend peu à peu, comme si le temps le tirait vers le bas."); }
      trace();
    },

    /* deuxsens : x monte ou baisse de 1 pour toujours ; deux chemins, formule (8.8) avec p = 1 */
    deuxsens(fig) {
      const W = 560, H = 298, N = 20, svg = cadre(fig, W, H, "Chemin de y après une hausse et après une baisse de x"), px = t => 50 + t / N * (W - 90), py = v => 145 - v * 50; el("line", { x1: 50, x2: W - 26, y1: py(0), y2: py(0), class: "axe" }, svg); [-2, -1, 0, 1, 2].forEach(v => txt(svg, 42, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); [0, 5, 10, 15, 20].forEach(v => txt(svg, px(v), 264, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 26, 284, "dates", { "text-anchor": "end" }); txt(svg, 50, 20, "trait plein : hausse ; tirets : baisse"); const A = el("path", { class: "courbe" }, svg), B = el("path", { class: "courbe", style: "stroke-dasharray:6 5" }, svg);
      let r = 0.3, a = 1, b = 1.6, c = 0.2, e = 1; const d = commandes(fig); curseur(d, "Hausse : effet tout de suite", 0, 2, 0.1, c, 1, v => { c = v; trace(); }); curseur(d, "Hausse : effet de long terme", 0, 2, 0.1, a, 1, v => { a = v; trace(); }); curseur(d, "Baisse : effet tout de suite", 0, 2, 0.1, e, 1, v => { e = v; trace(); }); curseur(d, "Baisse : effet de long terme", 0, 2, 0.1, b, 1, v => { b = v; trace(); }); curseur(d, "Part de l'écart corrigée par date", 0.05, 0.9, 0.05, r, 2, v => { r = v; trace(); }); const o = sortie(d);
      function trace() { const y = (w, l, g) => Array.from({ length: N + 1 }, (_, t) => [px(t), py(g * (l + (w - l) * (1 - r) ** t))]), x = Math.abs(c - e) < 0.05, z = Math.abs(a - b) < 0.05; A.setAttribute("d", chemin(y(c, a, 1))); B.setAttribute("d", chemin(y(e, b, -1))); o.textContent = `Somme des deux effets : ${fr(c - e, 1)} tout de suite, ${fr(a - b, 1)} à la fin. ` + (x && z ? "Les deux courbes sont des reflets : aucune asymétrie." : z ? "Asymétrie de court terme seulement : la différence s'efface avec le temps." : x ? "Asymétrie de long terme seulement : la différence grandit avec le temps." : "Asymétrie à court terme et à long terme."); }
      trace();
    },

    /* melange : une idée de départ, des données, une idée corrigée ; formule (9.5) avec un seul coefficient (F-MUL, chapitre 9) */
    melange(fig) {
      const W = 560, H = 268, svg = cadre(fig, W, H, "Trois courbes : l'idée de départ, les données et l'idée corrigée"), px = v => 40 + (v + 1.5) / 4 * (W - 80), HA = 170; el("line", { x1: 40, x2: W - 40, y1: 220, y2: 220, class: "axe" }, svg); [-1, 0, 1, 2].forEach(v => txt(svg, px(v), 242, fr(v, 0), { "text-anchor": "middle" })); txt(svg, W - 40, 260, "effet", { "text-anchor": "end" }); txt(svg, 40, 24, "points : idée ; tirets : données ; trait plein : mélange"); const C = ["2 5", "8 5", "none"].map(s => el("path", { class: "courbe", style: `stroke-dasharray:${s}` }, svg));
      let m = 0, w = 10, b = 1, n = 10; const d = commandes(fig); curseur(d, "Idée de départ", -0.5, 1.5, 0.1, m, 1, v => { m = v; trace(); }); curseur(d, "Poids de l'idée, en dates inventées", 1, 60, 1, w, 0, v => { w = v; trace(); }); curseur(d, "Ce que disent les données", -0.5, 1.5, 0.1, b, 1, v => { b = v; trace(); }); curseur(d, "Nombre de vraies dates", 1, 60, 1, n, 0, v => { n = v; trace(); }); const o = sortie(d);
      function trace() { const r = (w * m + n * b) / (w + n), max = Math.sqrt(w + n); [[m, w], [b, n], [r, w + n]].forEach(([c, k], i) => { const P = []; for (let q = 0; q <= 160; q++) { const v = -1.5 + q / 40; P.push([px(v), 220 - HA * Math.sqrt(k) / max * Math.exp(-k * (v - c) ** 2 / 2)]); } C[i].setAttribute("d", chemin(P)); }); const s = n / (w + n); o.textContent = `Mélange : (${w} × ${fr(m, 1)} + ${n} × ${fr(b, 1)}) / ${w + n} = ${fr(r, 2)}. ` + (Math.abs(m - b) < 0.05 ? "L'idée et les données sont d'accord : on est plus sûr." : s > 0.8 ? "Les données gagnent : l'idée de départ compte peu." : s < 0.2 ? "L'idée gagne : on écoute à peine les données." : "Chacune tire de son côté."); }
      trace();
    },

    /* serrer : l'examen des neuf séries américaines, selon la force de l'idée ; résultats du programme bayesien */
    serrer(fig) {
      const G = [0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1, 2, 10], E = [[2.261, 2.26, 2.244, 2.249, 2.31, 2.38, 2.503, 2.674, 2.879, 3.006, 3.08], [2.642, 2.503, 2.389, 2.367, 2.387, 2.413, 2.455, 2.506, 2.558, 2.589, 2.608], [0.226, 0.216, 0.192, 0.184, 0.189, 0.194, 0.204, 0.219, 0.236, 0.245, 0.249]], M = [3.084, 2.609, 0.25], S = [2.065, 2.357, 0.177], N = ["la production", "les prix", "le chômage"], W = 560, H = 280, svg = cadre(fig, W, H, "Erreur de prévision selon la liberté laissée aux données"), px = i => 60 + i / 10 * (W - 100), py = v => 210 - (v - 60) / 45 * 160; [70, 80, 90, 100].forEach(v => txt(svg, 50, py(v) + 5, fr(v, 0), { "text-anchor": "end" })); [0, 3, 5, 8, 10].forEach(i => txt(svg, px(i), 238, fr(G[i], G[i] < 0.1 ? 2 : G[i] < 1 ? 1 : 0), { "text-anchor": "middle" })); txt(svg, W - 40, 262, "liberté laissée aux données, λ", { "text-anchor": "end" }); txt(svg, 60, 24, "erreur ; 100 : VAR ordinaire ; tirets : série seule"); el("line", { x1: 60, x2: W - 40, y1: py(100), y2: py(100), class: "axe" }, svg); const T = el("line", { x1: 60, x2: W - 40, class: "axe", style: "stroke-dasharray:6 5" }, svg), C = el("path", { class: "courbe" }, svg), P = el("circle", { r: 7, class: "point" }, svg);
      let i = 10, j = 0; const d = commandes(fig); curseur(d, "Cran, de l'idée forte à l'idée faible", 1, 11, 1, i + 1, 0, v => { i = v - 1; trace(); }); curseur(d, "Série : 1 production, 2 prix, 3 chômage", 1, 3, 1, 1, 0, v => { j = v - 1; trace(); }); const o = sortie(d);
      function trace() { const y = E[j].map(v => 100 * v / M[j]), s = 100 * S[j] / M[j], b = y.indexOf(Math.min(...y)); C.setAttribute("d", chemin(y.map((v, k) => [px(k), py(v)]))); P.setAttribute("cx", px(i)); P.setAttribute("cy", py(y[i])); T.setAttribute("y1", py(s)); T.setAttribute("y2", py(s)); o.textContent = `Avec λ = ${fr(G[i], 2)}, l'erreur sur ${N[j]} est ${fr(y[i], 0)} % de celle du VAR ordinaire. ` + (i === b ? "C'est le meilleur réglage." : i < b ? "On n'écoute pas assez les données." : "On écoute aussi le hasard.") + ` Une série étudiée seule fait ${fr(s, 0)} %.`; }
      trace();
    },

    /* types : parts des trois types et effet local, formules (8.3) et (8.6) */
    types(fig) {
      const W = 560, H = 170, L = W - 4, svg = cadre(fig, W, H, "Parts des toujours, des conformes et des jamais"), G = el("g", {}, svg), d = commandes(fig), v = {};
      [["p1", "Traités avec l'instrument (%)", "41,395"], ["p0", "Traités sans l'instrument (%)", "34,642"], ["y1", "Moyenne de y avec", "18,808"], ["y0", "Moyenne de y sans", "19,234"]].forEach(([k, n, x]) => { v[k] = champ(d, n, x, t => { v[k] = t; trace(); }); }); const o = sortie(d), sg = t => fr(t, Math.min(4, Math.max(1, 2 - Math.floor(Math.log10(Math.abs(t) || 1)))));
      function trace() {
        G.replaceChildren(); const { p1, p0, y1, y0 } = v; if (![p1, p0, y1, y0].every(isFinite) || p1 < 0 || p0 < 0 || p1 > 100 || p0 > 100) { o.textContent = "Entrez deux pourcentages entre 0 et 100, puis deux moyennes."; return; }
        if (p1 <= p0) { o.textContent = p1 === p0 ? "L'instrument ne change la décision de personne : aucun effet n'est mesurable." : "L'instrument fait baisser la part des traités. Échangez les rôles : appelez « avec » le groupe où il y a le plus de traités."; return; }
        const c = p1 - p0; let x = 2; [["toujours", p0, "barres"], ["conformes", c, "barres b1"], ["jamais", 100 - p1, "aire"]].forEach(([n, t, k], i) => { el("rect", { x, y: 12, width: Math.max(0, t / 100 * L), height: 62, class: k }, G); x += t / 100 * L; const X = 4 + i * 188; el("rect", { x: X, y: 100, width: 16, height: 16, class: k }, G); txt(G, X + 24, 114, n); txt(G, X + 24, 140, fr(t, 1) + "\u00a0%"); });
        const e = (y1 - y0) / (c / 100); o.textContent = `Effet de l'instrument sur y : ${sg(y1 - y0)}. Effet local : ${sg(e)}, chez les ${fr(c, 1)}\u00a0% de conformes. ` + (p0 === 0 ? "Personne n'est traité sans l'instrument : c'est aussi l'effet moyen chez les personnes traitées." : `On ne sait rien de l'effet chez les ${fr(p0, 1)}\u00a0% de « toujours » et les ${fr(100 - p1, 1)}\u00a0% de « jamais ».`);
      }
      trace();
    },

    /* rebelles : ce que trouve l'instrument quand la monotonie échoue, formule (8.4) */
    rebelles(fig) {
      const W = 560, H = 230, A = 20, L = 100, px = t => L + (t + A) / (2 * A) * (W - L - 16), svg = cadre(fig, W, H, "Effet chez les conformes, effet chez les rebelles et valeur trouvée par l'instrument"), Y = [46, 96, 146];
      for (let k = -A; k <= A; k += 10) { el("line", { x1: px(k), x2: px(k), y1: 20, y2: 172, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), 192, fr(k, 0), { "text-anchor": k === A ? "end" : "middle" }); } txt(svg, W - 16, 220, "effet du traitement", { "text-anchor": "end" });
      ["conformes", "rebelles", "instrument"].forEach((n, i) => txt(svg, 0, Y[i] + 5, n)); const f = el("line", { y1: Y[2], y2: Y[2], class: "droite" }, svg), Q = ["point", "barres b2", "cible"].map((k, i) => el("circle", { cy: Y[i], r: 7, class: k }, svg)), d = commandes(fig); let c = 10, r = 3, a = -6, b = -2;
      curseur(d, "Part des conformes (%)", 0, 60, 1, 10, 0, v => { c = v; trace(); }); curseur(d, "Part des rebelles (%)", 0, 40, 1, 3, 0, v => { r = v; trace(); }); curseur(d, "Effet chez les conformes", -10, 10, 0.5, -6, 1, v => { a = v; trace(); }); curseur(d, "Effet chez les rebelles", -10, 10, 0.5, -2, 1, v => { b = v; trace(); }); const o = sortie(d);
      function trace() {
        Q[0].setAttribute("cx", px(a)); Q[1].setAttribute("cx", px(b)); const vu = c !== r; [Q[2], f].forEach(e => vu ? e.removeAttribute("display") : e.setAttribute("display", "none"));
        if (!vu) { o.textContent = "Autant de conformes que de rebelles : l'instrument ne change pas la part des traités, et le rapport n'existe pas."; return; }
        const t = (c * a - r * b) / (c - r), g = Math.max(-A, Math.min(A, t)); Q[2].setAttribute("cx", px(g)); f.setAttribute("x1", px(a)); f.setAttribute("x2", px(g)); const lo = Math.min(a, b), hi = Math.max(a, b);
        o.textContent = `L'instrument trouve ${fr(t, 2)}${Math.abs(t) > A ? ", hors du graphique" : ""}. Poids des conformes : ${fr(c / (c - r), 2)} ; poids des rebelles : ${fr(-r / (c - r), 2)}. ` + (r === 0 ? "Sans rebelles, c'est l'effet chez les conformes." : Math.abs(a - b) < 1e-9 ? "Les deux effets sont égaux : les rebelles ne gênent pas." : c < r ? "Il y a plus de rebelles que de conformes : les rôles sont inversés." : a * b > 0 && t * a <= 0 ? "Les deux effets ont le même signe, et l'instrument trouve zéro ou le signe contraire." : t < lo - 1e-9 || t > hi + 1e-9 ? "Cette valeur n'est pas entre les deux effets : ce n'est pas une moyenne." : "");
      }
      trace();
    },

    /* gain : écart-type de SUR rapporté à celui des moindres carrés, formule (7.7) */
    gain(fig) {
      const W = 560, H = 340, g = 48, b = 52, h0 = 34, px = t => g + t * (W - g - 20), py = y => H - b - y * (H - b - h0), svg = cadre(fig, W, H, "Écart-type de l'estimation commune, en pour cent de celui des moindres carrés, selon la corrélation des erreurs");
      [0, 0.25, 0.5, 0.75, 1].forEach(t => { el("line", { x1: px(t), x2: px(t), y1: h0, y2: H - b, class: t ? "grille" : "axe" }, svg); txt(svg, px(t), H - b + 18, fr(t, 2), { "text-anchor": "middle" }); el("line", { x1: g, x2: W - 20, y1: py(t), y2: py(t), class: t ? "grille" : "axe" }, svg); txt(svg, g - 6, py(t) + 4, fr(100 * t, 0), { "text-anchor": "end" }); });
      txt(svg, g + 4, 20, "écart-type (100 = moindres carrés)"); txt(svg, W - 20, H - 9, "lien entre les erreurs", { "text-anchor": "end" });
      const c = el("path", { class: "droite" }, svg), pt = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig), f = (p, r) => p * r === 1 ? 1 : Math.sqrt((1 - p * p) / (1 - p * p * r * r)); let p = 0.73, r = 0.7;
      curseur(d, "Lien entre les erreurs", 0, 0.99, 0.01, 0.73, 2, v => { p = v; trace(); }); curseur(d, "Lien entre les variables explicatives", 0, 1, 0.01, 0.7, 2, v => { r = v; trace(); }); const o = sortie(d);
      function trace() {
        let s = ""; for (let k = 0; k <= 200; k++) { const t = Math.min(0.9999, k / 200); s += (k ? "L" : "M") + px(t).toFixed(1) + " " + py(f(t, r)).toFixed(1); } c.setAttribute("d", s); const q = f(p, r), e = 100 * (1 - q); pt.setAttribute("cx", px(p)); pt.setAttribute("cy", py(q));
        o.textContent = `L'écart-type est multiplié par ${fr(q, 2)}, soit ${fr(e, 0)}\u00a0% de moins. C'est comme avoir ${fr(1 / (q * q), 1)} fois plus d'observations. ` + (p === 0 ? "Erreurs non liées : rien à gagner." : r === 1 ? "Mêmes variables partout : rien à gagner, même si les erreurs sont très liées." : e < 10 ? "Le gain est faible." : e < 30 ? "Le gain est utile." : "Le gain est grand.");
      }
      trace();
    },

    /* klein : effet d'une dépense publique plus élevée de 1 dans le modèle (7.11)-(7.12) ; coefficients produits par ensemble.py */
    klein(fig) {
      const W = 560, H = 350, g = 40, b = 52, h0 = 34, n = 20, lo = -9, hi = 9, px = t => g + t / 20.5 * (W - g - 14), py = y => H - b - (y - lo) / (hi - lo) * (H - b - h0), svg = cadre(fig, W, H, "Effet année par année d'une dépense publique plus élevée de 1 sur la production");
      for (let k = 0; k <= 20; k += 5) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); if (k) txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": "middle" }); }
      for (let k = lo; k <= hi; k += 3) { el("line", { x1: g, x2: W - 14, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, g + 4, 20, "production supplémentaire"); txt(svg, W - 14, H - 9, "année", { "text-anchor": "end" });
      const zone = el("rect", { x: px(0.5), y: py(0) - 3, height: 6, class: "aire" }, svg), M = el("path", { class: "reference" }, svg), T = el("path", { class: "droite" }, svg), pt = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig);
      const B = { m: [0.192934, 0.089885, 0.796219, 0.479636, 0.333039, -0.111795, 0.439477, 0.14609, 0.130245], t: [0.12489, 0.163144, 0.790081, -0.013079, 0.755724, -0.194848, 0.400492, 0.181291, 0.149674] };
      function effets(c, D) { // Y = [a2 P + b2 P + b3 K + G + (a3 - a1 - b1) c2 Y₋₁] / [1 - a1 - b1 - (a3 - a1 - b1) c1]
        let P = 0, Y = 0, K = 0; const R = [], e = c[0] + c[3], h = c[2] - e; for (let i = 0; i < n; i++) { const y = ((c[1] + c[4]) * P + c[5] * K + (i < D ? 1 : 0) + h * c[7] * Y) / (1 - e - h * c[6]), w = c[6] * y + c[7] * Y, p = y - w; K += c[3] * p + c[4] * P + c[5] * K; P = p; Y = y; R.push(y); } return R;
      }
      const ch = R => R.map((v, i) => (i ? "L" : "M") + px(i + 1).toFixed(1) + " " + py(v).toFixed(1)).join(""); let D = 20; curseur(d, "Durée de la dépense, en années (20 = permanente)", 1, 20, 1, 20, 0, v => { D = v; trace(); }); const o = sortie(d);
      function trace() {
        const m = effets(B.m, D), t = effets(B.t, D), i = t.indexOf(Math.max(...t)), j = m.indexOf(Math.max(...m)), S = R => R.reduce((s, v) => s + v, 0), a = k => k ? `l'année ${k + 1}` : "la première année"; M.setAttribute("d", ch(m)); T.setAttribute("d", ch(t)); pt.setAttribute("cx", px(i + 1)); pt.setAttribute("cy", py(t[i])); zone.setAttribute("width", px(D + 0.5) - px(0.5) > W - 14 - px(0.5) ? W - 14 - px(0.5) : px(D + 0.5) - px(0.5));
        o.textContent = `Triples moindres carrés : ${fr(t[0], 2)} la première année, au plus ${fr(t[i], 2)} ${a(i)}. Les moindres carrés annoncent ${fr(m[0], 2)}, puis au plus ${fr(m[j], 2)} ${a(j)}. ` + (D < 20 ? `Sur vingt ans, la production augmente en tout de ${fr(S(t), 1)} pour ${fr(D, 0)} dépensé${D > 1 ? "s" : ""}.` : "L'effet monte, puis redescend : le capital accumulé freine l'investissement.");
      }
      trace();
    },

    /* taxe : partage d'une taxe ou d'une subvention, formules (6.8) */
    taxe(fig) {
      const W = 560, H = 370, g = 48, b = 50, h0 = 34, A = 36, px = v => g + (v + A) / (2 * A) * (W - g - 16), py = v => H - b - (v + A) / (2 * A) * (H - b - h0), svg = cadre(fig, W, H, "Offre et demande avant et après une taxe, variations en pour cent");
      for (let k = -30; k <= 30; k += 10) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); el("line", { x1: g, x2: W - 16, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": "middle" }); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 16, H - 9, "variation du prix (%)", { "text-anchor": "end" }); txt(svg, g + 4, 20, "variation de la quantité (%)");
      const cp = el("clipPath", { id: "coupe-taxe" }, svg); el("rect", { x: g, y: h0, width: W - g - 16, height: H - b - h0 }, cp);
      const Z = el("g", { "clip-path": "url(#coupe-taxe)" }, svg), D = el("line", { class: "vrai" }, Z), O = el("line", { class: "reference" }, Z), T = el("line", { class: "droite" }, Z); el("circle", { cx: px(0), cy: py(0), r: 5, class: "point" }, Z); const P = el("circle", { r: 7, class: "cible" }, Z), d = commandes(fig); let a = 0.85, c = 1.25, t = 10;
      curseur(d, "Demande : réaction au prix", 0, 3, 0.05, 0.85, 2, v => { a = v; trace(); }); curseur(d, "Offre : réaction au prix", 0, 5, 0.05, 1.25, 2, v => { c = v; trace(); }); curseur(d, "Taxe, ou subvention si négative (%)", -30, 30, 1, 10, 0, v => { t = v; trace(); }); const o = sortie(d);
      const trait = (l, f) => Object.entries({ x1: px(-A), y1: py(f(-A)), x2: px(A), y2: py(f(A)) }).forEach(([q, v]) => l.setAttribute(q, v));
      function trace() {
        trait(D, p => -a * p); trait(O, p => c * p); trait(T, p => c * (p - t));
        if (a + c === 0) { P.setAttribute("display", "none"); o.textContent = "Si personne ne réagit au prix, le modèle ne dit pas comment la taxe se partage : B n'est pas inversible."; return; }
        P.removeAttribute("display"); const s = c / (a + c), p = s * t, q = -a * p, S = t < 0; P.setAttribute("cx", px(p)); P.setAttribute("cy", py(q));
        if (t === 0) { o.textContent = "Sans taxe ni subvention, rien ne change."; return; }
        const v = Math.abs(p - t), r = x => fr(Math.abs(x), 1) + "\u00a0%";
        o.textContent = `L'acheteur paie ${r(p)} ${S ? "de moins" : "de plus"}. Le vendeur reçoit ${r(v)} ${S ? "de plus" : "de moins"}. La quantité ${q === 0 ? "ne change pas" : (S ? "augmente de " : "baisse de ") + r(q)}. ${S ? "Part de la subvention qui va à l'acheteur" : "Part de la taxe payée par l'acheteur"} : ${fr(100 * s, 0)}\u00a0%. ` + (Math.abs(a - c) < 1e-9 ? "Les deux côtés réagissent autant : ils partagent à égalité." : a < c ? `L'acheteur réagit le moins : il ${S ? "profite le plus" : "paie le plus"}.` : `Le vendeur réagit le moins : il ${S ? "profite le plus" : "paie le plus"}.`);
      }
      trace();
    },

    /* depense : consommation et revenu (6.9), droite des moindres carrés et multiplicateur annoncé (6.11) */
    depense(fig) {
      const W = 560, H = 370, g = 26, b = 30, h0 = 34, svg = cadre(fig, W, H, "Consommation et revenu d'une économie simulée, vraie droite et droite des moindres carrés"), X = (W + g - 14) / 2, Y = (H - b + h0) / 2, rx = (W - g - 14) / 2, ry = (H - b - h0) / 2;
      el("line", { x1: g, x2: W - 14, y1: H - b, y2: H - b, class: "axe" }, svg); el("line", { x1: g, x2: g, y1: h0, y2: H - b, class: "axe" }, svg); txt(svg, W - 14, H - 9, "revenu", { "text-anchor": "end" }); txt(svg, g, 20, "consommation");
      const cp = el("clipPath", { id: "coupe-depense" }, svg); el("rect", { x: g, y: h0, width: W - g - 14, height: H - b - h0 }, cp);
      const Z = el("g", { "clip-path": "url(#coupe-depense)" }, svg), G = el("g", { class: "points" }, Z), V = el("line", { class: "vrai" }, Z), M = el("line", { class: "droite" }, Z), d = commandes(fig);
      let h = 20261224; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()), n = 200, T = Array.from({ length: n }, () => [z(), z()]), C = T.map(() => el("circle", { r: 2.6 }, G)); let be = 0.55, r = 0.5;
      curseur(d, "Vraie propension à consommer", 0, 0.9, 0.05, 0.55, 2, v => { be = v; trace(); }); curseur(d, "Chocs de consommation, si ceux de la dépense valent 1", 0, 2, 0.1, 0.5, 1, v => { r = v; trace(); }); const o = sortie(d);
      function trace() {
        const k = 1 / (1 - be), m = 3 * k * Math.sqrt(1 + r * r), px = v => X + v / m * rx, py = v => Y - v / m * ry, bs = be + (1 - be) * r * r / (1 + r * r);
        T.forEach(([e, f], i) => { const y = k * (e + r * f); C[i].setAttribute("cx", px(y).toFixed(1)); C[i].setAttribute("cy", py(be * y + r * f).toFixed(1)); });
        [[V, be], [M, bs]].forEach(([l, s]) => Object.entries({ x1: px(-m), y1: py(-s * m), x2: px(m), y2: py(s * m) }).forEach(([q, v]) => l.setAttribute(q, v)));
        o.textContent = `Vraie propension : ${fr(be, 2)}, vrai multiplicateur : ${fr(k, 2)}. Les moindres carrés visent ${fr(bs, 2)} et annoncent un multiplicateur de ${fr(1 / (1 - bs), 2)}. ` + (r === 0 ? "Sans choc de consommation, il n'y a pas de biais." : `C'est ${fr(1 + r * r, 2)} fois le vrai.`);
      }
      trace();
    },

    /* hausman : deux estimations et leurs écarts-types, statistique (5.4) */
    hausman(fig) {
      const W = 560, H = 210, L = 150, svg = cadre(fig, W, H, "Les deux estimations avec leurs intervalles à 95 %"), G = el("g", {}, svg), d = commandes(fig), v = {};
      [["a", "Moindres carrés", "0,0747"], ["sa", "Écart-type (moindres carrés)", "0,0035"], ["b", "Avec instruments", "0,1571"], ["sb", "Écart-type (instruments)", "0,0526"]].forEach(([k, n, x]) => { v[k] = champ(d, n, x, t => { v[k] = t; trace(); }); }); const o = sortie(d), phi = x => { const t = 1 / (1 + 0.2316419 * Math.abs(x)), q = Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI) * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return x > 0 ? 1 - q : q; }, sg = t => fr(t, Math.min(5, Math.max(0, 3 - Math.ceil(Math.log10(Math.abs(t) || 1)))));
      function trace() {
        G.replaceChildren(); const { a, sa, b, sb } = v; if (![a, sa, b, sb].every(isFinite) || sa <= 0 || sb <= 0) { o.textContent = "Entrez quatre nombres ; les deux écarts-types doivent être positifs."; return; }
        const I = [[a - 1.96 * sa, a + 1.96 * sa, a], [b - 1.96 * sb, b + 1.96 * sb, b]]; let lo = Math.min(0, I[0][0], I[1][0]), hi = Math.max(0, I[0][1], I[1][1]); const m = (hi - lo) * 0.08; lo -= m; hi += m; const px = t => L + (t - lo) / (hi - lo) * (W - L - 16), Y = [50, 110];
        el("line", { x1: px(0), x2: px(0), y1: 14, y2: 150, class: "axe" }, G); txt(G, px(0), 170, "0", { "text-anchor": "middle" }); txt(G, W - 16, H - 9, "effet estimé", { "text-anchor": "end" });
        ["moindres carrés", "instruments"].forEach((n, i) => { txt(G, 0, Y[i] + 5, n); el("line", { x1: px(I[i][0]), x2: px(I[i][1]), y1: Y[i], y2: Y[i], class: i ? "droite" : "reference" }, G); el("circle", { cx: px(I[i][2]), cy: Y[i], r: 7, class: i ? "cible" : "point" }, G); });
        if (sb <= sa) { o.textContent = "L'écart-type avec instruments devrait être plus grand que celui des moindres carrés. Vérifiez que les deux viennent du même échantillon et de la formule simple. Sinon, utilisez la régression augmentée."; return; }
        const h = (b - a) ** 2 / (sb * sb - sa * sa), p = 2 * (1 - phi(Math.sqrt(h))), r = h > 3.841458820694124;
        o.textContent = `Écart : ${sg(b - a)}. H = ${fr(h, 2)}, p-valeur ${p < 0.001 ? "inférieure à 0,001" : fr(p, 3)}. ` + (r ? "On rejette l'exogénéité à 5\u00a0% : si les instruments sont valides, les moindres carrés se trompent." : `On ne rejette pas l'exogénéité à 5\u00a0%. Cela ne prouve pas qu'elle est vraie${I[1][0] < 0 && I[1][1] > 0 || sb > 3 * sa ? " : l'estimation avec instruments est peu précise, et le test voit mal" : ""}.`) + " Publiez les deux estimations.";
      }
      trace();
    },

    /* accord : puissance du test de suridentification, deux instruments non corrélés de force 0,5 et de variance 1, erreur de variance 1 */
    accord(fig) {
      const W = 560, H = 340, g = 48, b = 52, h0 = 34, px = t => g + (t + 0.3) / 0.6 * (W - g - 16), py = y => H - b - y * (H - b - h0), svg = cadre(fig, W, H, "Probabilité que le test signale un problème selon le défaut du second instrument");
      for (let k = -3; k <= 3; k++) { el("line", { x1: px(k / 10), x2: px(k / 10), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k / 10), H - b + 18, fr(k / 10, 1), { "text-anchor": k === 3 ? "end" : "middle" }); }
      [0, 0.25, 0.5, 0.75, 1].forEach(y => { el("line", { x1: g, x2: W - 16, y1: py(y), y2: py(y), class: y ? "grille" : "axe" }, svg); txt(svg, g - 6, py(y) + 4, fr(100 * y, 0), { "text-anchor": "end" }); });
      txt(svg, g + 4, 20, "probabilité de rejet (%)"); txt(svg, W - 16, H - 9, "défaut du second instrument", { "text-anchor": "end" });
      const c = el("path", { class: "droite" }, svg), pt = el("circle", { r: 7, class: "cible" }, svg), d = commandes(fig); let a = 0.1, e = 0.1, n = 400;
      curseur(d, "Défaut du premier instrument", -0.3, 0.3, 0.05, 0.1, 2, v => { a = v; trace(); }); curseur(d, "Défaut du second instrument", -0.3, 0.3, 0.05, 0.1, 2, v => { e = v; trace(); }); curseur(d, "Observations", 100, 2000, 100, 400, 0, v => { n = v; trace(); }); const o = sortie(d);
      const phi = x => { const t = 1 / (1 + 0.2316419 * Math.abs(x)), q = Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI) * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return x > 0 ? 1 - q : q; }, P = t => { const l = Math.sqrt(n / 2) * Math.abs(a - t); return phi(l - 1.959964) + phi(-l - 1.959964); };
      function trace() {
        let s = ""; for (let k = 0; k <= 240; k++) { const t = -0.3 + 0.6 * k / 240; s += (k ? "L" : "M") + px(t).toFixed(1) + " " + py(P(t)).toFixed(1); } c.setAttribute("d", s); const p = P(e), m = 1 + a + e; pt.setAttribute("cx", px(e)); pt.setAttribute("cy", py(p));
        o.textContent = `Vrai effet : 1. Le premier instrument vise ${fr(1 + 2 * a, 2)}, le second ${fr(1 + 2 * e, 2)}, la combinaison ${fr(m, 2)}. Le test signale un problème dans ${fr(100 * p, 0)}\u00a0% des études. ` + (a === 0 && e === 0 ? "Les deux instruments sont bons." : a === e ? "Les deux se trompent de la même façon : le test se tait, et le résultat est faux." : Math.abs(m - 1) < 1e-9 ? "Les deux défauts se compensent : la combinaison vise juste, par hasard." : p > 0.8 ? "Le désaccord est visible." : "Le désaccord passe souvent inaperçu.");
      }
      trace();
    },

    /* faible : 5 000 tirages de la loi limite (4.5), vrai effet 1 ; couverture des intervalles (4.8) et d'Anderson et Rubin */
    faible(fig) {
      const W = 560, H = 330, b = 52, A = -2, L = 6, K = 60, top = 14, px = v => 14 + (v - A) / L * (W - 28), svg = cadre(fig, W, H, "Répartition des estimations par instrument ; un trait marque la vraie valeur, un autre la valeur visée par les moindres carrés sans instrument utile");
      const G = Array.from({ length: K }, (_, k) => el("rect", { x: px(A + k * L / K) + 0.5, width: (W - 28) / K - 1, class: "barres" }, svg)); el("line", { x1: 14, x2: W - 14, y1: H - b, y2: H - b, class: "axe" }, svg);
      for (let k = A; k <= A + L; k++) txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": k === A ? "start" : k === A + L ? "end" : "middle" }); txt(svg, W - 14, H - 9, "estimation", { "text-anchor": "end" });
      el("line", { x1: px(1), x2: px(1), y1: top, y2: H - b, class: "vrai" }, svg); const mc = el("line", { y1: top, y2: H - b, class: "reference" }, svg);
      let h = 20261224; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()), N = 5000, T = Array.from({ length: N }, () => [z(), z()]), c = 3.841458820694124;
      const d = commandes(fig); let f = 3, r = 0.9; curseur(d, "Valeur moyenne de F", 1, 50, 0.5, 3, 1, v => { f = v; trace(); }); curseur(d, "Lien entre les deux erreurs", 0, 0.99, 0.01, 0.9, 2, v => { r = v; trace(); }); const o = sortie(d);
      function trace() {
        const mu = Math.sqrt(f - 1), s = Math.sqrt(1 - r * r), C = new Array(K).fill(0); let wa = 0, ar = 0, hors = 0; const E = T.map(([v, e]) => { const w = r * v + s * e, q = w / (mu + v), y = q * (mu + v); if (y * y <= c * (1 - 2 * r * q + q * q)) wa++; if (w * w <= c) ar++; const k = Math.floor((1 + q - A) / L * K); if (k >= 0 && k < K) C[k]++; else hors++; return 1 + q; });
        const M = Math.max(...C); C.forEach((v, k) => { const t = v / M * (H - b - top); G[k].setAttribute("height", t.toFixed(1)); G[k].setAttribute("y", (H - b - t).toFixed(1)); }); mc.setAttribute("x1", px(1 + r)); mc.setAttribute("x2", px(1 + r)); E.sort((x, y) => x - y);
        o.textContent = `Vrai effet : 1. Estimation médiane : ${fr((E[N / 2 - 1] + E[N / 2]) / 2, 2)}. Intervalles à 95\u00a0% qui contiennent 1 : habituel ${fr(100 * wa / N, 1)}\u00a0%, Anderson et Rubin ${fr(100 * ar / N, 1)}\u00a0%. ` + (f === 1 ? "L'instrument est inutile : les estimations se placent autour de la réponse des moindres carrés." : f < 10 ? "L'instrument est faible." : "L'instrument est assez fort pour que le biais soit petit.") + (hors ? ` ${hors} estimation${hors > 1 ? "s" : ""} sur 5\u00a0000 hors du cadre.` : "");
      }
      trace();
    },

    /* robuste : intervalle d'Anderson et Rubin à partir des chiffres publiés, un seul instrument ; C se déduit de (4.8) */
    robuste(fig) {
      const W = 560, H = 330, g = 44, b = 52, h0 = 34, c = 3.841458820694124, cp = "coupe-robuste", svg = cadre(fig, W, H, "Statistique d'Anderson et Rubin selon la valeur testée ; les valeurs sous la limite de 3,84 sont acceptées");
      const cl = el("clipPath", { id: cp }, svg); el("rect", { x: g, y: h0, width: W - g - 14, height: H - b - h0 }, cl); const G = el("g", {}, svg), Z = el("g", { "clip-path": `url(#${cp})` }, svg), cb = el("path", { class: "droite" }, Z), d = commandes(fig), v = {}, py = y => H - b - Math.min(y, 12) / 10 * (H - b - h0);
      txt(svg, g + 4, 20, "statistique AR(b)"); txt(svg, W - 14, H - 7, "valeur testée b", { "text-anchor": "end" });
      [["e", "Estimation", "0,1315"], ["s", "Son écart-type", "0,0541"], ["p", "Effet de z sur x", "0,3199"], ["sp", "Écart-type de cet effet", "0,0851"], ["sr", "Écart-type de l'effet de z sur y", "0,0175"]].forEach(([k, n, x]) => { v[k] = champ(d, n, x, t => { v[k] = t; trace(); }); }); const o = sortie(d);
      const sg = t => fr(t, Math.min(5, Math.max(0, 3 - Math.ceil(Math.log10(Math.abs(t) || 1)))));
      function trace() {
        G.replaceChildren(); cb.setAttribute("d", ""); const { e, s, p, sp, sr } = v;
        if (![e, s, p, sp, sr].every(isFinite) || p === 0 || s <= 0 || sp <= 0 || sr <= 0 || e === 0) { o.textContent = "Entrez cinq nombres. Les écarts-types doivent être positifs, l'estimation et l'effet sur x différents de zéro."; return; }
        const r = e * p, Vr = sr * sr, Vp = sp * sp, C = (Vr + e * e * Vp - p * p * s * s) / (2 * e);
        if (C * C > Vr * Vp) { o.textContent = "Ces cinq nombres ne vont pas ensemble. Vérifiez qu'ils viennent de la même étude, avec un seul instrument, et qu'ils ne sont pas trop arrondis."; return; }
        const F = p * p / Vp, a2 = p * p - c * Vp, a1 = r * p - c * C, a0 = r * r - c * Vr, D = a1 * a1 - a2 * a0, w = [e - 1.96 * s, e + 1.96 * s], R = D >= 0 ? [(a1 - Math.sqrt(D)) / a2, (a1 + Math.sqrt(D)) / a2].sort((x, y) => x - y) : [], AR = t => (r - t * p) ** 2 / (Vr - 2 * t * C + t * t * Vp);
        let lo = Math.min(0, w[0], ...R), hi = Math.max(0, w[1], ...R); const mg = (hi - lo) * 0.15; lo -= mg; hi += mg; const px = t => g + (t - lo) / (hi - lo) * (W - g - 14);
        [0, 5, 10].forEach(y => { el("line", { x1: g, x2: W - 14, y1: py(y), y2: py(y), class: y ? "grille" : "axe" }, G); txt(G, g - 6, py(y) + 4, fr(y, 0), { "text-anchor": "end" }); });
        const pas = 10 ** Math.floor(Math.log10(hi - lo)), q = (hi - lo) / pas < 2 ? pas / 2 : (hi - lo) / pas < 5 ? pas : 2 * pas, dc = Math.max(0, -Math.floor(Math.log10(q))); for (let t = Math.ceil(lo / q) * q; t <= hi; t += q) { const X = px(t); el("line", { x1: X, x2: X, y1: h0, y2: H - b, class: "grille" }, G); if (X > g + 14 && X < W - 34) txt(G, X, H - b + 18, fr(Math.abs(t) < q / 1e6 ? 0 : t, dc), { "text-anchor": "middle" }); }
        el("line", { x1: g, x2: W - 14, y1: py(c), y2: py(c), class: "vrai" }, G); const bande = (x, y) => el("line", { x1: px(x), x2: px(y), y1: py(0), y2: py(0), class: "accepte" }, G); if (a2 > 0) bande(R[0], R[1]); else if (D < 0) bande(lo, hi); else { bande(lo, R[0]); bande(R[1], hi); }
        let t = ""; for (let k = 0; k <= 400; k++) { const x = lo + (hi - lo) * k / 400; t += (k ? "L" : "M") + px(x).toFixed(1) + " " + py(AR(x)).toFixed(1); } cb.setAttribute("d", t);
        o.textContent = `F de la première étape : ${fr(F, 1)}. Intervalle habituel : de ${sg(w[0])} à ${sg(w[1])}. Ensemble d'Anderson et Rubin : ` + (a2 > 0 ? `de ${sg(R[0])} à ${sg(R[1])}. ` : D < 0 ? "toutes les valeurs. Les données ne disent rien de la taille de l'effet. " : `tout ce qui est plus petit que ${sg(R[0])}, ou plus grand que ${sg(R[1])}. La taille de l'effet n'est pas bornée. `) + (AR(0) > c ? "Zéro est exclu." : "Zéro n'est pas exclu.");
      }
      trace();
    },

    /* étapes : on fait glisser chaque point de x vers x chapeau ; la droite passe des moindres carrés aux doubles moindres carrés */
    etapes(fig) {
      const W = 560, H = 390, g = 40, b = 48, h0 = 34, A = 4, px = v => g + (v + A) / (2 * A) * (W - g - 14), py = v => H - b - (v + 5) / 10 * (H - b - h0), svg = cadre(fig, W, H, "Nuage de points ; chaque point glisse de sa vraie valeur x vers la valeur expliquée par les instruments, et la droite estimée tourne");
      for (let k = -A; k <= A; k += 2) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": k === A ? "end" : "middle" }); }
      for (let k = -4; k <= 4; k += 2) { el("line", { x1: g, x2: W - 14, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, g + 6, 20, "y"); const ax = txt(svg, W - 14, H - 9, "x", { "text-anchor": "end" });
      const cp = el("clipPath", { id: "coupe-etapes" }, svg); el("rect", { x: g, y: h0, width: W - g - 14, height: H - b - h0 }, cp);
      const Z = el("g", { "clip-path": "url(#coupe-etapes)" }, svg), G = el("g", { class: "points" }, Z), vr = el("line", { class: "vrai", x1: px(-A), y1: py(-A), x2: px(A), y2: py(A) }, Z), c = el("line", { class: "droite" }, Z);
      let h = 20261224; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u());
      const n = 160, S = [[1, 1], [1, -1], [-1, 1], [-1, -1]], T = Array.from({ length: n }, (_, i) => [S[i % 4][0], S[i % 4][1], z(), z()]), C = T.map(() => el("circle", { r: 3 }, G));
      const d = commandes(fig); let t = 0, r = 0.7;
      curseur(d, "Avancement de la première étape (%)", 0, 100, 5, 0, 0, v => { t = v / 100; trace(); }); curseur(d, "Lien entre x et l'erreur", -0.9, 0.9, 0.1, 0.7, 1, v => { r = v; trace(); }); const o = sortie(d);
      function trace() {
        const s = Math.sqrt(1 - r * r), X = T.map(([a, e, m, k]) => a + 0.5 * e + r * m + s * k), Y = X.map((x, i) => x + T[i][2]), moy = v => v.reduce((p, q) => p + q, 0) / n, mx = moy(X), my = moy(Y), pj = j => T.reduce((p, q, i) => p + q[j] * X[i], 0) / n, p1 = pj(0), p2 = pj(1);
        const Q = T.map(([a, e], i) => { const f = mx + p1 * a + p2 * e; return X[i] + t * (f - X[i]); }), mq = moy(Q); let qq = 0, qy = 0;
        Q.forEach((q, i) => { qq += (q - mq) ** 2; qy += (q - mq) * (Y[i] - my); C[i].setAttribute("cx", px(q).toFixed(1)); C[i].setAttribute("cy", py(Y[i]).toFixed(1)); });
        const m = qy / qq, f = x => my + m * (x - mq); Object.entries({ x1: px(-A), y1: py(f(-A)), x2: px(A), y2: py(f(A)) }).forEach(([k, v]) => c.setAttribute(k, v)); ax.textContent = t === 0 ? "x" : t === 1 ? "x expliqué par les instruments" : "entre les deux";
        o.textContent = `Vraie pente : 1. Pente de la droite : ${fr(m, 2)}. ` + (t === 0 ? "Ce sont les moindres carrés ordinaires, sur la vraie variable x." : t === 1 ? "Ce sont les doubles moindres carrés : les points sont rangés en quatre colonnes, une par situation des instruments." : "Les points glissent vers la partie de x que les instruments expliquent.");
      }
      trace();
    },

    /* combiner : poids (3.4) de deux instruments non corrélés, de variance 1 ; 400 observations, erreur de variance 1 */
    combiner(fig) {
      const W = 560, H = 290, L = 150, a = -1, z = 3, px = v => L + (Math.max(a, Math.min(z, v)) - a) / (z - a) * (W - L - 16), svg = cadre(fig, W, H, "Estimations des deux instruments et de leur combinaison, avec leurs intervalles à 95 %");
      for (let k = a; k <= z; k++) { el("line", { x1: px(k), x2: px(k), y1: 14, y2: H - 52, class: "grille" }, svg); txt(svg, px(k), H - 34, fr(k, 0), { "text-anchor": k === z ? "end" : "middle" }); } txt(svg, W - 16, H - 9, "effet estimé", { "text-anchor": "end" });
      el("line", { x1: px(1), x2: px(1), y1: 14, y2: H - 52, class: "vrai" }, svg);
      const R = ["instrument 1", "instrument 2", "les deux"].map((nom, i) => { const y = 54 + i * 70; txt(svg, 0, y + 5, nom); return [el("line", { y1: y, y2: y, class: i === 2 ? "droite" : "reference" }, svg), el("circle", { cy: y, r: 7, class: i === 2 ? "cible" : "point" }, svg)]; });
      const d = commandes(fig); let p1 = 0.5, p2 = 0.25, dl = 0.15;
      curseur(d, "Force de l'instrument 1", 0.05, 1, 0.05, 0.5, 2, v => { p1 = v; trace(); }); curseur(d, "Force de l'instrument 2", 0.05, 1, 0.05, 0.25, 2, v => { p2 = v; trace(); }); curseur(d, "Défaut de l'instrument 2 (effet direct)", 0, 0.3, 0.05, 0.15, 2, v => { dl = v; trace(); }); const o = sortie(d);
      function trace() {
        const S = p1 * p1 + p2 * p2, w = p2 * p2 / S, B = [1, 1 + dl / p2, 1 + w * dl / p2], E = [p1, p2, Math.sqrt(S)].map(f => 1.96 / (20 * f));
        R.forEach(([l, c], i) => { l.setAttribute("x1", px(B[i] - E[i])); l.setAttribute("x2", px(B[i] + E[i])); c.setAttribute("cx", px(B[i])); });
        o.textContent = `Vrai effet : 1. Poids : ${fr(100 * (1 - w), 0)}\u00a0% pour l'instrument 1, ${fr(100 * w, 0)}\u00a0% pour l'instrument 2. L'instrument 1 vise 1, l'instrument 2 vise ${fr(B[1], 2)}, la combinaison vise ${fr(B[2], 2)}. Largeur de l'intervalle : ${fr(2 * E[0], 2)} avec le premier seul, ${fr(2 * E[2], 2)} avec les deux. ${dl === 0 ? "Les deux sont bons : combiner ne fait que gagner en précision." : B[2] - E[2] > 1 ? "Le mauvais instrument fausse la combinaison : l'intervalle est étroit, et il rate la vraie valeur." : "Le défaut du second contamine un peu la combinaison."}`;
      }
      trace();
    },

    /* instrument : 400 échantillons simulés, y = x + d z + u, x = pi z + r u + sqrt(1 - r²) e ; limites (1.2) et (2.8) */
    instrument(fig) {
      const W = 560, H = 380, b = 52, R = 400, N = 200, A = -1, L = 4, K = 40, px = v => 14 + (v - A) / L * (W - 28), h1 = 158, svg = cadre(fig, W, H, "Répartition de 400 estimations : en haut les moindres carrés, en bas l'instrument ; un trait marque la vraie valeur");
      const base = [h1, H - b], G = base.map((y, i) => { el("line", { x1: 14, x2: W - 14, y1: y, y2: y, class: "axe" }, svg); return Array.from({ length: K }, (_, k) => el("rect", { x: px(A + k * L / K) + 0.5, width: (W - 28) / K - 1, class: i ? "barres" : "barres b1" }, svg)); });
      for (let k = A; k <= A + L; k++) txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": "middle" }); txt(svg, 14, 22, "moindres carrés"); txt(svg, 14, h1 + 28, "instrument"); txt(svg, W - 14, H - 9, "estimation", { "text-anchor": "end" }); el("line", { x1: px(1), x2: px(1), y1: 8, y2: H - b, class: "vrai" }, svg);
      let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, T = new Float64Array(3 * R * N).map(() => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u()));
      const d = commandes(fig); let pi = 0.5, r = 0.6, dl = 0;
      curseur(d, "Force de l'instrument", 0, 1, 0.05, 0.5, 2, v => { pi = v; trace(); });
      curseur(d, "Lien entre x et l'erreur", -0.9, 0.9, 0.1, 0.6, 1, v => { r = v; trace(); });
      curseur(d, "Effet direct de l'instrument", -0.4, 0.4, 0.05, 0, 2, v => { dl = v; trace(); });
      const o = sortie(d), med = v => { v.sort((x, y) => x - y); return (v[R / 2 - 1] + v[R / 2]) / 2; };
      function trace() {
        const E = [[], []], s = Math.sqrt(1 - r * r);
        for (let i = 0; i < R; i++) {
          let mz = 0, mx = 0, my = 0, zx = 0, zy = 0, xx = 0, xy = 0;
          for (let j = 0; j < N; j++) { const k = 3 * (i * N + j), z = T[k], e = T[k + 1], x = pi * z + r * e + s * T[k + 2], y = x + dl * z + e; mz += z; mx += x; my += y; zx += z * x; zy += z * y; xx += x * x; xy += x * y; }
          E[0].push((xy - mx * my / N) / (xx - mx * mx / N)); E[1].push((zy - mz * my / N) / (zx - mz * mx / N));
        }
        const C = E.map(v => { const c = new Array(K).fill(0); v.forEach(t => { const k = Math.floor((t - A) / L * K); if (k >= 0 && k < K) c[k]++; }); return c; });
        C.forEach((c, i) => { const M = Math.max(...c, 1), t = i ? 126 : 118; c.forEach((v, k) => { G[i][k].setAttribute("height", (v / M * t).toFixed(1)); G[i][k].setAttribute("y", (base[i] - v / M * t).toFixed(1)); }); });
        const hors = R - C[1].reduce((x, y) => x + y, 0), m = E.map(med);
        o.textContent = `La vraie valeur est 1. Estimation médiane : moindres carrés ${fr(m[0], 2)}, instrument ${fr(m[1], 2)}. ` + (pi === 0 ? "L'instrument ne fait pas bouger x : son résultat n'a aucun sens." : dl === 0 ? "L'instrument vise juste dans un grand échantillon." : `Dans un grand échantillon, l'instrument donnerait ${fr(1 + dl / pi, 2)}.`) + (hors ? ` ${hors} estimation${hors > 1 ? "s sont" : " est"} hors du cadre.` : "");
      }
      trace();
    },

    /* exclusion : que devient l'effet si l'instrument agit aussi directement sur y ? (2.8) */
    exclusion(fig) {
      const W = 560, H = 330, g = 62, b = 52, h0 = 34, svg = cadre(fig, W, H, "Effet corrigé selon l'effet direct supposé de l'instrument");
      const G = el("g", {}, svg), c = el("line", { class: "droite" }, svg), pt = el("circle", { r: 6, class: "cible" }, svg), d = commandes(fig), v = {};
      txt(svg, g + 4, 20, "effet corrigé"); txt(svg, W - 14, H - 7, "effet direct supposé, en % de l'effet de z sur y", { "text-anchor": "end" });
      v.r = champ(d, "Effet de z sur y", "-0,091", t => { v.r = t; trace(); }); v.p = champ(d, "Effet de z sur x", "0,107", t => { v.p = t; trace(); }); let q = 20;
      curseur(d, "Effet direct supposé (%)", -50, 150, 5, 20, 0, t => { q = t; trace(); });
      const o = sortie(d), px = t => g + (t + 50) / 200 * (W - g - 16);
      function trace() {
        G.replaceChildren(); if (!isFinite(v.r) || !isFinite(v.p) || v.p === 0 || v.r === 0) { c.setAttribute("display", "none"); pt.setAttribute("display", "none"); o.textContent = "Entrez deux nombres différents de zéro : les deux pentes de l'instrument."; return; }
        c.removeAttribute("display"); pt.removeAttribute("display");
        const iv = v.r / v.p, f = t => iv * (1 - t / 100), a = Math.min(f(-50), f(150)), z = Math.max(f(-50), f(150)), py = y => H - b - (y - a) / (z - a) * (H - b - h0), sg = t => fr(t, Math.min(6, Math.max(0, 3 - Math.ceil(Math.log10(Math.abs(t) || 1)))));
        for (let k = -50; k <= 150; k += 50) { el("line", { x1: px(k), x2: px(k), y1: h0, y2: H - b, class: "grille" }, G); txt(G, px(k), H - b + 18, fr(k, 0), { "text-anchor": k === 150 ? "end" : "middle" }); }
        [0, iv].forEach(y => { el("line", { x1: g, x2: W - 16, y1: py(y), y2: py(y), class: y ? "grille" : "axe" }, G); txt(G, g - 6, py(y) + 4, y ? sg(y) : "0", { "text-anchor": "end" }); });
        Object.entries({ x1: px(-50), y1: py(f(-50)), x2: px(150), y2: py(f(150)) }).forEach(([k, t]) => c.setAttribute(k, t)); pt.setAttribute("cx", px(q)); pt.setAttribute("cy", py(f(q)));
        o.textContent = `Si l'exclusion tient, l'effet est ${sg(iv)}. Si ${fr(q, 0)}\u00a0% de l'effet de z sur y ne passe pas par x, soit ${sg(v.r * q / 100)}, l'effet corrigé est ${sg(f(q))}. Il faudrait 100\u00a0%, soit ${sg(v.r)}, pour l'annuler. Est-ce plausible ?`;
      }
      trace();
    },

    /* sens de l'erreur selon la source d'endogénéité, formules (1.2) à (1.8) */
    sens(fig) {
      const d = commandes(fig), M = "La pente estimée est trop grande.", m = "La pente estimée est trop petite.", algebre = " « Petite » et « grande » tiennent compte du signe : -3 est plus petit que -1.".replaceAll("-", "\u2212");
      const S = {
        omise: ["Une variable est oubliée", "Effet de la variable oubliée sur y", ["positif", "négatif"], "Lien entre la variable oubliée et x", ["positif", "négatif"], (p, q) => (p === q ? M : m) + algebre, "Ajoutez la variable si vous l'avez. Sinon, mesurez la force qu'elle devrait avoir (chapitre 6 du volume Diagnostics), ou cherchez un instrument."],
        mesure: ["x est mal mesurée, au hasard", "Signe du vrai effet de x", ["positif", "négatif"], "", [], p => (p ? m : M) + " L'effet est tiré vers zéro." , "Cherchez une deuxième mesure indépendante (chapitre 6 du volume Diagnostics)."],
        retour: ["y agit aussi sur x", "Effet de y sur x", ["positif", "négatif"], "", [], p => (p ? M : m) + algebre, "Écrivez les deux équations. Cherchez ce qui fait bouger x sans agir directement sur y."],
        choix: ["Les gens choisissent ou sont choisis", "Sans le programme, les participants auraient eu un résultat", ["plus élevé que les autres", "plus faible que les autres"], "", [], p => (p ? "Le programme paraît meilleur qu'il n'est." : "Le programme paraît moins bon qu'il n'est. Il peut même sembler nuisible."), "Cherchez un tirage au sort, une règle ou une date qui décide à la place des gens. Faites un placebo sur le résultat d'avant."],
        passe: ["Le modèle contient le passé de y", "Mémoire de l'erreur", ["positive", "négative"], "", [], p => (p ? "La mémoire de y est surestimée." : "La mémoire de y est sous-estimée."), "Testez l'autocorrélation des résidus et ajoutez des retards (chapitre 3 du volume Diagnostics)."]
      };
      const liste = (nom, choix, f) => { const l = document.createElement("label"), s = document.createElement("span"), e = document.createElement("select"); l.className = "champ"; s.textContent = nom; l.append(s, e); d.appendChild(l); const met = (n, c) => { s.textContent = n; e.replaceChildren(...c.map(([v, t]) => new Option(t, v))); l.hidden = !c.length; }; met(nom, choix); e.addEventListener("change", f); return [e, met]; };
      const [A, ] = liste("D'où vient le problème ?", Object.entries(S).map(([k, v]) => [k, v[0]]), () => prepare()), [B, metB] = liste("", [], () => trace()), [E, metE] = liste("", [], () => trace()), o = sortie(d);
      const oui = c => c.map((t, i) => [i ? "0" : "1", t]);
      function prepare() { const s = S[A.value]; metB(s[1], oui(s[2])); metE(s[3], oui(s[4])); trace(); }
      function trace() { const s = S[A.value]; o.textContent = `${s[5](B.value === "1", E.value === "1")} Que faire ? ${s[6]}`; }
      prepare();
    },

    /* recherche : loi exacte du plus grand |t| parmi m tests indépendants sans aucun effet */
    recherche(fig) {
      const W = 560, H = 280, b = 40, A = 5, px = v => 14 + v / A * (W - 28), svg = cadre(fig, W, H, "Densité du plus grand t en valeur absolue quand on essaie plusieurs variables inutiles ; la partie au-delà du seuil habituel est colorée");
      for (let k = 0; k <= A; k++) txt(svg, px(k), H - b + 18, fr(k, 0), { "text-anchor": "middle" }); txt(svg, W - 14, H - 4, "plus grand |t| trouvé", { "text-anchor": "end" });
      const r = el("path", { class: "rejet" }, svg), c = el("path", { class: "courbe" }, svg); el("line", { x1: 0, x2: W, y1: H - b, y2: H - b, class: "axe" }, svg); const s = el("line", { y1: 14, y2: H - b, class: "vrai" }, svg);
      const d = commandes(fig); let m = 20, n = 90;
      curseur(d, "Variables essayées", 1, 100, 1, 20, 0, v => { m = v; trace(); }); curseur(d, "Nombre d'observations", 10, 300, 5, 90, 0, v => { n = v; trace(); });
      const o = sortie(d);
      function trace() {
        const nu = n - 2, t0 = Math.sqrt(critique(0.05, 1, nu)), tb = Math.sqrt(critique(0.05 / m, 1, nu)), F = t => Math.pow(1 - queue(t * t, 1, nu), m), T = Array.from({ length: 101 }, (_, i) => i * A / 100), C = T.map(F), f = T.map((_, i) => i ? (C[i] - C[i - 1]) : 0).map((v, i, a) => (v + (a[i + 1] || 0)) / 2), M = Math.max(...f), py = v => H - b - v / M * (H - b - 16);
        f[0] = m === 1 ? f[1] : f[0]; c.setAttribute("d", chemin(T.map((t, i) => [px(t), py(f[i])])));
        const i0 = T.findIndex(t => t >= t0), y0 = f[i0 - 1] + (f[i0] - f[i0 - 1]) * (t0 - T[i0 - 1]) / (T[i0] - T[i0 - 1]);
        r.setAttribute("d", chemin([[px(t0), py(0)], [px(t0), py(y0)]].concat(T.slice(i0).map((t, i) => [px(t), py(f[i0 + i])]), [[px(A), py(0)]])) + "Z"); s.setAttribute("x1", px(t0)); s.setAttribute("x2", px(t0));
        o.textContent = `Aucune variable n'a d'effet. Pourtant, ${m > 1 ? `la meilleure des ${m}` : "la variable essayée"} paraît significative à 5\u00a0% (|t| > ${fr(t0, 2)}) avec une probabilité de ${fr(100 * (1 - F(t0)), 0)}\u00a0%. En moyenne, ${fr(0.05 * m, 1)} variable${0.05 * m >= 2 ? "s paraissent significatives" : " paraît significative"}. Le seuil de Bonferroni serait ${fr(tb, 2)}.`;
      }
      trace();
    },

    /* corrections de tests multiples sur les p-valeurs de l'utilisateur */
    multiples(fig) {
      const d = commandes(fig), l = document.createElement("label"), s = document.createElement("span"), T = document.createElement("textarea"); l.className = "zone"; s.textContent = "Vos p-valeurs : une par ligne (un nom peut la précéder)";
      T.rows = 6; T.spellcheck = false; T.value = "A 0,004\nB 0,011\nC 0,020\nD 0,038\nE 0,30"; l.append(s, T); d.appendChild(l); T.addEventListener("input", () => trace());
      let niveau = champ(d, "Niveau (%)", "5", v => { niveau = v; trace(); }); const o = sortie(d), boite = document.createElement("div"); boite.className = "tableau-diagnostic"; boite.tabIndex = 0; boite.setAttribute("role", "region"); boite.setAttribute("aria-label", "Résultats gardés par chaque méthode"); d.appendChild(boite);
      function trace() {
        const L = []; let ignorees = 0; boite.replaceChildren();
        T.value.split(/\r?\n/).forEach((ligne, i) => { if (!ligne.trim()) return; const c = ligne.trim().split(/[;\s]+/), p = lireNombre(c[c.length - 1]); if (p >= 0 && p <= 1) L.push([c.length > 1 ? c.slice(0, -1).join(" ") : "ligne " + (i + 1), p]); else ignorees++; });
        const m = L.length, a = niveau / 100, e = 1e-12; if (!m || !(a > 0 && a < 1)) { o.textContent = "Entrez au moins une p-valeur entre 0 et 1, et un niveau entre 0 et 100\u00a0%."; return; }
        L.sort((u, v) => u[1] - v[1]); let H = 0; while (H < m && L[H][1] <= a / (m - H) + e) H++; let B = 0; L.forEach((u, i) => { if (u[1] <= (i + 1) * a / m + e) B = i + 1; });
        const brut = L.filter(u => u[1] <= a + e).length, bon = L.filter(u => u[1] <= a / m + e).length, tab = document.createElement("table"), cap = document.createElement("caption"), th = document.createElement("thead"), tb = document.createElement("tbody");
        const rang = (v, tete) => { const r = document.createElement("tr"); v.forEach((u, i) => { const c = document.createElement(tete || !i ? "th" : "td"); if (tete) c.scope = "col"; else if (!i) c.scope = "row"; c.textContent = u; r.appendChild(c); }); return r; };
        cap.textContent = "Résultats gardés, de la plus petite p-valeur à la plus grande"; th.appendChild(rang(["Test", "p-valeur", "Bonferroni", "Holm", "Benjamini et Hochberg"], true)); L.slice(0, 200).forEach((u, i) => tb.appendChild(rang([u[0], fr(u[1], u[1] < 0.001 ? 5 : 3), i < bon ? "oui" : "non", i < H ? "oui" : "non", i < B ? "oui" : "non"]))); tab.append(cap, th, tb); boite.appendChild(tab);
        o.textContent = `${m} test${m > 1 ? "s" : ""}${ignorees ? `, ${ignorees} ligne${ignorees > 1 ? "s ignorées" : " ignorée"}` : ""}. Sans correction, ${brut} résultat${brut > 1 ? "s" : ""} à ${fr(niveau, niveau % 1 ? 1 : 0)}\u00a0%. Après correction : Bonferroni ${bon}, Holm ${H}, Benjamini et Hochberg ${B}.`;
      }
      trace();
    },

    /* un point que l'on déplace : levier, résidu studentisé, distance de Cook, droites avec, sans, et résistante */
    levier(fig) {
      const F = [[1, 1.9], [1.6, 1.5], [2.1, 2.4], [2.7, 2], [3.2, 2.9], [3.6, 2.4], [4.1, 3.3], [4.7, 3.1], [5.2, 3.9], [5.8, 3.6], [6.3, 4.4], [6.9, 4.1]], W = 560, H = 360, g = 40, b = 40, px = v => g + v / 15 * (W - g - 10), py = v => H - b - v / 10 * (H - b - 10);
      const svg = cadre(fig, W, H, "Douze points fixes, un point que l'on déplace, et trois droites : avec lui, sans lui, et résistante");
      for (let k = 0; k <= 14; k += 2) { el("line", { x1: px(k), x2: px(k), y1: 10, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); }
      for (let k = 0; k <= 10; k += 2) { el("line", { x1: g, x2: W - 10, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      const coupe = el("clipPath", { id: "coupe-levier" }, svg); el("rect", { x: g, y: 10, width: W - g - 10, height: H - b - 10 }, coupe);
      const Z = el("g", { "clip-path": "url(#coupe-levier)" }, svg), G = el("g", { class: "points" }, Z); F.forEach(p => el("circle", { cx: px(p[0]), cy: py(p[1]), r: 4 }, G));
      const L = ["droite", "vrai", "courbe"].map(k => el("line", { class: k }, Z)), pt = el("circle", { r: 7, class: "cible" }, Z), d = commandes(fig); let x = 13, y = 2;
      curseur(d, "Position du point rouge", 0, 14, 0.1, 13, 1, v => { x = v; trace(); });
      curseur(d, "Hauteur du point rouge", 0, 10, 0.1, 2, 1, v => { y = v; trace(); });
      const o = sortie(d), pose = (l, a, c) => Object.entries({ x1: px(0), y1: py(a), x2: px(15), y2: py(a + 15 * c) }).forEach(([k, v]) => l.setAttribute(k, v));
      function trace() {
        const D = diagnostics(F.concat([[x, y]])), i = F.length, S = diagnostics(F), t = theilSen(F.concat([[x, y]]));
        pose(L[0], D.a, D.b); pose(L[1], S.a, S.b); pose(L[2], t[0], t[1]); pt.setAttribute("cx", px(x)); pt.setAttribute("cy", py(y));
        o.textContent = `Point rouge : levier ${fr(D.h[i], 2)}, résidu ${fr(D.e[i], 2)}, résidu studentisé ${fr(D.t[i], 1)}, distance de Cook ${fr(D.c[i], 2)}. Pente avec lui : ${fr(D.b, 2)} ; sans lui : ${fr(S.b, 2)} ; médiane des pentes : ${fr(t[1], 2)}.`;
      }
      trace();
    },

    /* diagnostic des données de l'utilisateur, calculé dans la page */
    diagnostic(fig) {
      const W = 560, H = 320, g = 58, b = 40, svg = cadre(fig, W, H, "Vos données, la droite des moindres carrés et la droite résistante ; les points les plus influents sont entourés"), d = commandes(fig);
      const l = document.createElement("label"), s = document.createElement("span"), T = document.createElement("textarea"); l.className = "zone"; s.textContent = "Vos données : une observation par ligne, x puis y (un nom peut les précéder)";
      T.rows = 7; T.spellcheck = false; T.value = "A 0 1\nB 1 3\nC 2 5\nD 3 7\nE 9 9"; l.append(s, T); d.appendChild(l); T.addEventListener("input", () => trace());
      const o = sortie(d), boite = document.createElement("div"); boite.className = "tableau-diagnostic"; boite.tabIndex = 0; boite.setAttribute("role", "region"); boite.setAttribute("aria-label", "Observations les plus influentes"); d.appendChild(boite);
      function lire() {
        const P = [], noms = []; let ignorees = 0;
        T.value.split(/\r?\n/).forEach((ligne, i) => {
          if (!ligne.trim()) return;
          const c = (/[;\t]/.test(ligne) ? ligne.split(/[;\t]/) : /\s/.test(ligne.trim()) ? ligne.trim().split(/\s+/) : ligne.split(",")).map(v => v.trim()).filter(v => v !== ""), y = lireNombre(c[c.length - 1] || ""), x = lireNombre(c[c.length - 2] || "");
          if (c.length >= 2 && isFinite(x) && isFinite(y)) { P.push([x, y]); noms.push(c.length > 2 ? c.slice(0, -2).join(" ") : "ligne " + (i + 1)); } else ignorees++;
        });
        return { P, noms, ignorees };
      }
      function trace() {
        const { P, noms, ignorees } = lire(), n = P.length; svg.replaceChildren(); boite.replaceChildren();
        const D = n >= 4 && n <= 1000 ? diagnostics(P) : null;
        if (!D || !isFinite(D.b)) { o.textContent = n > 1000 ? "Cet outil accepte 1\u00a0000 observations au plus." : "Entrez au moins quatre observations, avec des valeurs de x différentes."; return; }
        const t = theilSen(P), X = P.map(p => p[0]), Y = P.map(p => p[1]), x0 = Math.min(...X), x1 = Math.max(...X), y0 = Math.min(...Y), y1 = Math.max(...Y), mx = (x1 - x0) * 0.05 || 1, my = (y1 - y0) * 0.08 || 1;
        const px = v => g + (v - x0 + mx) / (x1 - x0 + 2 * mx) * (W - g - 12), py = v => H - b - (v - y0 + my) / (y1 - y0 + 2 * my) * (H - b - 12), dec = e => Math.max(0, Math.min(6, 2 - Math.floor(Math.log10(e || 1))));
        for (let k = 0; k <= 4; k++) { const u = x0 + (x1 - x0) * k / 4, v = y0 + (y1 - y0) * k / 4; el("line", { x1: px(u), x2: px(u), y1: 12, y2: H - b, class: "grille" }, svg); el("line", { x1: g, x2: W - 12, y1: py(v), y2: py(v), class: "grille" }, svg); txt(svg, px(u), H - b + 18, fr(u, dec(x1 - x0) - 1 > 0 ? dec(x1 - x0) - 1 : 0), { "text-anchor": k ? (k === 4 ? "end" : "middle") : "start" }); txt(svg, g - 6, py(v) + 4, fr(v, dec(y1 - y0) - 1 > 0 ? dec(y1 - y0) - 1 : 0), { "text-anchor": "end" }); }
        txt(svg, W - 12, H - 6, "x", { "text-anchor": "end" }); txt(svg, g + 6, 24, "y");
        const coupe = el("clipPath", { id: "coupe-diagnostic" }, svg); el("rect", { x: g, y: 12, width: W - g - 12, height: H - b - 12 }, coupe); const Z = el("g", { "clip-path": "url(#coupe-diagnostic)" }, svg), G = el("g", { class: "points" }, Z);
        P.forEach(p => el("circle", { cx: px(p[0]).toFixed(1), cy: py(p[1]).toFixed(1), r: 3.4 }, G));
        [["droite", D.a, D.b], ["courbe", t[0], t[1]]].forEach(([k, a, c]) => el("line", { class: k, x1: px(x0 - mx), y1: py(a + c * (x0 - mx)), x2: px(x1 + mx), y2: py(a + c * (x1 + mx)) }, Z));
        const rang = P.map((_, i) => i).sort((i, j) => D.c[j] - D.c[i]).slice(0, Math.min(5, n)), q = Math.max(2, dec(Math.abs(D.b) || 1));
        rang.filter(i => D.c[i] > 4 / n).forEach(i => el("circle", { cx: px(P[i][0]), cy: py(P[i][1]), r: 8, class: "entoure" }, Z));
        const tab = document.createElement("table"), ligne = (cel, v) => { const r = document.createElement("tr"); v.forEach((u, i) => { const c = document.createElement(cel === "th" || !i ? "th" : "td"); c.scope = cel === "th" ? "col" : "row"; if (cel !== "th" && i) c.removeAttribute("scope"); c.textContent = u; r.appendChild(c); }); return r; };
        const cap = document.createElement("caption"), th = document.createElement("thead"), tb = document.createElement("tbody"); cap.textContent = "Les observations les plus influentes"; th.appendChild(ligne("th", ["Observation", "Levier", "Résidu studentisé", "Distance de Cook", "Pente sans elle"]));
        rang.forEach(i => tb.appendChild(ligne("td", [noms[i], fr(D.h[i], 3), isFinite(D.t[i]) && Math.abs(D.t[i]) < 1e6 ? fr(D.t[i], 2) : "infini", fr(D.c[i], 2), fr(D.sans[i], q)]))); tab.append(cap, th, tb); boite.appendChild(tab);
        o.textContent = `${n} observations${ignorees ? `, ${ignorees} ligne${ignorees > 1 ? "s ignorées" : " ignorée"}` : ""}. Pente des moindres carrés : ${fr(D.b, q)} ; médiane des pentes : ${fr(t[1], q)}. Points entourés : distance de Cook supérieure à 4/n, soit ${fr(4 / n, 3)}. C'est un repère pour regarder, pas une règle pour supprimer.`;
      }
      trace();
    },

    /* erreur de mesure : vraie pente 1, z de variance 1, x = z + e ; mêmes tirages pour tous les réglages */
    erreur(fig) {
      const W = 560, H = 360, g = 40, b = 40, A = 4.2, N = 2000, px = v => g + (v + A) / (2 * A) * (W - g - 10), py = v => H - b - (v + A) / (2 * A) * (H - b - 10);
      const svg = cadre(fig, W, H, "Nuage de la note en fonction de la mesure imparfaite, avec la vraie droite et la droite estimée");
      for (let k = -4; k <= 4; k += 2) { el("line", { x1: px(k), x2: px(k), y1: 10, y2: H - b, class: k ? "grille" : "axe" }, svg); el("line", { x1: g, x2: W - 10, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 10, H - 6, "variable mesurée", { "text-anchor": "end" }); txt(svg, g + 8, 26, "résultat");
      const coupe = el("clipPath", { id: "coupe-erreur" }, svg); el("rect", { x: g, y: 10, width: W - g - 10, height: H - b - 10 }, coupe);
      const Z = el("g", { "clip-path": "url(#coupe-erreur)" }, svg), G = el("g", { class: "points" }, Z); el("line", { x1: px(-A), y1: py(-A), x2: px(A), y2: py(A), class: "vrai" }, Z); const c = el("line", { class: "droite" }, Z);
      let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; }, z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u());
      const T = Array.from({ length: N }, () => [z(), z(), z(), z()]), D = T.slice(0, 200).map(() => el("circle", { r: 2.4 }, G)), d = commandes(fig); let s = 1, n = 200;
      curseur(d, "Taille de l'erreur de mesure", 0, 2, 0.05, 1, 2, v => { s = v; trace(); });
      curseur(d, "Nombre d'observations", 20, N, 20, 200, 0, v => { n = v; trace(); });
      const o = sortie(d);
      function trace() {
        const X = [], X2 = [], Y = []; for (let i = 0; i < n; i++) { const [a, e, f, w] = T[i]; X.push(a + s * e); X2.push(a + s * f); Y.push(a + 0.6 * w); }
        const m = v => v.reduce((q, t) => q + t, 0) / n, mx = m(X), m2 = m(X2), my = m(Y); let xx = 0, xy = 0, x2x = 0, x2y = 0;
        for (let i = 0; i < n; i++) { xx += (X[i] - mx) ** 2; xy += (X[i] - mx) * (Y[i] - my); x2x += (X2[i] - m2) * (X[i] - mx); x2y += (X2[i] - m2) * (Y[i] - my); }
        const p = xy / xx, f = x => my + p * (x - mx); Object.entries({ x1: px(-A), y1: py(f(-A)), x2: px(A), y2: py(f(A)) }).forEach(([k, v]) => c.setAttribute(k, v));
        D.forEach((q, i) => { if (i < n) { q.setAttribute("cx", px(X[i]).toFixed(1)); q.setAttribute("cy", py(Y[i]).toFixed(1)); q.removeAttribute("display"); } else q.setAttribute("display", "none"); });
        o.textContent = `La vraie pente est 1. Fiabilité de la mesure : ${fr(1 / (1 + s * s), 2)}. Pente estimée : ${fr(p, 2)}. Avec une deuxième mesure indépendante, la pente corrigée est ${fr(x2y / x2x, 2)}.`;
      }
      trace();
    },

    /* sensibilité à une variable omise : valeur de robustesse, et courbe des forces qui annulent la pente (Cinelli et Hazlett, 2020) */
    sensibilite(fig) {
      const W = 560, H = 340, g = 52, b = 44, px = v => g + v * (W - g - 14), py = v => H - b - v * (H - b - 14);
      const svg = cadre(fig, W, H, "Forces d'une variable omise qui annuleraient la pente ; au-dessus de la courbe, le signe change");
      for (let k = 0; k <= 4; k++) { const q = k / 4; el("line", { x1: px(q), x2: px(q), y1: 14, y2: H - b, class: k ? "grille" : "axe" }, svg); el("line", { x1: g, x2: W - 14, y1: py(q), y2: py(q), class: k ? "grille" : "axe" }, svg); txt(svg, px(q), H - b + 16, fr(25 * k, 0), { "text-anchor": "middle" }); txt(svg, g - 6, py(q) + 4, fr(25 * k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 14, H - 6, "lien avec la variable étudiée (%)", { "text-anchor": "end" }); txt(svg, W - 20, 30, "lien avec le résultat (%)", { "text-anchor": "end" });
      const a = el("path", { class: "aire" }, svg), c = el("path", { class: "droite", fill: "none" }, svg), rv = el("circle", { r: 5, class: "points" }, el("g", { class: "points" }, svg)), pt = el("circle", { r: 6, class: "cible" }, svg), d = commandes(fig), v = {};
      [["b", "Coefficient estimé", "-0,475"], ["e", "Écart-type classique", "0,0249"], ["n", "Degrés de liberté", "3986"], ["y", "Lien supposé avec le résultat (%)", "33"], ["d", "Lien supposé avec la variable (%)", "5"]].forEach(([k, nom, val]) => { v[k] = champ(d, nom, val, x => { v[k] = x; trace(); }); });
      const o = sortie(d);
      function trace() {
        if (!(isFinite(v.b) && v.e > 0 && v.n >= 1 && v.y >= 0 && v.y <= 100 && v.d >= 0 && v.d < 100)) { o.textContent = "Entrez des nombres : un écart-type positif, au moins 1 degré de liberté, et des liens entre 0 et 100 %."; return; }
        const f2 = (v.b / v.e) ** 2 / v.n, R = (Math.sqrt(f2 * f2 + 4 * f2) - f2) / 2, y = v.y / 100, x = v.d / 100, biais = v.e * Math.sqrt(v.n * y * x / (1 - x));
        const x0 = f2 / (1 + f2), P = Array.from({ length: 121 }, (_, i) => x0 + (1 - x0) * i / 120).map(q => [px(q), py(q > 0 ? Math.min(1, f2 * (1 - q) / q) : 0)]);
        c.setAttribute("d", chemin(P)); a.setAttribute("d", chemin(P.concat([[px(1), py(1)]])) + "Z"); rv.setAttribute("cx", px(R)); rv.setAttribute("cy", py(R)); pt.setAttribute("cx", px(x)); pt.setAttribute("cy", py(y));
        const reste = Math.abs(v.b) - biais, sg = v.b < 0 ? -1 : 1;
        o.textContent = `Valeur de robustesse : ${fr(100 * R, 1)}\u00a0%. Une variable omise de la force supposée déplacerait la pente de ${fr(biais, 3)} au plus. Dans le cas le plus défavorable, il resterait ${fr(sg * reste, 3)}` + (reste > 0 ? " : le signe ne change pas." : " : le signe changerait.");
      }
      trace();
    },

    /* grappes : traitement attribué à des groupes entiers, vrai effet nul ; fausses alarmes des deux tests.
       Les moyennes de groupe et la dispersion interne suffisent : on les tire directement, ce qui est exact pour des erreurs normales */
    grappes(fig) {
      const W = 560, H = 150, g = 136, M = 4000, px = v => g + v / 100 * (W - g - 58), svg = cadre(fig, W, H, "Part des fausses alarmes, test classique et test par grappes, comparée à 5 %");
      for (let k = 0; k <= 100; k += 25) { el("line", { x1: px(k), x2: px(k), y1: 12, y2: 116, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), 134, fr(k, 0) + "\u00a0%", { "text-anchor": "middle" }); }
      const B = ["classique", "par grappes"].map((nom, i) => { txt(svg, g - 8, 42 + 48 * i, nom, { "text-anchor": "end" }); return [el("rect", { x: px(0), y: 22 + 48 * i, height: 30, class: i ? "barres" : "barres b1" }, svg), txt(svg, 0, 42 + 48 * i, "")]; });
      el("line", { x1: px(5), x2: px(5), y1: 12, y2: 116, class: "vrai" }, svg);
      const d = commandes(fig); let G = 40, m = 20, r = 0.1, q = 50;
      curseur(d, "Nombre de groupes", 6, 100, 2, 40, 0, v => { G = v; trace(); });
      curseur(d, "Personnes par groupe", 2, 100, 1, 20, 0, v => { m = v; trace(); });
      curseur(d, "Ressemblance dans le groupe", 0, 0.5, 0.01, 0.1, 2, v => { r = v; trace(); });
      curseur(d, "Groupes traités (en %)", 5, 50, 5, 50, 0, v => { q = v; trace(); });
      const o = sortie(d);
      function trace() {
        let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; };
        const z = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u());
        const khi2 = k => { const a = k / 2 - 1 / 3, c = 1 / Math.sqrt(9 * a); for (;;) { const x = z(), v = (1 + c * x) ** 3; if (v > 0 && Math.log(u()) < x * x / 2 + a - a * v + a * Math.log(v)) return 2 * a * v; } };
        const T = Math.max(1, Math.round(G * q / 100)), n = G * m, S = m * T * (G - T) / G, sg = Math.sqrt(r + (1 - r) / m), k1 = critique(0.05, 1, n - 2), k2 = critique(0.05, 1, G - 1), c = G / (G - 1) * (n - 1) / (n - 2), U = new Float64Array(G); let f1 = 0, f2 = 0;
        for (let i = 0; i < M; i++) {
          let a = 0, b = 0; for (let j = 0; j < G; j++) { U[j] = sg * z(); if (j < T) a += U[j]; else b += U[j]; }
          a /= T; b /= G - T; let A = 0, C = 0; for (let j = 0; j < G; j++) { if (j < T) A += (U[j] - a) ** 2; else C += (U[j] - b) ** 2; }
          const s2 = ((1 - r) * khi2(G * (m - 1)) + m * (A + C)) / (n - 2), V = c * m * m * ((1 - T / G) ** 2 * A + (T / G) ** 2 * C) / (S * S), e = (a - b) ** 2;
          if (e > k1 * s2 / S) f1++; if (e > k2 * V) f2++;
        }
        [f1, f2].forEach((f, i) => { const v = 100 * f / M; B[i][0].setAttribute("width", px(v) - px(0)); B[i][1].setAttribute("x", px(v) + 6); B[i][1].textContent = fr(v, 0) + "\u00a0%"; });
        o.textContent = `Le programme n'a ici aucun effet. ${T} groupe${T > 1 ? "s" : ""} sur ${G} ${T > 1 ? "sont traités" : "est traité"}. Le test classique à 5\u00a0% annonce un effet dans ${fr(100 * f1 / M, 0)}\u00a0% des cas, le test par grappes dans ${fr(100 * f2 / M, 0)}\u00a0%. Les ${fr(n, 0)} personnes valent environ ${fr(n / (1 + (m - 1) * r), 0)} observations indépendantes.`;
      }
      trace();
    },

    /* effet de plan : taille équivalente d'une enquête par grappes */
    enquete(fig) {
      const W = 560, H = 270, g = 48, b = 40, X = 100, px = v => g + v / X * (W - g - 14), py = v => H - b - v / 100 * (H - b - 16);
      const svg = cadre(fig, W, H, "Part de l'échantillon qui reste utile, en pourcentage, selon le nombre de personnes interrogées par groupe");
      for (let k = 0; k <= 100; k += 25) { el("line", { x1: g, x2: W - 14, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); el("line", { x1: px(k), x2: px(k), y1: 16, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); }
      txt(svg, W - 14, H - 6, "personnes par groupe", { "text-anchor": "end" }); txt(svg, W - 20, 32, "part utile de l'échantillon (en %)", { "text-anchor": "end" });
      const c = el("path", { class: "droite", fill: "none" }, svg), pt = el("circle", { r: 6, class: "cible" }, svg), d = commandes(fig), v = {};
      [["n", "Personnes interrogées", "1000"], ["m", "Personnes par groupe", "20"], ["r", "Ressemblance dans le groupe", "0,1"]].forEach(([k, nom, val]) => { v[k] = champ(d, nom, val, x => { v[k] = x; trace(); }); });
      const o = sortie(d);
      function trace() {
        if (!(v.m >= 1 && v.n >= v.m && v.r >= 0 && v.r <= 1)) { o.textContent = "Entrez au moins une personne par groupe, un total au moins égal à la taille d'un groupe, et une ressemblance entre 0 et 1."; return; }
        const D = m => 1 + (m - 1) * v.r, e = D(v.m), G = v.n / v.m;
        c.setAttribute("d", chemin(Array.from({ length: 100 }, (_, i) => [px(i + 1), py(100 / D(i + 1))])));
        pt.setAttribute("cx", px(Math.min(X, v.m))); pt.setAttribute("cy", py(100 / e));
        o.textContent = `Avec environ ${fr(G, 0)} groupes, l'effet de plan est ${fr(e, 2)}. Les ${fr(v.n, 0)} personnes valent ${fr(v.n / e, 0)} observations indépendantes. Pour en valoir vraiment ${fr(v.n, 0)}, il faudrait interroger ${fr(Math.ceil(v.n * e - 1e-9), 0)} personnes avec des groupes de cette taille.`;
      }
      trace();
    },

    /* pondération : écart-type théorique de la pente selon la puissance supposée, rapporté aux MCO ; revenus d'Engel */
    poids(fig) {
      const X = (window.ENGEL || []).map(p => p[0] / 1000), W = 560, H = 320, g = 52, b = 40, px = v => g + v / 4 * (W - g - 12), py = v => H - b - Math.min(v, 2) / 2 * (H - b - 14);
      const svg = cadre(fig, W, H, "Écart-type de la pente pondérée, en pourcentage de celui des moindres carrés ordinaires, selon la puissance supposée");
      for (let k = 0; k <= 4; k++) { el("line", { x1: px(k), x2: px(k), y1: 14, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); }
      for (let k = 0; k <= 4; k++) { el("line", { x1: g, x2: W - 12, y1: py(k / 2), y2: py(k / 2), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k / 2) + 4, fr(50 * k, 0), { "text-anchor": "end" }); }
      el("line", { x1: g, x2: W - 12, y1: py(1), y2: py(1), class: "vrai" }, svg);
      txt(svg, W - 12, H - 6, "puissance supposée", { "text-anchor": "end" }); txt(svg, g + 8, 30, "écart-type de la pente (en %)"); txt(svg, W - 16, py(1) - 6, "moindres carrés ordinaires", { "text-anchor": "end" });
      const coupe = el("clipPath", { id: "coupe-poids" }, svg); el("rect", { x: g, y: 14, width: W - g - 12, height: H - b - 14 }, coupe);
      const c = el("path", { class: "droite", fill: "none", "clip-path": "url(#coupe-poids)" }, svg), pt = el("circle", { r: 6, class: "cible" }, svg);
      const et = (q, p) => { let sw = 0, sx = 0, S = 0, V = 0; const w = X.map(x => Math.pow(x, -p)); X.forEach((x, i) => { sw += w[i]; sx += w[i] * x; }); const m = sx / sw; X.forEach((x, i) => { S += w[i] * (x - m) ** 2; V += (w[i] * (x - m)) ** 2 * Math.pow(x, q); }); return Math.sqrt(V) / S; };
      const d = commandes(fig); let q = 2, p = 1;
      curseur(d, "Vraie puissance de la variance", 0, 4, 0.1, 2, 1, v => { q = v; trace(); });
      curseur(d, "Puissance supposée", 0, 4, 0.1, 1, 1, v => { p = v; trace(); });
      const o = sortie(d);
      function trace() {
        const m = et(q, 0), r = et(q, p) / m, s = et(q, q) / m;
        c.setAttribute("d", chemin(Array.from({ length: 81 }, (_, i) => [px(i / 20), H - b - et(q, i / 20) / m / 2 * (H - b - 14)])));
        pt.setAttribute("cx", px(p)); pt.setAttribute("cy", py(r));
        o.textContent = `Avec vos poids, l'écart-type de la pente vaut ${fr(100 * r, 0)}\u00a0% de celui des moindres carrés ordinaires. ` + (Math.abs(p - q) < 0.05 ? "C'est le minimum : la forme supposée est la bonne." : `Le minimum, ${fr(100 * s, 0)}\u00a0%, est atteint quand la puissance supposée est la vraie, ${fr(q, 1)}.`) + (r > 1.005 ? " Ici, pondérer fait pire que ne rien faire." : "");
      }
      trace();
    },

    /* mémoire : x et u autorégressifs et indépendants, vraie pente nulle ; fausses alarmes des deux écarts-types */
    memoire(fig) {
      const W = 560, H = 270, g = 34, b = 34, M = 1000, px = (t, n) => g + t / (n - 1) * (W - g - 10), py = v => 10 + (4 - v) / 8 * (H - b - 10);
      const svg = cadre(fig, W, H, "Une erreur simulée au cours du temps, autour de zéro");
      for (let k = -4; k <= 4; k += 2) { el("line", { x1: g, x2: W - 10, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      txt(svg, W - 10, H - 8, "temps", { "text-anchor": "end" }); txt(svg, g + 4, H - 8, "erreur d'un échantillon");
      const c = el("path", { class: "droite", fill: "none" }, svg), d = commandes(fig); let phi = 0.7, n = 120, L = 5;
      curseur(d, "Mémoire", 0, 0.95, 0.05, 0.7, 2, v => { phi = v; trace(); });
      curseur(d, "Nombre de dates", 40, 400, 10, 120, 0, v => { n = v; trace(); });
      curseur(d, "Retards corrigés", 0, 30, 1, 5, 0, v => { L = v; trace(); });
      const o = sortie(d);
      function trace() {
        let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; };
        const paire = () => { const r = Math.sqrt(-2 * Math.log(u())), a = 2 * Math.PI * u(); return [r * Math.cos(a), r * Math.sin(a)]; };
        const s = Math.sqrt(1 - phi * phi), k2 = critique(0.05, 1, n - 2), x = new Float64Array(n), e = new Float64Array(n), z = new Float64Array(n); let f1 = 0, f2 = 0;
        for (let r = 0; r < M; r++) {
          let [a, w] = paire(), mx = 0, me = 0;
          for (let t = 0; t < n; t++) { if (t) { const q = paire(); a = phi * a + s * q[0]; w = phi * w + s * q[1]; } x[t] = a; e[t] = w; mx += a; me += w; }
          if (!r) c.setAttribute("d", chemin(Array.from(e, (v, t) => [px(t, n), py(Math.max(-4, Math.min(4, v)))])));
          mx /= n; me /= n; let S = 0, Sxy = 0; for (let t = 0; t < n; t++) { x[t] -= mx; e[t] -= me; S += x[t] * x[t]; Sxy += x[t] * e[t]; }
          const p = Sxy / S; let scr = 0, G = 0; for (let t = 0; t < n; t++) { const v = e[t] - p * x[t]; scr += v * v; z[t] = x[t] * v; G += z[t] * z[t]; }
          for (let l = 1; l <= L; l++) { let q = 0; for (let t = l; t < n; t++) q += z[t] * z[t - l]; G += 2 * (1 - l / (L + 1)) * q; }
          if (p * p > k2 * scr / (n - 2) / S) f1++; if (p * p > k2 * G / (S * S)) f2++;
        }
        o.textContent = `Il n'y a ici aucun effet. Sur 1\u00a0000 échantillons, le test à 5\u00a0% en annonce pourtant un dans ${fr(100 * f1 / M, 0)}\u00a0% des cas avec l'écart-type classique, et dans ${fr(100 * f2 / M, 0)}\u00a0% avec Newey-West. Pour estimer une moyenne, ${n} dates valent environ ${fr(n * (1 - phi) / (1 + phi), 0)} observations indépendantes.`;
      }
      trace();
    },

    /* hétéroscédasticité : dispersion proportionnelle à une puissance du revenu, écarts-types classique et HC3 */
    dispersion(fig) {
      const TOUS = (window.ENGEL || []).map(p => p[0] / 1000).filter(x => x < 3), W = 560, H = 340, g = 44, b = 40, px = v => g + v / 3 * (W - g - 8), py = v => H - b - v / 2 * (H - b - 10), M = 2000;
      const svg = cadre(fig, W, H, "Un échantillon simulé, revenu en abscisse et dépense en ordonnée, avec la vraie droite et la zone de dispersion");
      for (let k = 0; k <= 3; k += 0.5) { el("line", { x1: px(k), x2: px(k), y1: 10, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 1), { "text-anchor": "middle" }); }
      for (let k = 0; k <= 2; k += 0.5) { el("line", { x1: g, x2: W - 8, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 1), { "text-anchor": "end" }); }
      txt(svg, W - 8, H - 6, "revenu (milliers de francs)", { "text-anchor": "end" }); txt(svg, g + 8, 24, "dépense simulée");
      const clip = el("clipPath", { id: "coupe-dispersion" }, svg); el("rect", { x: g, y: 10, width: W - g - 8, height: H - b - 10 }, clip);
      const Z = el("g", { "clip-path": "url(#coupe-dispersion)" }, svg), A = el("path", { class: "aire" }, Z), G = el("g", { class: "points" }, Z); el("line", { x1: px(0), y1: py(0.1), x2: px(3), y2: py(1.6), class: "vrai" }, Z);
      const d = commandes(fig); let gam = 1, n = 100;
      curseur(d, "Lien entre dispersion et revenu", -1, 2, 0.1, 1, 1, v => { gam = v; trace(); });
      curseur(d, "Nombre de ménages", 20, TOUS.length, 1, 100, 0, v => { n = v; trace(); });
      const o = sortie(d);
      function trace() {
        const X = TOUS.slice(0, n), m = X.reduce((s, x) => s + x, 0) / n, c = X.map(x => x - m), S = c.reduce((s, x) => s + x * x, 0), sg = x => 0.12 * Math.pow(x / 0.9, gam);
        const vraie = Math.sqrt(c.reduce((s, x, i) => s + (x * sg(X[i])) ** 2, 0)) / S, lev = c.map(x => 1 / n + x * x / S), cr = Math.sqrt(critique(0.05, 1, n - 2));
        let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; };
        let cl = 0, ro = 0, ok1 = 0, ok2 = 0; G.replaceChildren();
        for (let r = 0; r < M; r++) {
          const U = X.map(x => sg(x) * Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())), mu = U.reduce((s, v) => s + v, 0) / n, e1 = c.reduce((s, x, i) => s + x * U[i], 0) / S;
          let scr = 0, hc = 0; U.forEach((v, i) => { const e = v - mu - e1 * c[i]; scr += e * e; hc += (c[i] * e / (1 - lev[i])) ** 2; });
          const a = Math.sqrt(scr / (n - 2) / S), w = Math.sqrt(hc) / S; cl += a; ro += w; if (Math.abs(e1) <= cr * a) ok1++; if (Math.abs(e1) <= cr * w) ok2++;
          if (!r) X.forEach((x, i) => el("circle", { cx: px(x).toFixed(1), cy: py(0.1 + 0.5 * x + U[i]).toFixed(1), r: 2.6 }, G));
        }
        const R = Array.from({ length: 57 }, (_, i) => 0.2 + i * 0.05); A.setAttribute("d", chemin(R.map(x => [px(x), py(0.1 + 0.5 * x + 2 * sg(x))]).concat(R.map(x => [px(x), py(0.1 + 0.5 * x - 2 * sg(x))]).reverse())) + "Z");
        o.textContent = `Vrai écart-type de la pente : ${fr(vraie, 3)}. En moyenne, le classique annonce ${fr(cl / M, 3)} et HC3 annonce ${fr(ro / M, 3)}. Intervalles à 95 % qui contiennent la vraie pente, sur 2\u00a0000 échantillons : ${fr(100 * ok1 / M, 0)}\u00a0% avec le classique, ${fr(100 * ok2 / M, 0)}\u00a0% avec HC3.`;
      }
      trace();
    },

    /* multicolinéarité : nuage des estimations de deux coefficients et ellipse à 95 % */
    colineaire(fig) {
      const W = 560, H = 400, g = 44, b = 40, c = 44, B1 = 2, B2 = 3, N = 300, s2 = 16, px = v => g + (v + 2) * c, py = v => H - b - (v + 1) * c;
      const svg = cadre(fig, W, H, "Estimations du premier effet en abscisse et du second effet en ordonnée, sur trois cents échantillons");
      const coupe = el("clipPath", { id: "coupe-colineaire" }, svg); el("rect", { x: g, y: 8, width: W - g - 8, height: H - b - 8 }, coupe);
      for (let k = -2; k <= 9; k++) { if (px(k) <= W - 8) { el("line", { x1: px(k), x2: px(k), y1: 8, y2: H - b, class: k ? "grille" : "axe" }, svg); txt(svg, px(k), H - b + 16, fr(k, 0), { "text-anchor": "middle" }); } }
      for (let k = -1; k <= 6; k++) { el("line", { x1: g, x2: W - 8, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, fr(k, 0), { "text-anchor": "end" }); }
      const Z = el("g", { "clip-path": "url(#coupe-colineaire)" }, svg);
      el("line", { x1: px(-2), y1: py(7), x2: px(6), y2: py(-1), class: "vrai" }, Z);
      const E = el("path", { class: "aire" }, Z), G = el("g", { class: "points" }, Z); el("circle", { cx: px(B1), cy: py(B2), r: 5, class: "cible" }, Z);
      txt(svg, W - 8, H - 6, "premier effet", { "text-anchor": "end" }); txt(svg, g + 66, 22, "second effet");
      let h = 20261223; const u = () => { h = (Math.imul(h, 1664525) + 1013904223) >>> 0; return (h + 0.5) / 4294967296; };
      const T = Array.from({ length: N }, () => { const a = Math.sqrt(-2 * Math.log(u())), t = 2 * Math.PI * u(); return [a * Math.cos(t), a * Math.sin(t)]; });
      const D = T.map(() => el("circle", { r: 2.4 }, G)), d = commandes(fig); let r = 0.5, n = 100;
      curseur(d, "Corrélation entre les deux variables", 0, 0.99, 0.01, 0.5, 2, v => { r = v; trace(); });
      curseur(d, "Nombre d'observations", 30, 1000, 10, 100, 0, v => { n = v; trace(); });
      const o = sortie(d);
      function trace() {
        const lo = Math.sqrt(s2 / ((n - 1) * (1 - r)) / 2), co = Math.sqrt(s2 / ((n - 1) * (1 + r)) / 2), pos = (a, e) => [B1 + lo * a + co * e, B2 - lo * a + co * e];
        let faux = 0; T.forEach((t, i) => { const [x, y] = pos(t[0], t[1]); if (x < 0) faux++; D[i].setAttribute("cx", px(x).toFixed(1)); D[i].setAttribute("cy", py(y).toFixed(1)); });
        E.setAttribute("d", chemin(Array.from({ length: 121 }, (_, i) => { const a = i * Math.PI / 60, q = pos(2.4477 * Math.cos(a), 2.4477 * Math.sin(a)); return [px(q[0]), py(q[1])]; })) + "Z");
        o.textContent = `VIF : ${fr(1 / (1 - r * r), 1)}. Écart-type du premier effet : ${fr(Math.sqrt(lo * lo + co * co), 2)} ; écart-type de la somme des deux effets : ${fr(2 * co, 2)}. Le premier effet est estimé négatif, donc avec le mauvais signe, dans ${faux} échantillon${faux > 1 ? "s" : ""} sur 300.`;
      }
      trace();
    },

    /* prévision de la consommation : trois formes, bande à 95 % et erreur hors échantillon */
    prevision(fig) {
      const D = window.CONSO, n = D.length, X = D.map(p => p[0]), Y = D.map(p => p[1]), W = 560, H = 370, g = 44, b = 44, x1 = 116, y0 = -10, y1 = 90;
      const px = x => g + x / x1 * (W - g - 8), py = y => H - b - (Math.max(y0, Math.min(y1, y)) - y0) / (y1 - y0) * (H - b - 10);
      const FORMES = [["Linéaire", x => [1, x / 50], v => v, v => v], ["Quadratique", x => [1, x / 50, (x / 50) ** 2], v => v, v => v], ["Logarithmes", x => [1, Math.log(x)], Math.log, Math.exp]];
      const inverse = A => { const k = A.length, M = A.map((r, i) => r.concat(r.map((_, j) => +(i === j)))); for (let i = 0; i < k; i++) { let p = i; for (let r = i + 1; r < k; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r; [M[i], M[p]] = [M[p], M[i]]; const q = M[i][i]; M[i] = M[i].map(v => v / q); M.forEach((r, j) => { if (j !== i) { const c = r[i]; M[j] = r.map((v, l) => v - c * M[i][l]); } }); } return M.map(r => r.slice(k)); };
      const M = FORMES.map(([, z, f, h]) => {
        const Z = X.map(z), T = Y.map(f), k = Z[0].length, A = Array.from({ length: k }, (_, i) => Array.from({ length: k }, (_, j) => Z.reduce((s, r) => s + r[i] * r[j], 0))), I = inverse(A);
        const c = Array.from({ length: k }, (_, i) => Z.reduce((s, r, t) => s + r[i] * T[t], 0)), B = I.map(r => r.reduce((s, v, j) => s + v * c[j], 0));
        const pre = r => r.reduce((s, v, j) => s + v * B[j], 0), lev = r => r.reduce((s, v, i) => s + v * I[i].reduce((q, w, j) => q + w * r[j], 0), 0);
        const e = Z.map((r, t) => T[t] - pre(r)), s2 = e.reduce((s, v) => s + v * v, 0) / (n - k), cr = Math.sqrt(critique(0.05, 1, n - k));
        const eq = Math.sqrt(Z.reduce((s, r, t) => s + (Y[t] - h(T[t] - e[t] / (1 - lev(r)))) ** 2, 0) / n);
        return { eq, en: x => { const r = z(x), m = pre(r), d = cr * Math.sqrt(s2 * (1 + lev(r))); return [h(m - d), h(m), h(m + d)]; } };
      });
      const svg = cadre(fig, W, H, "Nuage de 175 pays, PIB par habitant en abscisse et consommation par habitant en ordonnée, avec une courbe et sa bande de prévision");
      for (let k = 0; k <= 100; k += 20) { el("line", { x1: px(k), x2: px(k), y1: 10, y2: H - b, class: "grille" }, svg); txt(svg, px(k), H - b + 18, String(k), { "text-anchor": "middle" }); }
      for (let k = 0; k <= 80; k += 20) { el("line", { x1: g, x2: W - 8, y1: py(k), y2: py(k), class: k ? "grille" : "axe" }, svg); txt(svg, g - 6, py(k) + 4, String(k), { "text-anchor": "end" }); }
      txt(svg, W - 8, H - 6, "PIB par habitant", { "text-anchor": "end" }); txt(svg, g + 6, 24, "consommation par habitant");
      const aire = el("path", { class: "aire" }, svg), G = el("g", { class: "points" }, svg); D.forEach(p => el("circle", { cx: px(p[0]).toFixed(1), cy: py(p[1]).toFixed(1), r: 2.6 }, G));
      const c = el("path", { class: "droite", fill: "none" }, svg), seg = el("line", { class: "vrai" }, svg), pt = el("circle", { r: 5, class: "cible" }, svg);
      const d = commandes(fig); let m = 0, x = 11.7;
      const B = FORMES.map(([nom], i) => bouton(d, nom, () => { m = i; trace(); }));
      curseur(d, "PIB du pays à prévoir (milliers de dollars)", 0.5, 110, 0.1, 11.7, 1, v => { x = v; trace(); });
      const o = sortie(d), R = Array.from({ length: 116 }, (_, i) => Math.max(0.3, i));
      function trace() {
        B.forEach((q, i) => q.setAttribute("aria-pressed", i === m));
        const V = R.map(M[m].en); c.setAttribute("d", chemin(R.map((v, i) => [px(v), py(V[i][1])])));
        aire.setAttribute("d", chemin(R.map((v, i) => [px(v), py(V[i][2])]).concat(R.map((v, i) => [px(v), py(V[i][0])]).reverse())) + "Z");
        const [l, p, h] = M[m].en(x); Object.entries({ x1: px(x), x2: px(x), y1: py(l), y2: py(h) }).forEach(([k, v]) => seg.setAttribute(k, v)); pt.setAttribute("cx", px(x)); pt.setAttribute("cy", py(p));
        o.textContent = `Consommation prévue : ${fr(p, 1)} ; intervalle à 95 % : de ${fr(l, 1)} à ${fr(h, 1)}. ` + (l < 0 ? "La borne basse est négative : cette forme ne convient pas ici. " : "") + `Erreur moyenne sur les pays non vus : ${fr(M[m].eq, 2)}.`;
      }
      trace();
    },

    /* calculateur de Student : t, p-valeur bilatérale, intervalle */
    student(fig) {
      const W = 560, H = 250, b = 32, M = 6, px = t => (t + M) / (2 * M) * W;
      const svg = cadre(fig, W, H, "Densité de la loi de Student ; les deux queues au-delà de la statistique sont colorées");
      const q1 = el("path", { class: "rejet" }, svg), q2 = el("path", { class: "rejet" }, svg), c = el("path", { class: "courbe" }, svg);
      el("line", { x1: 0, x2: W, y1: H - b, y2: H - b, class: "axe" }, svg);
      for (let k = -4; k <= 4; k += 2) txt(svg, px(k), H - b + 20, String(k).replace("-", "\u2212"), { "text-anchor": "middle" });
      const rep = el("line", { y1: 20, y2: H - b, class: "vrai" }, svg);
      const d = commandes(fig), v = {};
      [["b", "Coefficient estimé", "0,423"], ["e", "Écart-type estimé", "0,175"], ["h", "Valeur testée", "0"], ["n", "Degrés de liberté", "140"], ["c", "Confiance (%)", "95"]]
        .forEach(([k, nom, val]) => { v[k] = champ(d, nom, val, x => { v[k] = x; trace(); }); });
      const o = sortie(d);
      function trace() {
        if (!(v.e > 0 && v.n >= 1 && v.c > 0 && v.c < 100 && isFinite(v.b) && isFinite(v.h))) { o.textContent = "Entrez des nombres : un écart-type positif, au moins 1 degré de liberté, une confiance entre 0 et 100."; return; }
        const t = (v.b - v.h) / v.e, p = queue(t * t, 1, v.n), k = Math.sqrt(critique(1 - v.c / 100, 1, v.n)), a = Math.min(M, Math.abs(t));
        const f = x => Math.pow(1 + x * x / v.n, -(v.n + 1) / 2), py = y => H - b - y * (H - b - 14);
        const arc = (u, w) => Array.from({ length: 81 }, (_, i) => u + (w - u) * i / 80).map(x => [px(x), py(f(x))]);
        c.setAttribute("d", chemin(arc(-M, 0).concat(arc(0, M))));
        [[q1, -M, -a], [q2, a, M]].forEach(([g, u, w]) => g.setAttribute("d", chemin([[px(u), py(0)]].concat(arc(u, w), [[px(w), py(0)]])) + "Z"));
        const m = Math.max(-M, Math.min(M, t)); rep.setAttribute("x1", px(m)); rep.setAttribute("x2", px(m));
        o.textContent = `t = ${fr(t, 3)} ; ${pv(p)} ; intervalle à ${fr(v.c, v.c % 1 ? 1 : 0)} % : de ${fr(v.b - k * v.e, 3)} à ${fr(v.b + k * v.e, 3)}. ` +
          (p <= 1 - v.c / 100 ? "La valeur testée est rejetée à ce niveau." : "La valeur testée n'est pas rejetée : ce n'est pas une preuve qu'elle soit vraie.");
      }
      trace();
    },

    /* calculateur de Fisher à partir des sommes de carrés des résidus */
    fisher(fig) {
      const W = 560, H = 230, b = 32;
      const svg = cadre(fig, W, H, "Densité de la loi de Fisher ; la queue au-delà de la statistique est colorée");
      const q = el("path", { class: "rejet" }, svg), c = el("path", { class: "courbe" }, svg), g = el("g", {}, svg);
      el("line", { x1: 0, x2: W, y1: H - b, y2: H - b, class: "axe" }, svg);
      const rep = el("line", { y1: 20, y2: H - b, class: "vrai" }, svg), d = commandes(fig), v = {};
      [["s0", "SCR du modèle contraint", "26"], ["s1", "SCR du modèle libre", "10"], ["q", "Nombre de contraintes", "1"], ["n", "Degrés de liberté n \u2212 k", "2"]]
        .forEach(([k, nom, val]) => { v[k] = champ(d, nom, val, x => { v[k] = x; trace(); }); });
      const o = sortie(d);
      function trace() {
        if (!(v.s1 > 0 && v.s0 >= v.s1 && v.q >= 1 && v.n >= 1)) { o.textContent = "La somme des carrés du modèle contraint doit être au moins égale à celle du modèle libre ; les deux derniers nombres valent au moins 1."; return; }
        const F = (v.s0 - v.s1) / v.q / (v.s1 / v.n), p = queue(F, v.q, v.n), k = critique(0.05, v.q, v.n), M = Math.min(30, Math.max(5, 1.3 * Math.min(F, 25), Math.min(k * 1.2, 25))), px = x => x / M * W;
        const dens = x => Math.pow(x, v.q / 2 - 1) * Math.pow(1 + v.q * x / v.n, -(v.q + v.n) / 2), X = Array.from({ length: 301 }, (_, i) => v.q > 2 ? M * i / 300 : Math.max(M * i / 300, M / 400));
        const mode = v.q > 2 ? (v.q - 2) / v.q * v.n / (v.n + 2) : 0.15, top = dens(Math.max(mode, 1e-3)), py = y => H - b - Math.min(1, y / top) * (H - b - 14);
        c.setAttribute("d", chemin(X.map(x => [px(x), py(dens(x))])));
        const f0 = Math.min(M, F), Z = Array.from({ length: 101 }, (_, i) => Math.max(M / 400, f0 + (M - f0) * i / 100));
        q.setAttribute("d", chemin([[px(f0), py(0)]].concat(Z.map(x => [px(x), py(dens(x))]), [[px(M), py(0)]])) + "Z");
        g.replaceChildren(); for (let i = 0; i <= 4; i++) txt(g, Math.min(W - 14, Math.max(8, px(M * i / 4))), H - b + 20, fr(M * i / 4, 1), { "text-anchor": "middle" });
        rep.setAttribute("x1", px(f0)); rep.setAttribute("x2", px(f0));
        o.textContent = `F = ${fr(F, 3)} ; ${pv(p)} ; seuil à 5 % : ${fr(k, 2)}. ` + (p <= 0.05 ? "Les contraintes sont rejetées au seuil de 5 %." : "Les contraintes ne sont pas rejetées au seuil de 5 %.");
      }
      trace();
    },

    /* cent intervalles de confiance pour une moyenne, sigma estimé */
    couverture(fig) {
      const W = 560, H = 330, N = 100, b = 28, L = 2.2, px = v => (v + L) / (2 * L) * W;
      const svg = cadre(fig, W, H, "Cent intervalles de confiance ; ceux qui manquent la vraie valeur sont en rouge");
      const G = el("g", { class: "segments" }, svg); el("line", { x1: px(0), x2: px(0), y1: 6, y2: H - b, class: "vrai" }, svg);
      txt(svg, px(0), H - 6, "vraie valeur", { "text-anchor": "middle" });
      const d = commandes(fig); let conf = 95, n = 10, g = 20261223, total = 0, bons = 0;
      const u = () => { g = (Math.imul(g, 1664525) + 1013904223) >>> 0; return (g + 0.5) / 4294967296; };
      const zero = () => { total = 0; bons = 0; };
      curseur(d, "Confiance (%)", 50, 99, 1, 95, 0, v => { conf = v; zero(); tire(); });
      curseur(d, "Observations par échantillon", 3, 60, 1, 10, 0, v => { n = v; zero(); tire(); });
      bouton(d, "Tirer cent autres échantillons", () => tire());
      const o = sortie(d);
      function tire() {
        const k = Math.sqrt(critique(1 - conf / 100, 1, n - 1)); let ok = 0; G.replaceChildren();
        for (let i = 0; i < N; i++) {
          const x = Array.from({ length: n }, () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())), m = x.reduce((s, t) => s + t, 0) / n;
          const h = k * Math.sqrt(x.reduce((s, t) => s + (t - m) ** 2, 0) / (n - 1) / n), dedans = Math.abs(m) <= h; if (dedans) ok++;
          const y = 8 + i * (H - b - 12) / N; el("line", { x1: Math.max(0, px(m - h)).toFixed(1), x2: Math.min(W, px(m + h)).toFixed(1), y1: y.toFixed(1), y2: y.toFixed(1), class: dedans ? "dedans" : "dehors" }, G);
        }
        total += N; bons += ok;
        o.textContent = `${ok} intervalles sur 100 contiennent la vraie valeur. Depuis le début : ${fr(100 * bons / total, 1)} % sur ${total.toLocaleString("fr-FR")}, pour ${conf} % attendus.`;
      }
      tire();
    }
  };
  document.querySelectorAll("figure.demo").forEach(f => { if (DEMOS[f.dataset.demo]) { try { DEMOS[f.dataset.demo](f); f.classList.add("prete"); } catch (x) { console.error(x); } } });
})();
