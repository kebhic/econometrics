/* Reprendre la lecture. Une page de chapitre note son adresse, son titre et la section lue ; l'accueil propose d'y revenir.
   Tout reste dans le navigateur (localStorage) : rien n'est envoyé. Si le stockage est refusé, rien ne s'affiche. */
document.addEventListener("DOMContentLoaded", function () {
  "use strict";
  const CLE = "econometrics-lecture", PAGE = /^lecture\/[a-z-]+\/\d\d-[a-z0-9-]+\.html$/;
  const lire = () => { try { return JSON.parse(localStorage.getItem(CLE)); } catch (e) { return null; } };
  const ecrire = v => { try { if (v) localStorage.setItem(CLE, JSON.stringify(v)); else localStorage.removeItem(CLE); } catch (e) { /* stockage refusé */ } };
  const m = location.pathname.match(/lecture\/[a-z-]+\/\d\d-[a-z0-9-]+\.html$/), boite = document.getElementById("reprise");
  if (m && !boite) {
    const titre = (document.querySelector("h1") || {}).textContent || "", S = [...document.querySelectorAll('main section.level2[id^="sec-"]')]; let ici = null, attente = 0;
    const noter = () => {
      attente = 0; let s = null; for (const x of S) if (x.getBoundingClientRect().top < innerHeight / 2) s = x;
      if (!s || s === ici) return;                                   // rien avant la première section : ouvrir une page par erreur ne compte pas
      ici = s; const h = s.querySelector("h2"); ecrire({ page: m[0], titre: titre.trim(), id: s.id, section: h ? h.textContent.trim() : "" });
    };
    addEventListener("scroll", () => { attente = attente || setTimeout(noter, 400); }, { passive: true });
  }
  if (boite) {
    const v = lire(); if (!v || !PAGE.test(v.page) || !/^sec-[a-z0-9-]+$/.test(v.id)) return;
    const a = document.createElement("a"), b = document.createElement("button"), s = document.createElement("span"); s.textContent = "Reprendre la lecture"; a.href = v.page + "#" + v.id; a.textContent = v.titre + (v.section ? ", « " + v.section + " »" : "");
    b.type = "button"; b.textContent = "Oublier"; b.setAttribute("aria-label", "Oublier ma dernière lecture"); b.addEventListener("click", () => { ecrire(null); boite.hidden = true; }); boite.append(s, a, b); boite.hidden = false;
  }
});
