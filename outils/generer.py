"""Produit, depuis les registres, les pages de bibliothèques, le catalogue, les tables et deux figures.

Ne modifiez pas les fichiers générés (_gen_*.qmd, bibliotheques/, catalogue.qmd, gouvernance/suivi.qmd) :
modifiez le registre, puis relancez ce script.
"""
import collections, html, json, math, pathlib, tomllib, unicodedata

racine = pathlib.Path(__file__).resolve().parent.parent
NOTE = "<!-- Fichier généré par outils/generer.py : ne pas modifier à la main. -->\n"
NIVEAUX = ["L1", "L2", "L3", "M1", "M2", "D", "R"]
NOM_NIV = {"L1": "Licence 1", "L2": "Licence 2", "L3": "Licence 3", "M1": "Master 1", "M2": "Master 2", "D": "Doctorat", "R": "Recherche"}


def lire(nom):
    with open(racine / "registre" / f"{nom}.toml", "rb") as f:
        return tomllib.load(f)


def ecrire(chemin, texte):
    p = racine / chemin
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(texte.rstrip() + "\n", encoding="utf-8", newline="\n")


B, V, M, R, H = (lire(n) for n in ("bibliotheques", "volumes", "modules", "ressources", "heritage"))
DOCS = H["document"]
mods = collections.defaultdict(list)
for c, m in M.items():
    mods[m["volume"]].append(c)
vols = {b: [i for i in V if i[0] == b] for b in B}
herit = collections.defaultdict(list)
for d in DOCS:
    for v in d["volumes"]:
        herit[v].append(d)
nch = lambda i: len(V[i]["chapitres"])
niv = lambda v: v["niveaux"][0] if len(v["niveaux"]) == 1 else f"{v['niveaux'][0]} à {v['niveaux'][-1]}"
milliers = lambda n: f"{n:,}".replace(",", " ")
signe = lambda c: c + (" (+)" if M[c]["origine"] == "ajout" else "")


def tableau(tetes, lignes, largeurs, legende):
    s = "| " + " | ".join(tetes) + " |\n|" + "|".join(":--" for _ in tetes) + "|\n"
    s += "\n".join("| " + " | ".join(str(c) for c in l) + " |" for l in lignes)
    return f"{s}\n\n: {legende} {{tbl-colwidths=\"{json.dumps(largeurs)}\"}}\n"


# ---------------------------------------------------------------- tables du dossier
INV = [("m1-eqs_r", 1333, 364, 0), ("l3-ea_econometrie", 355, 102, 0), ("l3-ea_add", 2337, 88, 2113),
       ("m2-eqs_py", 6242, 116, 5822), ("m2-eqs_bigdata", 3426, 115, 3074), ("m2-ea_blockchain", 3967, 141, 3375),
       ("m2-fci", 11802, 136, 11213), ("m2-fci_animations", 6804, 0, 6637)]
tot = [sum(l[k] for l in INV) for k in (1, 2, 3)]
ecrire("gouvernance/_gen_inventaire.qmd", tableau(
    ["Dépôt", "Fichiers", "PDF", "Vidéos MP4", "Sources `.qmd`"],
    [(f"`{a}`", milliers(b), c, milliers(d), 0) for a, b, c, d in INV] +
    [("**Total**", f"**{milliers(tot[0])}**", f"**{milliers(tot[1])}**", f"**{milliers(tot[2])}**", "**0**")],
    [32, 17, 14, 19, 18], "Contenu des dépôts publics existants"))

ecrire("gouvernance/_gen_bibliotheques.qmd", tableau(
    ["", "Bibliothèque", "Volumes", "Frontière"],
    [(f"**{b}**", d["nom"], len(vols[b]), d["frontiere"]) for b, d in B.items()],
    [5, 27, 11, 57], "Les treize bibliothèques et leurs frontières"))

ts = lambda i, vu=None: {p for q in V if i in V[q]["prerequis"] for p in {q} | ts(q)}
aval = {i: len(ts(i)) for i in V}
pivots = sorted(V, key=lambda i: -aval[i])[:3]
ecrire("gouvernance/_gen_pivots.qmd", "\n".join(
    f"- **{i}**, *{V[i]['titre']}* : {aval[i]} volumes sur {len(V)-1} en dépendent, directement ou non." for i in pivots))

ecrire("gouvernance/_gen_modules.qmd", "\n".join(
    f"**{d['nom']}.** " + " ; ".join(f"{i} : {', '.join(signe(c) for c in mods[i])}" for i in vols[b] if mods[i]) + ".\n"
    for b, d in B.items() if any(mods[i] for i in vols[b])) + "\n" + tableau(
    ["Module ajouté", "Intitulé", "Volume"],
    [(c, m["titre"], m["volume"]) for c, m in M.items() if m["origine"] == "ajout"],
    [18, 62, 20], "Les 35 modules ajoutés en phase 0"))

lignes = []
for n in NIVEAUX:
    entree = [i for i in V if V[i]["niveaux"][0] == n]
    suite = [i for i in V if n in V[i]["niveaux"][1:]]
    lignes.append((f"**{NOM_NIV[n]}**", ", ".join(entree) or "aucun", ", ".join(suite) or "aucun"))
ecrire("gouvernance/_gen_niveaux.qmd", tableau(["Niveau", "Volumes ouverts à ce niveau", "Volumes poursuivis"],
                                               lignes, [16, 42, 42], "Volumes par niveau d'entrée"))

ABR = {"R": "R", "Python": "Py", "Julia": "Jl"}
ecrire("gouvernance/_gen_matrice.qmd", tableau(
    ["Volume", "Titre", "Niv.", "Vague", "Ch.", "Lang.", "Prérequis", "Animations"],
    [(i, v["titre"], niv(v), v["vague"], nch(i), " ".join(ABR[l] for l in v["langages"]) or "aucun",
      ", ".join(v["prerequis"]) or "aucun", " ; ".join(v["animations"]) or "aucune") for i, v in V.items()],
    [9, 25, 9, 7, 5, 9, 17, 19], "Matrice de production. D-REG est « En préparation » ; tous les autres volumes sont « Planifiés »"))

ecrire("gouvernance/_gen_chapitres.qmd", "\n".join(
    f"### {b}. {d['nom']}\n\n" + "\n".join(
        f"**{i}. {V[i]['titre']}** ({niv(V[i])}, vague {V[i]['vague']}). " +
        " ".join(f"{k}. {c}{'.' if c[-1] not in '?.' else ''}" for k, c in enumerate(V[i]["chapitres"], 1)) + "\n"
        for i in vols[b]) for b, d in B.items()))

par_vague = {g: [i for i in V if V[i]["vague"] == g] for g in range(1, 6)}
ch = {g: sum(nch(i) for i in l) for g, l in par_vague.items()}
total = sum(ch.values())
SC = [("Une personne, 10 h par semaine", 400 / 8), ("Une personne, 15 h par semaine", 600 / 8), ("Quatre relecteurs, 10 h chacun", 1600 / 8)]
an = lambda n, r: f"{n / r:.1f} ans".replace(".", ",")
ecrire("gouvernance/_gen_charge.qmd", tableau(
    ["Vague", "Volumes", "Chapitres", "Heures de relecture"] + [s for s, _ in SC],
    [(g, len(par_vague[g]), ch[g], milliers(ch[g] * 8)) + tuple(an(ch[g], r) for _, r in SC) for g in ch] +
    [("**Total**", len(V), total, milliers(total * 8)) + tuple(f"**{an(total, r)}**" for _, r in SC)],
    [10, 11, 13, 15, 17, 17, 17], "Charge de relecture et durée selon trois scénarios"))

# ---------------------------------------------------------------- étagère (accueil)
actifs = {r["volume"] for r in R.values()}


def dos(i, prefixe):
    v = V[i]
    etat = "present" if i in actifs else ("matiere" if herit[i] else "planifie")
    lib = {"present": "commencé ici", "matiere": "planifié, matière existante", "planifie": "planifié"}[etat]
    return (f'<a class="dos {etat}" style="--ep:{nch(i)}" href="{prefixe}bibliotheques/{i[0].lower()}.html#{i.lower()}" '
            f'title="{html.escape(v["titre"])} ({niv(v)}) : {lib}"><span class="cote">{i}</span><span class="tit">{html.escape(v["titre"])}</span></a>')


rayons = "".join(
    f'<section class="rayon" style="--c:{d["couleur"]}"><h3><a href="bibliotheques/{b.lower()}.html"><b>{b}</b> {html.escape(d["nom"])}</a></h3>'
    f'<div class="livres">{"".join(dos(i, "") for i in vols[b])}</div></section>' for b, d in B.items())
n_mat = sum(1 for i in V if herit[i] and i not in actifs)
ecrire("commun/web/_etagere.qmd", NOTE + '```{=html}\n<div class="etagere">' + rayons + "</div>\n"
       f'<ul class="legende"><li><i class="dos present"></i>commencé ici : {len(actifs & set(V))}</li>'
       f'<li><i class="dos matiere"></i>planifié, avec des documents de cours à reprendre : {n_mat}</li>'
       f'<li><i class="dos planifie"></i>planifié : {len(V) - n_mat - len(actifs & set(V))}</li></ul>\n```')

# ---------------------------------------------------------------- pages de bibliothèques
lien = lambda i, d="": f"[{i}]({d}{i[0].lower()}.qmd#{i.lower()})"
for b, d in B.items():
    s = f'---\ntitle: "{b}. {d["nom"]}"\nsubtitle: "{d["objet"]}"\n---\n\n{NOTE}\n'
    s += f"**Frontière.** {d['frontiere']}\n\n"
    for i in vols[b]:
        v = V[i]
        s += f"## {i} : {v['titre']} {{#{i.lower()}}}\n\n::: {{.fiche}}\n"
        s += f"[{v['statut']}]{{.statut .s-{'actif' if i in actifs else 'plan'}}} {niv(v)}, vague {v['vague']}"
        s += (", " + ", ".join(v["langages"]) if v["langages"] else "") + "\n:::\n\n"
        if v["prerequis"]:
            s += "**Prérequis :** " + ", ".join(lien(p) for p in v["prerequis"]) + ".\n\n"
        aval_d = [q for q in V if i in V[q]["prerequis"]]
        if aval_d:
            s += "**Ouvre sur :** " + ", ".join(lien(q) for q in aval_d) + ".\n\n"
        s += "\n".join(f"{k}. {c}" for k, c in enumerate(v["chapitres"], 1)) + "\n\n"
        if v["animations"]:
            s += "**Animations prévues :** " + " ; ".join(v["animations"]) + ".\n\n"
        res = [(j, r) for j, r in R.items() if r["volume"] == i]
        if res:
            s += "**Disponible :**\n\n" + "\n".join(
                f"- {r['titre']} : " + ", ".join(f"[{t}]({u if u.startswith('http') else '../' + u})" for t, u in r["liens"].items()) for _, r in res) + "\n\n"
        if herit[i]:
            s += "**Documents de cours déjà en ligne sur ce thème :** " + " ; ".join(f"[{h['titre']}]({h['url']})" for h in herit[i]) + ".\n\n"
        if mods[i]:
            s += "::: {.modules}\nModules : " + ", ".join(f"{signe(c)} {M[c]['titre'][0].lower() + M[c]['titre'][1:] if M[c]['titre'][1:2].islower() else M[c]['titre']}" for c in mods[i]) + ".\n:::\n\n"
    ecrire(f"bibliotheques/{b.lower()}.qmd", s)
s = f'---\ntitle: "Les treize bibliothèques"\nsubtitle: "{len(V)} volumes et {total} chapitres prévus."\n---\n\n{NOTE}\n'
s += "\n".join(f"- **[{b}. {d['nom']}]({b.lower()}.qmd)** ({len(vols[b])} volume{'s' if len(vols[b]) > 1 else ''})  \n  {d['objet']}" for b, d in B.items())
ecrire("bibliotheques/index.qmd", s)

# ---------------------------------------------------------------- catalogue filtrable
L = []
for i, r in R.items():
    L.append((i, r["titre"], r["type"], r["volume"][:1], r["niveaux"], r["statut"], r["liens"], f"v{r['version']}, {r['mise_a_jour']:%d/%m/%Y}"))
for d in DOCS:
    v0 = d["volumes"][0]
    nv = sorted({n for v in d["volumes"] for n in V[v]["niveaux"]}, key=NIVEAUX.index)
    L.append(("", d["titre"], "Document de cours", v0[0], nv, "À reprendre", {"PDF": d["url"]}, f"{milliers(d['pages'])} pages, site {d['site']}"))
for i, v in V.items():
    if i not in actifs:
        L.append((i, v["titre"], "Volume", i[0], v["niveaux"], v["statut"], {"Fiche": f"bibliotheques/{i[0].lower()}.html#{i.lower()}"}, f"{nch(i)} chapitres, vague {v['vague']}"))
opt = lambda vals: "".join(f'<option value="{html.escape(a)}">{html.escape(t)}</option>' for a, t in vals)
corps = "".join(
    f'<tr data-b="{b}" data-n="{" ".join(n)}" data-s="{html.escape(s)}"><td class="cote">{i or "&ndash;"}</td><td>{html.escape(t)}<small>{html.escape(x)}</small></td>'
    f'<td>{ty}</td><td>{" ".join(n)}</td><td>{s}</td><td>{" ".join(f"<a href={json.dumps(u)}>{html.escape(k)}</a>" for k, u in li.items())}</td></tr>'
    for i, t, ty, b, n, s, li, x in L)
ecrire("catalogue.qmd", f'''---
title: "Catalogue"
subtitle: "Tout ce qui existe et tout ce qui est prévu, avec son état réel."
toc: false
page-layout: full
---

{NOTE}
```{{=html}}
<form class="filtres" onsubmit="return false">
<label>Rechercher <input id="q" type="search" placeholder="cointégration, D-REG, Python"></label>
<label>Bibliothèque <select id="fb"><option value="">toutes</option>{opt((b, b + ". " + d["nom"]) for b, d in B.items())}</select></label>
<label>Niveau <select id="fn"><option value="">tous</option>{opt(NOM_NIV.items())}</select></label>
<label>État <select id="fs"><option value="">tous</option>{opt((x, x) for x in sorted({l[5] for l in L}))}</select></label>
<output id="nb" aria-live="polite"></output></form>
<div class="defile"><table class="catalogue"><thead><tr><th>Identifiant</th><th>Titre</th><th>Type</th><th>Niveaux</th><th>État</th><th>Accès</th></tr></thead><tbody>{corps}</tbody></table></div>
<p id="vide" hidden>Aucune ressource ne correspond. Élargissez un filtre.</p>
<script>
(function(){{const $=i=>document.getElementById(i),N=s=>s.normalize("NFD").replace(/[\\u0300-\\u036f]/g,"").toLowerCase(),
T=[...document.querySelectorAll(".catalogue tbody tr")];T.forEach(t=>t._x=N(t.textContent));
function f(){{const q=N($("q").value.trim());let n=0;T.forEach(t=>{{const ok=(!q||t._x.includes(q))&&(!$("fb").value||t.dataset.b===$("fb").value)
&&(!$("fn").value||t.dataset.n.split(" ").includes($("fn").value))&&(!$("fs").value||t.dataset.s===$("fs").value);t.hidden=!ok;n+=ok}});
$("nb").textContent=n+(n>1?" ressources":" ressource");$("vide").hidden=n>0}}
["q","fb","fn","fs"].forEach(i=>$(i).addEventListener("input",f));f()}})();
</script>
```
''')

# ---------------------------------------------------------------- glossaire
G = lire("glossaire")["terme"]
cle = lambda x: "".join(c for c in unicodedata.normalize("NFD", x.lower()) if not unicodedata.combining(c))
g = f'---\ntitle: "Glossaire français-anglais"\nsubtitle: "{len(G)} termes. Chacun renvoie au volume qui le traite."\ntoc: false\n---\n\n{NOTE}\n'
for t in sorted(G, key=lambda t: cle(t["fr"])):
    g += f"**{t['fr']}** (*{t['en']}*)\n: {t['definition']} [{t['volume']}](bibliotheques/{t['volume'][0].lower()}.qmd#{t['volume'].lower()})\n\n"
ecrire("glossaire.qmd", g)

# ---------------------------------------------------------------- suivi
oui = lambda x: "fait" if x else "**à faire**"
st = collections.Counter(v["statut"] for v in V.values())
s = f'---\ntitle: "Suivi du projet"\nsubtitle: "Page générée depuis le registre."\n---\n\n{NOTE}\n## Ce qui existe\n\n'
s += tableau(["Ressource", "Version", "Statut", "Compilation", "Calculs", "Références", "Relecture humaine"],
             [(f"{i}", r["version"], r["statut"], oui(r["controles"]["compilation"]), oui(r["controles"]["calculs"]), oui(r["controles"]["references"]),
               r["controles"]["relecture"] or "**à faire**") for i, r in R.items()], [20, 9, 16, 14, 12, 13, 16], "Ressources produites et contrôles réellement effectués")
s += f"\n## Ce qui est en cours et ce qui reste\n\n"
s += tableau(["Statut", "Volumes"], [(k, n) for k, n in st.items()], [60, 40], "Volumes par statut")
s += f"\nChapitres rédigés dans ce dépôt : **1 sur {total}**. Chapitres validés par un relecteur : **0**.\n\n"
s += "## Ce qui nécessite une vérification\n\nLes ressources en « Première version » attendent une relecture ligne à ligne par un spécialiste.\n\n"
s += (racine / "gouvernance/_etapes.md").read_text(encoding="utf-8")
ecrire("gouvernance/suivi.qmd", s)

# ---------------------------------------------------------------- figures TikZ
liens = collections.Counter((p[0], i[0]) for i, v in V.items() for p in v["prerequis"])
court = dict(A="Mathématiques", B="Probabilités et statistique", C="Théorie économique et mesure", D="Économétrie fondamentale", E="Panel", F="Séries temporelles", G="Variables qualitatives", H="Économétrie avancée", I="Apprentissage", J="Programmation", K="Histoire", L="Études appliquées", M="Recherche")
ordre = "JABCDFEGHIKLM"
t = "% Fichier généré par outils/generer.py\n\\input{preambule}\n\\begin{document}\n\\begin{tikzpicture}[font=\\small,x=.92cm,y=.62cm]\n"
for k, b in enumerate(ordre):
    t += f"\\definecolor{{c{b}}}{{HTML}}{{{B[b]['couleur'][1:]}}}"
    if k % 2 == 0:
        t += f"\\fill[encre!4] (-6.6,{-k - .5}) rectangle (12.5,{-k + .5});"
    t += f"\\node[anchor=west] at (-6.5,{-k}) {{\\textbf{{{b}}}\\hspace{{.6em}}{court[b]}}};\\node[c{b}] at ({k},1) {{\\textbf{{{b}}}}};\n"
for k, c in enumerate(ordre):
    for j, a in enumerate(ordre):
        n = liens[a, c]
        if n:
            t += f"\\fill[c{a}{'!45' if a == c else ''}] ({j},{-k}) circle ({.13 + .035 * min(n, 5):.3f}cm);\\node[white,font=\\tiny\\bfseries] at ({j},{-k}) {{{n}}};\n"
t += "\\node[anchor=south] at (6,1.6) {s'appuie sur \\ldots};\\node[anchor=west,encre!70] at (-6.5,1) {la bibliothèque \\ldots};"
ecrire("commun/figures/src/dependances.tex", t + "\n\\end{tikzpicture}\n\\end{document}")

debut, x = 2027.0, 2027.25
bornes = [("Conception", 2026.96, 2027.08, "ardoise"), ("Infrastructure", 2027.08, 2027.25, "ardoise"), ("Pilote D-REG", 2027.25, 2027.5, "cinabre")]
x = 2027.5
for g in range(1, 6):
    n = ch[g] - (nch("D-REG") if g == 1 else 0)
    bornes.append((f"Vague {g} : {n} chapitres", x, x + n / 50, "bouteille" if g < 3 else "laiton")); x += n / 50
fin = math.ceil(x)
X = lambda a: (a - 2027) * 1.42
t = "% Fichier généré par outils/generer.py\n\\input{preambule}\n\\begin{document}\n\\begin{tikzpicture}[font=\\footnotesize]\n"
for a in range(2027, fin + 1):
    t += f"\\draw[encre!15] ({X(a):.2f},.5)--({X(a):.2f},{-.62 * len(bornes):.2f}) ;\\node[encre!80] at ({X(a):.2f},.72) {{{a}}};\n"
for k, (nom, a, z, c) in enumerate(bornes):
    y = -.62 * k
    t += f"\\fill[{c}{'' if c != 'laiton' else '!65'}] ({X(a):.2f},{y:.2f}) rectangle ({X(z):.2f},{y - .36:.2f});"
    t += (f"\\node[anchor=west] at ({X(z) + .08:.2f},{y - .18:.2f}) {{{nom}}};\n" if z < fin - 2.6 else f"\\node[anchor=east] at ({X(a) - .08:.2f},{y - .18:.2f}) {{{nom}}};\n")
ecrire("commun/figures/src/calendrier.tex", t + "\\end{tikzpicture}\n\\end{document}")
print(f"{len(B)} pages de bibliothèques, catalogue de {len(L)} lignes ; fin du calendrier : {x:.2f}")
