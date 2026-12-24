"""Contrôle la cohérence des registres. Code de sortie 1 à la première incohérence."""
import graphlib, pathlib, re, sys, tomllib

from executer_codes import egal, nombres

racine = pathlib.Path(__file__).resolve().parent.parent
NIVEAUX = ["L1", "L2", "L3", "M1", "M2", "D", "R"]
STATUTS = {"Planifié", "En préparation", "Première version", "En révision scientifique", "Validé", "Publié", "À actualiser"}

SECTIONS = ["probleme", "modele", "hypotheses", "methode", "main", "codes", "interpretation", "limites", "exercices", "corriges", "synthese"]

def lire(nom):
    with open(racine / "registre" / f"{nom}.toml", "rb") as f:
        return tomllib.load(f)


def main():
    err = []
    B, V, M, R, H, D = (lire(n) for n in ("bibliotheques", "volumes", "modules", "ressources", "heritage", "donnees"))
    bib = (racine / "bibliographie/references.bib").read_text(encoding="utf-8")
    entrees = re.findall(r"@\w+\{([^,]+),(.*?)\}\s*(?=@|\Z|%)", bib, re.S)
    cles = {c for c, _ in entrees}

    for i, v in V.items():
        if i[0] not in B or not re.fullmatch(r"[A-M]-[A-Z]{3}", i):
            err.append(f"{i} : identifiant invalide")
        if v["statut"] not in STATUTS:
            err.append(f"{i} : statut inconnu")
        for p in v["prerequis"]:
            if p not in V:
                err.append(f"{i} : prérequis {p} inconnu"); continue
            if V[p]["vague"] > v["vague"]:
                err.append(f"{i} (vague {v['vague']}) exige {p} (vague {V[p]['vague']})")
            if NIVEAUX.index(V[p]["niveaux"][0]) > NIVEAUX.index(v["niveaux"][0]):
                err.append(f"{i} commence avant son prérequis {p}")
    try:
        list(graphlib.TopologicalSorter({i: v["prerequis"] for i, v in V.items()}).static_order())
    except graphlib.CycleError as e:
        err.append(f"cycle de prérequis : {e.args[1]}")

    # couverture : A1..A8, B1..B20, ... de la vision, sans trou ni module orphelin
    for lettre, n in dict(A=8, B=20, C=12, D=24, E=20, F=29, G=15, H=36, I=30, J=3).items():
        for k in range(1, n + 1):
            if M.get(f"{lettre}{k}", {}).get("origine") != "vision":
                err.append(f"module {lettre}{k} de la vision absent")
    err += [f"{c} : volume {m['volume']} inconnu" for c, m in M.items() if m["volume"] not in V]

    for i, r in R.items():
        if r["statut"] not in STATUTS:
            err.append(f"{i} : statut inconnu")
        if r["statut"] in {"Validé", "Publié"} and not r["controles"]["relecture"]:
            err.append(f"{i} : « {r['statut']} » sans relecteur nommé")
        err += [f"{i} : référence {c} absente" for c in r["bibliographie"] if c not in cles]
    err += [f"héritage : volume {v} inconnu" for h in H["document"] for v in h["volumes"] if v not in V]
    for i, d in D.items():
        if not (racine / d["fichier"]).exists():
            err.append(f"donnée {i} : fichier absent")
        err += [f"donnée {i} : champ {c} vide" for c in ("source", "licence", "nature") if not d.get(c)]

    err += [f"bibliographie : {c} sans doi ni url" for c, t in entrees if "doi=" not in t and "url=" not in t]
    for f in racine.rglob("_*.qmd"):
        for c in re.findall(r"(?<![\w.])@([a-z]+\d{4}[a-z]?|github\w+|zenodo|colab)\b", f.read_text(encoding="utf-8")):
            if c not in cles:
                err.append(f"{f.name} : citation @{c} absente")

    for t in lire("glossaire")["terme"]:
        if t["volume"] not in V:
            err.append(f"glossaire : {t['fr']} renvoie à {t['volume']}")

    # plan imposé d'un chapitre : les onze sections, dans l'ordre (le calcul à la main avant le code)
    for f in racine.glob("manuels/*/chapitres/_*.qmd"):
        vus = [i for i in re.findall(rf"\{{#sec-{f.name[1:3]}-([a-z]+)", f.read_text(encoding="utf-8")) if i in SECTIONS]
        if vus != SECTIONS:
            err.append(f"{f.parent.parent.name}/{f.name} : sections {vus}, attendu {SECTIONS}")
        L = f.read_text(encoding="utf-8").split("\n")   # un en-tête fait d'un seul symbole est muet pour un lecteur d'écran
        for x, y in zip(L, L[1:]):
            if x.startswith("|") and re.fullmatch(r"\|[\s:|-]+\|", y):
                muets = [c.strip() for c in x.strip("|").split("|") if not re.sub(r"\$[^$]*\$", "", c).strip()]
                if muets:
                    err.append(f"{f.name} : en-tête de tableau sans mot {muets}")

    # les sorties enregistrées des langages concordent
    for dos in racine.glob("manuels/*/code/sorties"):
        fam = {}
        for f in dos.glob("*.txt"):
            fam.setdefault(f.name.split(".")[0], []).append(nombres(f.read_text(encoding="utf-8")))
        for nom, res in fam.items():
            for r in res[1:]:
                if r.keys() != res[0].keys() or not all(egal(r[c], res[0][c]) for c in r):
                    err.append(f"{dos.parent.parent.name}/{nom} : les sorties enregistrées divergent")

    # Les carnets lisent les données par une adresse web : open() de Python n'en est pas capable.
    for f in (pathlib.Path(__file__).resolve().parent.parent / "manuels").glob("*/code/*.py"):
        if 'open("../donnees' in f.read_text(encoding="utf-8"):
            err.append(f"{f.name} : lire les données avec NumPy, open() échoue dans le carnet en ligne")
    # Un chemin local restant (« $f.csv » en Julia, par exemple) rend le carnet inutilisable en ligne.
    for f in (pathlib.Path(__file__).resolve().parent.parent / "manuels").glob("*/carnets/*.ipynb"):
        if "../donnees" in f.read_text(encoding="utf-8"):
            err.append(f"{f.name} : un chemin local reste dans le carnet, écrire le nom du fichier en toutes lettres")
    # Dans \\cle{...}, un signe % non protégé est un commentaire LaTeX : la commande s'affiche alors en clair.
    for f in (pathlib.Path(__file__).resolve().parent.parent / "manuels").glob("*/beamer/*.qmd"):
        for l in f.read_text(encoding="utf-8").splitlines():
            if l.startswith("\\cle{") and re.search(r"(?<!\\)%", l):
                err.append(f"{f.name} : signe % dans une phrase clé, l'écrire en toutes lettres")

    import site_web
    err += site_web.controle_contrastes()
    for k, x in site_web.S.items():
        err += [f"section {k} : volume {v} inconnu" for _, l in x["themes"] for v in l if v not in V]
        err += [f"section {k} : section liée {l} inconnue" for l in x["liees"] if l not in site_web.S]
    err += [f"{i} : type {r['type']} inconnu" for i, r in R.items() if r["type"] not in site_web.T]
    couvertes = [b for x in site_web.S.values() for b in x["bibliotheques"]]
    if sorted(couvertes) != sorted(B):
        err.append("chaque bibliothèque doit appartenir à une section et une seule")

    print(f"{len(B)} bibliothèques, {len(V)} volumes, {sum(len(v['chapitres']) for v in V.values())} chapitres, "
          f"{len(M)} modules, {len(R)} ressources, {len(cles)} références")
    print("\n".join("  ERREUR " + e for e in err) or "  registres cohérents")
    return bool(err)


if __name__ == "__main__":
    sys.exit(main())
