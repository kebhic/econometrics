"""Contrôle la cohérence des registres. Code de sortie 1 à la première incohérence."""
import graphlib, pathlib, re, sys, tomllib

racine = pathlib.Path(__file__).resolve().parent.parent
NIVEAUX = ["L1", "L2", "L3", "M1", "M2", "D", "R"]
STATUTS = {"Planifié", "En préparation", "Première version", "En révision scientifique", "Validé", "Publié", "À actualiser"}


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

    print(f"{len(B)} bibliothèques, {len(V)} volumes, {sum(len(v['chapitres']) for v in V.values())} chapitres, "
          f"{len(M)} modules, {len(R)} ressources, {len(cles)} références")
    print("\n".join("  ERREUR " + e for e in err) or "  registres cohérents")
    return bool(err)


if __name__ == "__main__":
    sys.exit(main())
