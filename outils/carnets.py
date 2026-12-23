"""Produit les carnets Colab d'un chapitre depuis ses scripts et son fichier carnets/NN-*.md.

Le texte (problème, équations, calcul à la main) précède toujours le code. Le script n'est pas recopié
à la main : il est lu dans code/, et seul le chemin des données est remplacé par leur adresse publique.
"""
import json, pathlib, re

racine = pathlib.Path(__file__).resolve().parent.parent
BRUT = "https://raw.githubusercontent.com/kebhic/econometrics/main/manuels/"
NOYAUX = {"R": ("ir", "R", "R"), "py": ("python3", "Python 3", "python"), "jl": ("julia", "Julia", "julia")}
NOM = {"R": "R", "py": "Python", "jl": "Julia"}


def cellule(genre, texte, k):
    c = {"cell_type": genre, "id": f"c{k}", "metadata": {}, "source": texte.strip().splitlines(keepends=True)}
    return c | ({"execution_count": None, "outputs": []} if genre == "code" else {})


def main():
    for md in sorted(racine.glob("manuels/*/carnets/[0-9][0-9]-*.md")):
        vol = md.parent.parent
        texte = md.read_text(encoding="utf-8")
        script = re.search(r"<!-- script: (\w+) -->", texte)[1]
        avant, apres = re.sub(r"<!-- script: \w+ -->\n", "", texte).split("<!-- code -->")
        for ext, (noyau, affiche, langue) in NOYAUX.items():
            f = vol / "code" / f"{script}.{ext}"
            if not f.exists():
                continue
            code = f.read_text(encoding="utf-8")
            url = BRUT + vol.name + "/donnees/"
            if ext == "jl":   # readdlm lit un fichier local : on télécharge d'abord
                code = "using Downloads\n" + re.sub(r'"\.\./donnees/([\w.-]+)"', rf'Downloads.download("{url}\1")', code)
            else:
                code = code.replace("../donnees/", url)
            cells = [cellule("markdown", avant.replace("{langage}", NOM[ext]), 1), cellule("code", code, 2), cellule("markdown", apres, 3)]
            nb = {"cells": cells, "metadata": {"kernelspec": {"name": noyau, "display_name": affiche, "language": langue},
                  "language_info": {"name": langue}}, "nbformat": 4, "nbformat_minor": 5}
            s = md.with_name(f"{md.stem}-{langue.lower()}.ipynb")
            s.write_text(json.dumps(nb, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline="\n")
            print("  carnet", s.relative_to(racine))


if __name__ == "__main__":
    main()
