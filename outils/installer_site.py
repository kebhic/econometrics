"""Copie le site compilé (_site/) à la racine du dépôt, pour que GitHub Pages le serve depuis main.

    python outils/installer_site.py

Un fichier source n'est jamais écrasé : en cas de conflit, le script s'arrête sans rien copier.
La liste des fichiers copiés est dans .site-publie ; elle sert à retirer les pages devenues inutiles.
"""
import filecmp, pathlib, shutil, sys

racine = pathlib.Path(__file__).resolve().parent.parent
site, liste = racine / "_site", racine / ".site-publie"


def main():
    if not (site / "index.html").exists():
        sys.exit("_site/ est vide : lancez d'abord quarto render.")
    avant = set(liste.read_text(encoding="utf-8").split("\n")) - {""} if liste.exists() else set()
    tous = {f.relative_to(site).as_posix() for f in site.rglob("*") if f.is_file()}
    identiques = {f for f in tous - avant if (racine / f).exists() and filecmp.cmp(site / f, racine / f, shallow=False)}
    conflits = sorted(f for f in tous - avant - identiques if (racine / f).exists())
    if conflits:
        sys.exit("Conflit avec des fichiers sources, rien n'est copié :\n  " + "\n  ".join(conflits))
    produits = tous - identiques
    for f in avant - produits:
        (racine / f).unlink(missing_ok=True)
    for f in produits:
        (racine / f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(site / f, racine / f)
    (racine / ".nojekyll").touch()
    liste.write_text("\n".join(sorted(produits)) + "\n", encoding="utf-8", newline="\n")
    print(f"site installé à la racine : {len(produits)} fichiers, {len(avant - produits)} retiré(s)")


if __name__ == "__main__":
    main()
