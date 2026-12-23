"""Rassemble les sources de vos manuels existants dans un dossier prêt à être versionné.

    python outils/sauvegarder_sources.py "D:/Cours" "D:/sauvegarde-sources"            montre ce qui serait copié
    python outils/sauvegarder_sources.py "D:/Cours" "D:/sauvegarde-sources" --copier   copie réellement

Rien n'est déplacé, modifié ni supprimé dans le dossier d'origine. Aucun fichier n'est envoyé sur Internet.
Versionnez ensuite le résultat dans un dépôt PRIVÉ : ces dossiers peuvent contenir des documents
de tiers, des sujets d'examen ou des données d'étudiants.
"""
import collections, os, pathlib, shutil, sys

SOURCES = {".qmd", ".rmd", ".tex", ".sty", ".cls", ".bib", ".csl", ".lua", ".yml", ".yaml", ".toml", ".r", ".py", ".jl",
           ".ipynb", ".scss", ".css", ".js", ".md", ".rproj", ".csv", ".svg"}
IGNORES = {".git", ".quarto", "_site", "_book", "_livre", "_freeze", "node_modules", "__pycache__", "renv", ".rproj.user", "site_libs", "media"}
SECRETS = {".renviron", ".env", ".rhistory", "credentials.json"}
MAX = 5_000_000


def main(origine, cible, copier):
    origine, cible = pathlib.Path(origine).resolve(), pathlib.Path(cible).resolve()
    if not origine.is_dir():
        sys.exit(f"Dossier introuvable : {origine}")
    if cible == origine or origine in cible.parents:
        sys.exit("Choisissez une destination hors du dossier d'origine.")
    n, poids, gros, conflits = collections.Counter(), collections.Counter(), [], 0
    for base, dossiers, fichiers in os.walk(origine):
        dossiers[:] = [d for d in dossiers if d.lower() not in IGNORES and not d.lower().endswith("_files")]
        for nom in fichiers:
            f = pathlib.Path(base) / nom
            ext = f.suffix.lower()
            if ext not in SOURCES or nom.lower() in SECRETS or f.is_symlink():
                continue
            t = f.stat().st_size
            if t > MAX:
                gros.append((t, f.relative_to(origine))); continue
            n[ext] += 1; poids[ext] += t
            if copier:
                c = cible / f.relative_to(origine)
                if c.exists() and c.stat().st_mtime > f.stat().st_mtime:
                    conflits += 1; continue
                c.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(f, c)
    for e, k in n.most_common():
        print(f"  {e:<8}{k:>7} fichiers {poids[e] / 1e6:>9.1f} Mo")
    print(f"  total   {sum(n.values()):>7} fichiers {sum(poids.values()) / 1e6:>9.1f} Mo")
    if gros:
        print(f"\n  {len(gros)} fichiers de plus de 5 Mo laissés de côté, dont :")
        for t, f in sorted(gros, reverse=True)[:10]:
            print(f"    {t / 1e6:>7.1f} Mo  {f}")
    if conflits:
        print(f"\n  {conflits} fichiers plus récents dans la destination : conservés.")
    print("\nCopie terminée dans " + str(cible) if copier else "\nRien n'a été copié. Ajoutez --copier pour le faire.")


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--copier"]
    if len(a) != 2:
        sys.exit(__doc__)
    main(*a, "--copier" in sys.argv)
