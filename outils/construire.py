"""Construit les PDF de tous les volumes, les copie dans telechargements/, puis compile le site
et l'installe à la racine du dépôt, d'où GitHub Pages le sert.

    python outils/construire.py            tout
    python outils/construire.py site       le site seul
    python outils/construire.py d-reg      un volume, puis le site

Demande Quarto ; les PDF demandent aussi LuaLaTeX.
"""
import pathlib, shutil, subprocess, sys

racine = pathlib.Path(__file__).resolve().parent.parent
dest = racine / "telechargements"
quarto = shutil.which("quarto") or sys.exit("Quarto est introuvable.")


def lancer(dossier, *args):
    print(">", dossier.relative_to(racine), *args, flush=True)
    subprocess.run([quarto, *args], cwd=dossier, check=True)


def volume(d):
    ident = d.name.upper()
    lancer(d, "render", "--to", "pdf")
    shutil.move(d / "_livre" / f"{ident}-MAN.pdf", dest / f"{ident}-MAN.pdf")
    for q in sorted((d / "beamer").glob("[0-9][0-9]-*.qmd")):
        for p in ("clair", "sombre"):
            nom = f"{ident}-BEA-{q.name[:2]}-{p}.pdf"
            lancer(d / "beamer", "render", q.name, "--profile", p, "--output", nom)
            shutil.move(d / "beamer" / nom, dest / nom)


def revision(d):
    """Fiches de révision du volume, une page par chapitre, si elles existent."""
    if (d / "revision/fiches.qmd").exists():
        nom = f"{d.name.upper()}-FIC-01.pdf"
        lancer(d / "revision", "render", "fiches.qmd", "--output", nom)
        shutil.move(d / "revision" / nom, dest / nom)


def main(choix):
    for s in ("verifier", "generer", "carnets"):
        subprocess.run([sys.executable, racine / f"outils/{s}.py"], check=True)
    dest.mkdir(exist_ok=True)
    volumes = sorted(p.parent for p in racine.glob("manuels/*/_quarto.yml"))
    if choix == "tout":
        lancer(racine / "dossier", "render", "dossier-fondateur.qmd")
        shutil.move(racine / "dossier/dossier-fondateur.pdf", dest / "dossier-fondateur.pdf")
    elif choix != "site":
        volumes = [d for d in volumes if d.name == choix.lower()] or sys.exit(f"volume {choix} introuvable")
    if choix != "site":
        for d in volumes:
            volume(d)
            revision(d)
    lancer(racine, "render")
    subprocess.run([sys.executable, racine / "outils/installer_site.py"], check=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "tout")
