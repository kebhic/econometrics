"""Construit les PDF, les copie dans telechargements/, puis compile le site. Demande Quarto et LuaLaTeX.

    python outils/construire.py            tout
    python outils/construire.py site       le site seul
"""
import pathlib, shutil, subprocess, sys

racine = pathlib.Path(__file__).resolve().parent.parent
quarto = shutil.which("quarto") or sys.exit("Quarto est introuvable.")


def lancer(dossier, *args):
    print(">", dossier.relative_to(racine) if dossier != racine else ".", *args, flush=True)
    subprocess.run([quarto, *args], cwd=dossier, check=True)


def main():
    subprocess.run([sys.executable, racine / "outils/verifier.py"], check=True)
    subprocess.run([sys.executable, racine / "outils/generer.py"], check=True)
    if "site" not in sys.argv[1:]:
        dest = racine / "telechargements"
        dest.mkdir(exist_ok=True)
        d, m = racine / "dossier", racine / "manuels/d-reg"
        lancer(d, "render", "dossier-fondateur.qmd")
        lancer(m, "render", "--to", "pdf")
        for p in ("clair", "sombre"):
            lancer(m / "beamer", "render", "02-projection.qmd", "--profile", p)
        for f in (d / "dossier-fondateur.pdf", m / "_livre/D-REG-MAN.pdf",
                  m / "beamer/D-REG-BEA-02-clair.pdf", m / "beamer/D-REG-BEA-02-sombre.pdf"):
            shutil.move(f, dest / f.name)
    lancer(racine, "render")


if __name__ == "__main__":
    main()
