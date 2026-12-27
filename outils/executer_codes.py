"""Exécute les scripts R, Python et Julia d'un volume, enregistre leurs sorties
et vérifie que les trois langages donnent les mêmes nombres.

    python outils/executer_codes.py d-reg

Un langage absent de la machine est signalé et sauté : sa dernière sortie enregistrée est conservée.
"""
import math, pathlib, shutil, subprocess, sys

TOL = 1e-8
COMMANDES = {".R": ["Rscript"], ".py": [sys.executable], ".jl": ["julia", "--startup-file=no"]}
racine = pathlib.Path(__file__).resolve().parent.parent


def nombres(texte):
    r = {}
    for ligne in texte.splitlines():
        m = ligne.split()
        if len(m) == 2:
            try:
                r[m[0]] = float(m[1])
            except ValueError:
                pass
    return r


def egal(v, w):
    """Égalité à TOL près ; une quantité théoriquement nulle se compare à zéro, pas en écart relatif."""
    return abs(v) < TOL and abs(w) < TOL or math.isclose(v, w, rel_tol=TOL)


def main(volume):
    dossier = racine / "manuels" / volume / "code"
    sorties = dossier / "sorties"
    sorties.mkdir(exist_ok=True)
    familles, echec = {}, False
    for f in sorted(dossier.iterdir()):
        if f.suffix not in COMMANDES:
            continue
        cmd, dest = COMMANDES[f.suffix], sorties / (f.name + ".txt")
        if shutil.which(cmd[0]) is None:
            print(f"  sauté    {f.name} : {cmd[0]} introuvable")
        else:
            p = subprocess.run(cmd + [f.name], cwd=dossier, capture_output=True, text=True, encoding="utf-8")
            if p.returncode:
                print(f"  ÉCHEC    {f.name}\n{p.stderr}")
                echec = True
                continue
            dest.write_text(p.stdout, encoding="utf-8", newline="\n")
            print(f"  exécuté  {f.name}")
        if dest.exists():
            familles.setdefault(f.stem, {})[f.suffix] = nombres(dest.read_text(encoding="utf-8"))
    for nom, langs in familles.items():
        (ref_l, ref), ecart = next(iter(langs.items())), False
        for l, val in langs.items():
            for cle, v in ref.items():
                w = val.get(cle, math.nan)
                if not egal(v, w):
                    print(f"  ÉCART    {nom} {cle} : {ref_l}={v} {l}={w}")
                    ecart = echec = True
        print(f"  concordance {nom} : {len(langs)} langages, {len(ref)} quantités, tolérance {TOL:g} ->",
              "ÉCHEC" if ecart else "OK")
    return 1 if echec else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "d-reg"))
