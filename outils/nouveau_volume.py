"""Ouvre un volume prévu au registre : crée son dossier, prêt à compiler.

    python outils/nouveau_volume.py A-ALG 5     ouvre A-ALG et prépare son chapitre 5

Le script refuse d'écraser un fichier existant. À lancer seulement quand la rédaction commence :
un dossier vide n'est pas un contenu.
"""
import pathlib, re, shutil, sys, tomllib, unicodedata

racine = pathlib.Path(__file__).resolve().parent.parent
SECTIONS = [
    ("probleme", "Le problème économique", "Quelle question ? Pour qui ? Pourquoi un modèle est-il nécessaire ?"),
    ("modele", "Le modèle", "Équations, puis tableau des symboles avec leur sens économique. Écriture matricielle détaillée."),
    ("hypotheses", "Les hypothèses", "Chaque hypothèse avec ce à quoi elle sert."),
    ("methode", "La méthode", "Définitions, théorème, démonstration complète."),
    ("main", "Le calcul à la main", "Exemple construit, annoncé comme tel, résolu étape par étape."),
    ("codes", "La vérification dans les langages", "Scripts qui suivent les numéros d'équations, sur données réelles."),
    ("interpretation", "L'interprétation économique", "Coefficients avec unités et incertitude."),
    ("limites", "Les limites", "Ce que le résultat ne prouve pas."),
    ("exercices", "Exercices", "Application, puis avancés."),
    ("corriges", "Corrigés", "Un corrigé détaillé par exercice."),
    ("synthese", "Synthèse", "Tableau : idée, écriture, condition."),
]


def sigle(texte):
    t = unicodedata.normalize("NFD", texte.lower())
    t = re.sub(r"[^a-z0-9]+", "-", "".join(c for c in t if not unicodedata.combining(c)))
    mots = [m for m in t.split("-") if len(m) > 3]
    return "-".join(mots[:2]) or "chapitre"


def ecrire(p, texte):
    if p.exists():
        print("  conservé ", p.relative_to(racine)); return
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(texte, encoding="utf-8", newline="\n")
    print("  créé     ", p.relative_to(racine))


def main(ident, num):
    with open(racine / "registre/volumes.toml", "rb") as f:
        V = tomllib.load(f)
    if ident not in V:
        sys.exit(f"{ident} n'est pas au registre. Ajoutez-le d'abord à registre/volumes.toml.")
    v = V[ident]
    if not 1 <= num <= len(v["chapitres"]):
        sys.exit(f"{ident} a {len(v['chapitres'])} chapitres.")
    titre, court = v["chapitres"][num - 1], sigle(v["chapitres"][num - 1])
    d, modele, base = racine / "manuels" / ident.lower(), racine / "manuels/d-reg", f"{num:02d}-{court}"
    lang = ident.lower()

    q = (modele / "_quarto.yml").read_text(encoding="utf-8")
    q = q.replace('"Le modèle linéaire"', f'"{v["titre"]}"').replace("D-REG-MAN", f"{ident}-MAN").replace("02-projection.qmd", f"{base}.qmd")
    ecrire(d / "_quarto.yml", q)
    ecrire(d / "references.qmd", (modele / "references.qmd").read_text(encoding="utf-8"))
    ecrire(d / "page.tex", f"\\renewcommand{{\\cote}}{{{ident}}}\n\\renewcommand{{\\sousligne}}{{Volume en préparation}}\n"
           f"\\renewcommand{{\\mention}}{{Version 0.0.1\\\\ En préparation}}\n\\AtBeginDocument{{\\setcounter{{chapter}}{{{num - 1}}}}}\n")
    plan = "\n".join(f"{k}. {c}" for k, c in enumerate(v["chapitres"], 1))
    pre = ", ".join(v["prerequis"]) or "aucun volume"
    ecrire(d / "index.qmd", f"# Présentation du manuel {{.unnumbered}}\n\n## Public et prérequis {{.unnumbered}}\n\nNiveaux : {', '.join(v['niveaux'])}. "
           f"Prérequis : {pre}.\n\n## Plan du volume {{.unnumbered}}\n\n{plan}\n")
    ecrire(d / f"{base}.qmd", f"# {titre}\n\n{{{{< include chapitres/_{base}.qmd >}}}}\n")
    corps = "::: {.objectifs}\n**À la fin de ce chapitre, vous saurez**\n\n- à compléter.\n:::\n"
    for s, t, aide in SECTIONS:
        corps += f"\n## {t} {{#sec-{num:02d}-{s}}}\n\n<!-- {aide} -->\n\nÀ rédiger.\n"
    ecrire(d / "chapitres" / f"_{base}.qmd", corps)
    for f in ("_quarto.yml", "_quarto-clair.yml", "_quarto-sombre.yml"):
        ecrire(d / "beamer" / f, (modele / "beamer" / f).read_text(encoding="utf-8"))
    ecrire(racine / "lecture" / lang / f"{base}.qmd",
           f'---\ntitle: "{titre}"\nsubtitle: "{ident}, *{v["titre"]}*, chapitre {num}. En préparation."\nsidebar: false\n---\n\n'
           f"{{{{< include ../../manuels/{lang}/chapitres/_{base}.qmd >}}}}\n\n## Références {{.unnumbered}}\n")
    print("\nEnsuite : passer le statut à « En préparation » dans registre/volumes.toml, rédiger, puis inscrire la ressource dans registre/ressources.toml.")


if __name__ == "__main__":
    if len(sys.argv) != 3 or not sys.argv[2].isdigit():
        sys.exit(__doc__)
    main(sys.argv[1].upper(), int(sys.argv[2]))
