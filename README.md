# Économétrie : bibliothèque scientifique ouverte

Une bibliothèque en français, de la première année de licence à la recherche, où chaque résultat est démontré, calculé à la main, vérifié en R, Python et Julia, puis appliqué à des données réelles.

- **Site :** <https://kebhic.github.io/econometrics/>
- **Dossier fondateur :** [PDF](telechargements/dossier-fondateur.pdf)
- **État réel du projet :** [suivi](https://kebhic.github.io/econometrics/gouvernance/suivi.html)

Le projet a commencé en décembre 2026. Il contient son dossier fondateur, son registre et un chapitre spécimen. Aucun contenu n'a encore été relu par un spécialiste.

## Compiler

Il faut [Quarto](https://quarto.org) 1.9 ou plus récent. Les PDF demandent aussi une distribution LaTeX avec LuaLaTeX. Python 3.11 ou plus récent sert aux contrôles, sans aucun module à installer. R, Python avec NumPy, et Julia ne sont nécessaires que pour relancer les calculs.

| Pour | Commande |
|:--|:--|
| le site seul | `quarto render` |
| le site, avec aperçu | `quarto preview` |
| le manuel spécimen | `cd manuels/d-reg` puis `quarto render --to pdf` |
| le Beamer clair | `cd manuels/d-reg/beamer` puis `quarto render 02-projection.qmd --profile clair` |
| le Beamer sombre | même dossier, `--profile sombre` |
| le dossier fondateur | `cd dossier` puis `quarto render dossier-fondateur.qmd` |
| tout, avec contrôles | `python outils/construire.py` |
| les calculs dans les trois langages | `python outils/executer_codes.py d-reg` |

Les polices Libertinus sont utilisées si elles sont installées ; sinon, les PDF emploient Latin Modern.

Les figures sont des sources TikZ, dans `commun/figures/src/`. Pour en modifier une, compilez-la avec LuaLaTeX depuis ce dossier, puis remplacez le PDF et le SVG dans `commun/figures/`.

## Publier

La branche `main` contient les sources ; la branche `gh-pages`, le site compilé. `quarto publish gh-pages` met le site à jour.

## Organisation

Le dossier `registre/` décrit ce qui existe et ce qui est prévu. Un volume occupe un seul dossier, dans `manuels/`, avec son texte, son code, ses données et ses diaporamas. Le détail est dans l'[architecture documentaire](https://kebhic.github.io/econometrics/gouvernance/documentaire.html).
