# ECONOMETRICS

Bibliothèque scientifique ouverte d'économétrie.

Une bibliothèque en français, de la première année de licence à la recherche, où chaque résultat est démontré, calculé à la main, vérifié en R, Python et Julia, puis appliqué à des données réelles.

- **Site :** <https://kebhic.github.io/econometrics/>
- **Dossier fondateur :** [PDF](telechargements/dossier-fondateur.pdf)
- **État réel du projet :** [suivi](https://kebhic.github.io/econometrics/gouvernance/suivi.html)

Le projet a commencé en décembre 2026. Il contient son dossier fondateur, son registre, un site complet, huit volumes entiers (D-REG, D-DIA, D-END, D-EST, F-UNI et G-BIN, huit chapitres chacun ; E-STA, sept chapitres ; H-CAU, dix chapitres) et les quatre premiers chapitres du volume F-MUL, en première version. Aucun contenu n'a encore été relu par un spécialiste.

## Compiler

Il faut [Quarto](https://quarto.org) 1.9 ou plus récent. Les PDF demandent aussi une distribution LaTeX avec LuaLaTeX. Python 3.11 ou plus récent sert aux contrôles, sans aucun module à installer. R, Python avec NumPy, et Julia ne sont nécessaires que pour relancer les calculs.

| Pour | Commande |
|:--|:--|
| le site seul | `quarto render` |
| le site, avec aperçu | `quarto preview` |
| le manuel spécimen | `cd manuels/d-reg` puis `quarto render --to pdf` |
| le Beamer clair | `cd manuels/d-reg/beamer` puis `quarto render 02-projection.qmd --profile clair --output clair.pdf` |
| le Beamer sombre | même dossier, `--profile sombre --output sombre.pdf` |
| le dossier fondateur | `cd dossier` puis `quarto render dossier-fondateur.qmd` |
| tout, avec contrôles | `python outils/construire.py` |
| les calculs dans les trois langages | `python outils/executer_codes.py d-reg` |

Les polices Libertinus sont utilisées si elles sont installées ; sinon, les PDF emploient Latin Modern.

Les figures sont des sources TikZ, dans `commun/figures/src/`. Pour en modifier une, compilez-la avec LuaLaTeX depuis ce dossier, puis remplacez le PDF et le SVG dans `commun/figures/`.

## Ajouter un contenu

Le [guide d'ajout](https://kebhic.github.io/econometrics/gouvernance/guide.html) explique comment ajouter un chapitre, une présentation, une vidéo ou une page, sans toucher au design. Les modèles sont dans `modeles/`. Les couleurs se changent dans `registre/design.toml`.

## Tester le site

`python outils/tester_site.py axe.min.js` contrôle l'accessibilité, les débordements, les erreurs et les liens. Il demande Playwright et axe-core.

## Ouvrir un volume

`python outils/nouveau_volume.py A-ALG 5` crée le dossier du volume A-ALG et prépare son chapitre 5, avec les onze sections imposées par la charte éditoriale.

## Sauvegarder d'anciennes sources

`python outils/sauvegarder_sources.py ORIGINE DESTINATION` montre ce qui serait copié ; ajoutez `--copier` pour le faire. Le résultat est à versionner dans un dépôt privé.

## Publier

La branche `main` contient les sources et le site compilé, installé à la racine par `python outils/construire.py`. La branche `gh-pages` contient une copie du seul site. GitHub Pages peut donc publier l'une ou l'autre. Les fichiers `.html` sont produits : ne les modifiez pas, modifiez les `.qmd`.

## Organisation

Le dossier `registre/` décrit ce qui existe et ce qui est prévu. Un volume occupe un seul dossier, dans `manuels/`, avec son texte, son code, ses données et ses diaporamas. Le détail est dans l'[architecture documentaire](https://kebhic.github.io/econometrics/gouvernance/documentaire.html).

## Licences

Textes et figures : CC BY-NC-SA 4.0. Programmes : MIT. Les données et les éléments de tiers gardent leurs conditions. Voir [LICENSE.md](LICENSE.md).
