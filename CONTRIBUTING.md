# Contribuer

## Signaler une erreur

Ouvrez un ticket en indiquant l'identifiant de la ressource (par exemple `D-REG-MAN`), la section, ce qui est faux, et si possible la correction.

## Relire un chapitre

C'est l'aide la plus utile. Le relecteur refait les démonstrations et les calculs, vérifie que chaque source dit ce qu'on lui attribue, et discute les interprétations. Son nom et la date sont inscrits au registre.

## Modifier un contenu

1. Lire la charte et l'architecture documentaire, sur le site.
2. Modifier le registre avant les fichiers, si l'un des deux doit changer.
3. Ne pas modifier les fichiers générés (`_gen_*.qmd`, `bibliotheques/`, `catalogue.qmd`, `gouvernance/suivi.qmd`).
4. Lancer `python outils/verifier.py`, puis `python outils/generer.py`.
5. Noter le changement dans `CHANGELOG.md`.

## Licence des contributions

Toute contribution acceptée est diffusée sous les licences du dépôt : CC BY-NC-SA 4.0 pour les textes et les figures, MIT pour les programmes. Voir [LICENSE.md](LICENSE.md).

## Usage de l'IA

Une IA peut aider à rédiger, programmer et contrôler ; c'est le cas de la première version de ce dépôt. Elle ne valide aucun contenu. La responsabilité scientifique revient à l'auteur et aux relecteurs nommés.
