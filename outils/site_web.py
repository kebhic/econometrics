"""Produit l'interface du site depuis les registres : jetons de couleur, sections, accueil, parcours,
fiches de ressources, médiathèque, références, catalogue. Appelé par outils/generer.py.
"""
import csv, html, json, math, pathlib, re, tomllib

racine = pathlib.Path(__file__).resolve().parent.parent
NOTE = "<!-- Fichier généré par outils/site_web.py : ne pas modifier à la main. -->\n"
NIV = ["L1", "L2", "L3", "M1", "M2", "D", "R"]
DIFF = {"L1": "Introductif", "L2": "Introductif", "L3": "Intermédiaire", "M1": "Intermédiaire", "M2": "Avancé", "D": "Recherche", "R": "Recherche"}
E = html.escape


def publies():
    """Chapitres rédigés, lus dans manuels/ : {("D-REG", 1): "lecture/d-reg/01-modele.html", ...}."""
    base = pathlib.Path(__file__).resolve().parent.parent
    P = {(q.parent.parent.name.upper(), int(q.name[1:3])): f"lecture/{q.parent.parent.name}/{q.stem[1:]}.html"
         for q in base.glob("manuels/*/chapitres/_[0-9][0-9]-*.qmd")
         if "\nÀ rédiger.\n" not in q.read_text(encoding="utf-8")}
    rang = list(V)   # ordre du registre, qui est l'ordre d'apprentissage
    return dict(sorted(P.items(), key=lambda x: (rang.index(x[0][0]), x[0][1])))


def lire(nom):
    with open(racine / "registre" / f"{nom}.toml", "rb") as f:
        return tomllib.load(f)


def ecrire(chemin, texte):
    p = racine / chemin
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(texte.rstrip() + "\n", encoding="utf-8", newline="\n")


B, V, R, S, N, T, G, H, D = (lire(n) for n in ("bibliotheques", "volumes", "ressources", "sections", "niveaux", "types", "glossaire", "heritage", "design"))
G, H = G["terme"], H["document"]
DON, LEC, QUIZ = lire("donnees"), lire("lecture"), lire("quiz")
for i, r in R.items():
    r["id"] = i


# ------------------------------------------------------------ couleurs
def luminance(h):
    c = [int(h[k:k + 2], 16) / 255 for k in (1, 3, 5)]
    c = [x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def contraste(a, b):
    a, b = sorted((luminance(a), luminance(b)), reverse=True)
    return (a + 0.05) / (b + 0.05)


def controle_contrastes():
    return [f"contraste {a} sur {b} ({m}) : {contraste(D['couleurs'][a][m], D['couleurs'][b][m]):.2f} < {s}"
            for m in ("clair", "sombre") for a, b, s in D["controle"]["paires"] if contraste(D["couleurs"][a][m], D["couleurs"][b][m]) < s]


def jetons():
    s = "/* 1. Jetons de couleur, produits depuis registre/design.toml : ne pas modifier ici. */\n"
    s += ":root{" + "".join(f"--nuit-{k}:{v};" for k, v in D["nuit"].items()) + "}\n"
    for m, c in (("clair", "quarto-light"), ("sombre", "quarto-dark")):
        s += f"body.{c}{{color-scheme:{'light' if m == 'clair' else 'dark'};" + "".join(f"--{k}:{v[m]};" for k, v in D["couleurs"].items()) + "}\n"
    ecrire("commun/web/css/jetons.css", s)
    for m in ("clair", "sombre"):
        c = {k: v[m] for k, v in D["couleurs"].items()}
        ecrire(f"commun/web/{m}.scss", f"/*-- scss:defaults --*/\n// Produit depuis registre/design.toml.\n$web-font-path: false;\n$body-bg: {c['fond']}; $body-color: {c['texte']}; $primary: {c['primaire']}; $link-color: {c['lien']};\n"
               f"$navbar-bg: {c['fond']}; $navbar-fg: {c['texte']}; $code-bg: {c['surface-2']}; $border-color: {c['bordure']};\n$border-radius: 3px; $border-radius-sm: 3px; $border-radius-lg: 3px;\n")


# ------------------------------------------------------------ éléments
def icone(nom, titre=""):
    s = (racine / f"commun/web/icones/{nom}.svg").read_text(encoding="utf-8")
    corps = re.sub(r"\s+", " ", s[s.index(">", s.index("<svg")) + 1:s.index("</svg>")]).strip()
    a = f'role="img" aria-label="{E(titre)}"' if titre else 'aria-hidden="true" focusable="false"'
    return f'<svg class="icone" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" {a}>{corps}</svg>'


def brut(h):
    """HTML dans un document Quarto, sans ligne vide qui couperait le bloc."""
    return "```{=html}\n" + re.sub(r"\n\s*\n", "\n", h) + "\n```\n"


ident = lambda i: i.lower()
actifs = {r["volume"] for r in R.values() if r["volume"]}
nch = lambda i: len(V[i]["chapitres"])
def etat_volume(i, actif, n):
    """Ce que le lecteur trouve vraiment : le nombre de chapitres écrits, et non un simple « commencé »."""
    if "ailleurs" in V[i]:
        return f"dans la bibliothèque {V[i]['ailleurs']['site']}"
    ecrits = len(LEC.get(i, {}))
    if ecrits == n:
        return f"{n} chapitres écrits, en première version"
    if ecrits:
        return f"{ecrits} chapitre{'s' if ecrits > 1 else ''} sur {n}"
    return f"{'commencé' if actif else 'planifié'}, {n} chapitres"
url_vol = lambda i, d="": f"{d}bibliotheques/{i[0].lower()}.html#{i.lower()}"
date = lambda x: f'<time datetime="{x:%Y-%m-%d}">{x:%d/%m/%Y}</time>'
lien = lambda u, d: u if u.startswith("http") else d + u
section_de = {b: k for k, s in S.items() for b in s["bibliotheques"]}
de_section = lambda k: [r for r in R.values() if r["volume"] and section_de[r["volume"][0]] == k]


def badge(t, ic="", cl=""):
    return f'<li class="badge-e{" " + cl if cl else ""}">{icone(ic) if ic else ""}{E(t)}</li>'


def badges(r):
    t = T[r["type"]]
    return '<ul class="etiquettes" aria-label="Caractéristiques">' + badge(t["nom"], t["icone"]) + "".join(badge(N[n]["nom"]) for n in r["niveaux"]) + \
        "".join(badge(l) for l in r["langages"]) + badge(r["statut"], cl="statut-actif") + "</ul>"


def liste_ressources(L, d=""):
    return '<ul class="recents">' + "".join(
        f'<li><span class="genre">{icone(T[r["type"]]["icone"])}{T[r["type"]]["nom"]}</span><span><a href="{d}fiches/{ident(r["id"])}.html">{E(r["titre"])}</a></span>'
        f'<span class="quand">version {r["version"]}, {date(r["mise_a_jour"])}</span></li>' for r in L) + "</ul>"


def figure_demo(nom, legende, auto=False):
    return (f'<figure class="demo" id="demo-{nom}" data-demo="{nom}"{" data-auto" if auto else ""}><p class="sans-script">Cette figure se règle avec JavaScript, qui est désactivé dans votre navigateur.</p>'
            f"<figcaption>{re.sub(r' ([;:?!»])', chr(160) + r'\1', legende).replace('« ', '«' + chr(160))}</figcaption></figure>")


def engel():
    with open(racine / "manuels/d-reg/donnees/engel.csv", encoding="utf-8") as f:
        return [(round(float(x["revenu"]), 1), round(float(x["alimentation"]), 1)) for x in csv.DictReader(f)]


P = engel()
caches = sum(1 for x, y in P if x > 3000 or y > 2100)
LEG = {
    "regression": f"Revenu et dépense alimentaire de 235 ménages (Koenker et Bassett, 1982). La droite pivote autour du point moyen ; les traits rouges sont des écarts verticaux. {'Un ménage' if caches == 1 else str(caches) + ' ménages'} hors du cadre {'compte' if caches == 1 else 'comptent'} dans le calcul.",
    "normale": "Densité de la loi normale. En tirets, la loi centrée réduite. La moyenne déplace la courbe, l'écart-type l'étale : l'aire totale reste égale à 1.",
    "gradient": "Descente de gradient sur f(t) = (t − 2)², depuis t = −2,5. Un pas trop petit avance lentement, un pas supérieur à 1 diverge.",
    "ar1": "Série simulée de 200 dates, y(t) = φ y(t − 1) + e(t). Les chocs e(t) sont les mêmes pour toutes les valeurs de φ ; seule la mémoire change.",
    "regles": "Simulation sur les revenus des 235 ménages d'Engel. À chaque tirage, on fabrique de nouvelles dépenses avec une vraie pente de 0,485 et des erreurs normales de même variance, puis on applique les trois règles. Toutes visent juste en moyenne ; la première se disperse le moins.",
    "histoires": "Le même processus aurait pu donner quarante histoires différentes. On n'en observe qu'une : le trait épais. Toutes partent de zéro et reçoivent des chocs d'écart-type 1. À chaque date, environ 95 % des histoires passent dans la bande. Descendez lentement le curseur depuis 1.",
    "nonsens": "Deux marches au hasard tirées séparément : aucun lien n'existe. Chaque courbe a sa propre échelle, comme sur beaucoup de graphiques de presse. Cherchez combien de tirages il faut pour croire à une relation.",
    "signature": "Barres : valeurs exactes. Points : valeurs estimées sur 200 dates simulées. La zone grisée est la bande du hasard. Changez de modèle et cherchez, à chaque fois, le graphique qui s'arrête net.",
    "barres": "Ces séries n'ont aucune mémoire : toute barre hors de la bande est un accident. Avant de cliquer, pariez : combien de fois sur cent verra-t-on au moins une barre dépasser ?",
    "choc": "Au départ, les coefficients du prix du poisson. Avec les curseurs, déplacez le point dans le triangle, puis faites-le sortir. En bas, sous φ₁² + 4φ₂ = 0, le retour se fait par vagues.",
    "attente": "Le modèle est l'AR(2) estimé dans ce chapitre sur 97 jours de marché à Fulton, en 1991 et 1992. Choisissez les deux derniers prix et le temps d'attente. La zone contient le vrai prix 95 % du temps, si le modèle est juste.",
    "saison": "Barres : la hausse des prix à Alger pour un même mois, chaque année. Courbe : ce que le modèle a appris avant de voir l'année. Les poids sont ramenés à une somme de 1. Cherchez la valeur de λ qui donne la plus petite erreur, puis comparez-la à celle du chapitre, 0,86.",
    "ramadan": "Effet estimé dans ce chapitre sur les prix à Alger de 2002 à 2024, appliqué à d'autres années. Les prix montent quand le mois commence, puis redescendent. Après 2024, c'est une extrapolation. Avancez année par année.",
    "puissance": "À droite, la zone grisée est la zone de rejet, à 5 %. Partez de φ = 1, puis descendez lentement. Combien de dates faut-il pour voir φ = 0,95 une fois sur deux ?",
    "verdict": "Trait plein : la série. Trait épais : sa moyenne ou sa tendance. Les prix et la monnaie sont testés en niveau avec une tendance, le reste avec une constante. Déplacez L : quelles conclusions résistent ? Les seuils sont ceux de L = 5, et L = 3 pour le poisson ; ils bougent un peu pour les grands L.",
    "rupture": "Déplacez la date de coupure, puis demandez la meilleure. Pour la monnaie, combien de dates dépassent le seuil ? Pour les prix, la meilleure date ne suffit pas.",
    "saut": "La série revient toujours vers sa moyenne, mais cette moyenne saute une fois. À partir de quelle taille le test ADF se trompe-t-il ? Et si le saut est près du bord ?",
    "onde": "Trait épais : l'onde. En bas : toutes les ondes possibles, des lentes aux rapides, repérées par leur période. Comparez 6 mois et 5,82 mois : pourquoi le sommet est-il double ?",
    "annee": "L'ordinateur ne connaît que les prix. Déplacez la longueur de l'année, puis demandez la meilleure. Zone grise : trop proche de 12 mois.",
    "reservoir": "Trait épais : l'eau livrée chaque année. Baissez la taille du réservoir : à partir de quelle taille manque-t-il de l'eau ? Puis livrez 85 au lieu de 92.",
    "fraction": "Trait épais : mémoire longue. Trait fin : AR(1). Les deux se ressemblent au début, puis se séparent.",
    "anatomie": "Comparez les quatre variables. Puis raccourcissez la période : que devient la part des années ? Le revenu et les prix sont en logarithme.",
    "comparaisons": "Même tableau, quatre comparaisons. Pour quelle relation le signe change-t-il ? Quelques points extrêmes sortent du cadre ; ils comptent dans la pente.",
    "ecartpays": "Petits points : 143 pays, trente ans. Gros points : les trente années du pays choisi. Traverse-t-il la droite, ou reste-t-il toujours du même côté ?",
    "trompeur": "Trait pointillé : les 5 % annoncés. Mettez la part inter à 0 : que se passe-t-il ? Puis mettez-la à 1, avec dix dates. On suppose beaucoup d'individus.",
    "glisser": "Gros points : l'Algérie. Faites glisser le curseur de 0 à 100 : chaque pays se centre sur sa moyenne. Essayez ensuite « Revenu et population » : le signe change.",
    "signalbruit": "Trait plein : effets fixes. Trait pointillé : régression empilée. Au départ, la part intra est celle du capital par travailleur, 3,5 %. On suppose que l'effet individuel n'est pas lié à x.",
    "reglage": "Cercle : la valeur estimée sur les données. À 0,85, on a retiré presque toute la moyenne : la comparaison entre pays pèse-t-elle encore ? Essayez les deux exemples.",
    "verszero": "En haut, dix individus et leur résidu moyen. En bas, l'effet prédit. Augmentez le nombre de dates : que devient la correction ?",
    "deuxpentes": "Petits points : cinq dates pour chaque individu. Gros points : leurs moyennes. Trait épais : la droite entre individus. Mettez l'écart à 0, puis faites-le varier.",
    "ecartvisible": "Trait pointillé : 80 %. Les trois boutons reprennent les écarts-types du tableau sur le capital. Au départ, l'écart est celui que l'on trouve avec trente ans, 0,26.",
    "grilles": "Seize lignes : quatre pays, quatre années. Une case pleine : la méthode accepte que ces deux lignes se ressemblent. Une case vide : elle suppose que non.",
    "hasard": "Trait vert : croissance moyenne des 143 pays. L'autre trait : une variable tirée au hasard. Un bon écart-type ne devrait se tromper que 5 fois sur 100.",
    "rapprocher": "Chaque trait est un pays. À gauche, sa pente avec ses seules données ; à droite, sa pente rapprochée de la moyenne. Plus les données d'un pays sont fragiles, plus sa pente va vers la moyenne.",
    "prevoir": "Production et capital par travailleur, 143 pays. Les pentes sont estimées sur les premières années, puis jugées sur les suivantes. La barre la plus courte est la meilleure.",
    "horscadre": "Points : refus observés par tranche de charges. Trait : la droite de régression. Dans les bandes grises, une prévision est impossible.",
    "profil": "Activité de 753 femmes mariées, États-Unis, 1975. Cherchez un profil dont la probabilité prévue est impossible. Il en existe 33 dans les données.",
    "sommet": "Points : refus observés. Réglez la courbe pour que la log-vraisemblance soit la plus grande possible, puis comparez avec le sommet.",
    "cotes": "Trait en tirets : rien ne change. Courbe : la probabilité après, pour le même rapport de cotes. Où l'écart est-il le plus grand ?",
    "effetmoyen": "Chaque barre compte des femmes. Le changement est le même pour toutes ; l'effet en points, non. Gardez les plus jeunes : que devient la moyenne ?",
    "seuilcout": "Courbe : tous les seuils possibles pour 2 380 dossiers. Point : votre seuil. Changez le coût d'un refus manqué, puis cherchez le seuil le moins cher.",
    "troisniveaux": "Trois aires, trois niveaux de satisfaction. Changez le logement : quel niveau bouge le moins ?",
    "echelle": "Les deux villes ont la même satisfaction moyenne. Déplacez les seuils : laquelle paraît la plus heureuse ?",
    "busbleu": "La voiture et des bus tous identiques. Ajoutez des bus : la voiture doit-elle perdre des clients ?",
    "trainrapide": "210 voyages. Rendez le train plus rapide ou moins cher, puis changez de modèle : combien de voyageurs, et d'où viennent-ils ?",
    "prixtemps": "La zone colorée : les voyageurs qui y gagnent. Changez le prix et les minutes : quel supplément garde la moitié des voyageurs ?",
    "nbtirages": "Une voiture et deux bus. Trait vert : tirages de Halton. Trait orange : tirages au hasard. Trait pointillé : la vraie valeur. Combien de tirages faut-il ?",
    "surdispersion": "Barres : 4 406 personnes. Points : le modèle. Avec alpha nul, c'est la loi de Poisson. Quelle valeur donne le bon nombre de zéros ?",
    "partenaires": "Sur la diagonale, la prévision est exacte. Au-dessus, on vend plus que prévu. Choisissez un pays, puis un acheteur : où est le plus grand écart ?",
    "deuxreponses": "Largeur : la première réponse. Hauteur : la seconde. Trait pointillé : la seconde réponse sans lien. Avec quel lien les deux réponses vont-elles presque toujours ensemble ?",
    "causechoisie": "Trait vert : l'intervalle à 95 % avec l'instrument. Changez le lien caché : quand l'écart simple a-t-il le mauvais signe ?",
    "wilayaspme": "Trait vert : la wilaya. Trait orange : l'Algérie. Population : recensement de 2008. Trois années manquent dans les bulletins. Votre wilaya crée-t-elle plus que la moyenne ?",
    "quatreformes": "Trait plein : la pente mesurée. Trait pointillé : le vrai effet. Pour chaque graphe, faut-il contrôler la troisième variable ?",
    "semblables": "Traits verts : l'écart à taille égale. Trait orange : l'écart simple. La taille des points montre le nombre de fermes. Quand l'écart simple est-il juste ?",
    "hasardtirage": "Trait orange : l'écart réel entre formés et non formés. Barres : les écarts obtenus en tirant de nouveaux groupes au hasard. Combien vont aussi loin ?",
    "exageration": "Zone colorée : les résultats significatifs. Trait pointillé : le vrai effet. Trait orange : l'effet moyen de ceux que l'on publie. Pourquoi une petite expérience exagère-t-elle ?",
    "poidsscore": "Taille d'un point : son poids. Trait orange : la moyenne de chaque groupe. Augmentez la force du choix : que deviennent les personnes utiles ?",
    "doublerobuste": "Trait orange : le vrai effet. Barres : l'effet mesuré par la formule double. Combien de modèles justes faut-il ?",
    "tendances": "Trait orange : le groupe touché. Trait vert : l'autre groupe. Pointillé : ce qui serait arrivé sans la politique. Quand la double différence se trompe-t-elle ?",
    "fausseslois": "Données réelles, 48 wilayas. Trait orange : dix wilayas tirées au sort. Pointillé : la date de la loi inventée. Combien de fausses lois paraissent efficaces ?",
    "interdite": "Trait orange : les régions qui adoptent à la date 3. Trait vert : celles qui adoptent à la date 6. Augmentez la hausse annuelle : que devient la réponse du modèle ?",
    "carrepoids": "Vert : la case compte à l'endroit. Orange : elle compte à l'envers. Gris : pas encore touchée. Où sont les poids négatifs ?",
    "troisgroupes": "Une aide vise les jeunes d'une région, où un choc local arrive au même moment. Quand la triple différence retrouve-t-elle le vrai effet ?",
    "secousses": "Vert : avant la réforme. Orange : après. Bande grise : ce que l'effet peut être, si les secousses sont au plus M fois la pire d'avant. Quel M efface tout ?",
    "fenetreseuil": "Bande grise : la fenêtre. Mettez une forte courbure et un vrai saut de zéro. À partir de quelle fenêtre voit-on un effet qui n'existe pas ?",
    "tricheurs": "L'aide n'a aucun effet, mais les familles rusées réussissent mieux. Combien de familles rusées suffisent pour créer un faux effet ?",
    "jumeau": "Trait orange : le pays touché. Trait vert : le mélange des deux donneurs. Cherchez le poids qui suit le pays avant le choc, puis lisez l'effet.",
    "surajustement": "Écart entre une unité et son jumeau, sans aucun choc. Vert : les dates qui servent à choisir les poids. Orange : les dates d'après. Combien de dates faut-il pour ne pas être trompé ?",
    "exposer": "Le même choc national, dans deux régions. Vert : la part du textile. Orange : la part des machines. Que faut-il pour que les régions soient exposées différemment ?",
    "fauxchocs": "Cent régions, un choc sans aucun effet, 300 essais. La ligne en tirets marque les 5 % d'erreurs promis. Changez le nombre de secteurs.",
    "valeure": "Le départ : le tabac, avec un risque neuf fois plus grand. Au-dessus de la courbe, la cause cachée explique tout. Déplacez-la. Est-elle encore réaliste ?",
    "truquees": "Orange : la probabilité d'un résultat aussi bon sans aucun effet. Augmentez Γ : le tirage devient de plus en plus truqué. Quand la conclusion tombe-t-elle ?",
    "pertes": "Quatre nombres sont fixes : 1, 2, 3 et 4. Déplacez le cinquième. Quelle réponse le suit partout ? Laquelle s'arrête ?",
    "newtonpas": "Le minimum est en 0. Partez de 1, puis de 1,2. Que se passe-t-il ? Réduisez ensuite la longueur du pas.",
    "vraisemblable": "Trois personnes ont cherché un emploi pendant 2, 3 et 7 mois. Les traits orange montrent la densité de chaque durée. Déplacez la moyenne jusqu'au sommet de la seconde courbe.",
    "colline": "Trait vert : la vraisemblance. Trait orange : la parabole qui lui ressemble. En bas, les valeurs vraisemblables. Augmentez le nombre d'observations.",
    "troismesures": "Trait vert épais : la distance de Wald. Trait orange vertical : la hauteur perdue. Trait fin : la pente. Déplacez la part testée et regardez les trois nombres.",
    "ecritures": "On teste une durée moyenne de chômage, quand la durée observée est de 4 mois. Changez la durée testée : Wald dépend de la façon d'écrire la question.",
    "croyance": "Une loi fausse se trompe sur la variance. La surface colorée montre les fausses découvertes. Changez la dispersion : à partir de quand la loi devient-elle dangereuse ?",
    "moyennesurvit": "Deux fausses lois pour les mêmes données. Trait orange : la vraie moyenne, et celle de la loi exponentielle. Tirets verticaux : la moyenne de la loi lognormale.",
    "deuxsources": "Deux sources mesurent la même chose. Éloignez la source B, ou rendez-la plus précise : à quel moment ne sont-elles plus d'accord ?",
    "poidsgmm": "Trait vert : l'écart-type de la combinaison. Trait orange : le meilleur poids. Tirets : la source A seule. Une mauvaise source, trop écoutée, abîme la réponse.",
    "courbeces": "Chaque point est un pays. Changez la forme de la courbe et cherchez la plus petite somme des carrés. Beaucoup de valeurs de la substitution donnent presque le même résultat.",
    "vallees": "Une série de 80 trimestres, avec un cycle caché. Le point vert part, le point rouge arrive. Quels départs trouvent la bonne vallée ?",
    "deuxprix": "Changez la part visée, puis cherchez la valeur la moins chère. Avec 0,50, on trouve la médiane. Avec 0,75, la réponse monte.",
    "eventailengel": "Chaque point est un ménage. Changez la part visée : la droite monte et devient plus raide. Tirets : la droite médiane. Le ménage le plus riche est hors du dessin.",
    "unmenage": "235 ménages, cinq méthodes. Changez la dépense du plus riche : certaines réponses bougent beaucoup, d'autres presque pas.",
    "quatremondes": "Le monde change, la meilleure méthode aussi. Cherchez celle qui gagne partout.",
    "vardeux": "La première série reçoit une surprise de 1. Augmentez les deux actions croisées : à partir de quand le système explose-t-il ?",
    "surprises": "VAR à deux retards, 2002 à 2024. Choisissez la série qui surprend, et suivez les deux autres pendant quatre ans.",
    "causecachee": "Deux séries sans aucun lien direct, et une cause cachée qui touche les deux. Changez les délais : quand le test se trompe-t-il ?",
    "detour": "La série z reçoit une surprise de 1. Mettez son action directe sur x à zéro : x bouge-t-il quand même ?",
    "rotation": "Un prix, une quantité, deux chocs. Tournez : les données ne changent jamais, mais l'histoire change. Quels angles acceptez-vous ?",
    "curseurcause": "Deux séries bougent le même jour. Choisissez ce que z fait à x : la courbe dit ce qu'il reste pour x.",
    "prixprudence": "Le VAR croit à une règle, la projection locale non. Changez le délai et la mémoire : combien coûte la prudence ?",
    "retardoublie": "Un effet arrive avec du retard. Donnez plus ou moins de retards au VAR : quand le voit-il ?",
    "promeneurs": "Deux séries se promènent. Changez la force de la corde, puis tirez une autre promenade : la régression et le test voient-ils la vérité ?",
    "cordetendue": "Une série est trop haute de 10 %. Choisissez qui se corrige, et à quelle vitesse.",
    "troispromeneurs": "Trois séries se promènent. Ajoutez des cordes : combien de promenades reste-t-il ?",
    "compter": "Changez la force des cordes et le nombre de dates. Combien de cordes le test trouve-t-il ?",
    "bornesf": "Déplacez F et t. Quand peut-on conclure, et quand faut-il dire « on ne sait pas » ?",
    "longterme": "x monte de 1 pour toujours. Changez la vitesse de correction : quand y arrive-t-il au long terme ?",
    "escaliers": "x monte et descend. Donnez deux effets différents aux hausses et aux baisses : que devient y ?",
    "deuxsens": "Changez l'effet d'une hausse et celui d'une baisse. Les deux chemins sont-ils des reflets ?",
    "melange": "Une idée de départ, des données, et leur mélange. Ajoutez de vraies dates : qui gagne ?",
    "serrer": "Neuf séries américaines. Serrez ou desserrez le modèle : quand prévoit-il le mieux ?",
    "types": "Recopiez quatre nombres d'une étude dont l'instrument et le traitement valent 0 ou 1. Au départ, le troisième enfant et les semaines de travail des mères. Le calcul suppose qu'il n'y a pas de rebelles.",
    "rebelles": "Les parts et les effets sont inventés : dans une vraie étude, on ne voit pas les rebelles. Donnez aux deux groupes un effet positif, puis augmentez la part des rebelles : l'instrument peut trouver zéro, ou un effet négatif.",
    "gain": "La courbe suit la formule du chapitre, pour deux équations avec une variable explicative chacune. Au départ, les valeurs des deux entreprises. Portez à 1 le lien entre les variables explicatives : le gain disparaît, même quand les erreurs sont très liées.",
    "klein": "Le modèle de Klein, résolu année après année. En trait plein, les triples moindres carrés ; en tirets, les moindres carrés. La bande sur l'axe montre les années de dépense. Ces courbes n'ont pas de marge d'erreur, et le test du chapitre rejette ce modèle : lisez-les comme un exercice.",
    "taxe": "En tirets rouges, la demande ; en tirets gris, l'offre avant la taxe ; en trait plein, l'offre après la taxe. Le petit point est la situation de départ, le grand la nouvelle. Au départ, la demande de poisson et la plus petite offre acceptée par la méthode robuste, avec les vagues comme contrôle. Mettez la réaction de la demande à zéro : l'acheteur paie tout.",
    "depense": "Deux cents périodes d'une économie simulée, en écarts à la moyenne. En tirets rouges, la vraie droite de consommation ; en trait plein, la droite que visent les moindres carrés. Augmentez les chocs de consommation : la droite se redresse, et le multiplicateur annoncé s'envole. L'échelle s'adapte à chaque réglage.",
    "hausman": "Recopiez deux estimations du même effet et leurs écarts-types. Au départ, le rendement des études, sans puis avec deux instruments. Les écarts-types doivent venir de la formule simple, avec une variance constante. Le chapitre trouve 2,92 et non 2,46, car il utilise la même variance de l\'erreur pour les deux estimations ; un article publié ne le permet pas.",
    "accord": "Deux instruments de même force, qui peuvent avoir un effet direct sur y : c'est leur défaut. La courbe donne la probabilité que le test de suridentification les démasque. Donnez-leur le même défaut, puis augmentez le nombre d'observations : le test ne voit toujours rien.",
    "faible": "Cinq mille études imaginaires, toutes sur le même effet, qui vaut 1 : c'est le trait rouge. Le trait gris marque la réponse visée par les moindres carrés quand l'instrument est inutile. Approchez F de 1, puis augmentez-le.",
    "robuste": "Pour une étude avec un seul instrument, recopiez cinq nombres du tableau publié, avec au moins trois chiffres significatifs. Au départ, le rendement des études avec la proximité d'une université. La courbe donne la statistique de chaque valeur testée ; les valeurs sous la limite rouge sont acceptées, et la bande épaisse les montre sur l'axe.",
    "etapes": "Faites avancer la première étape : chaque point quitte sa vraie valeur x et glisse, à la même hauteur, vers la valeur que les deux instruments expliquent. La droite pleine tourne et se rapproche de la vraie pente, en tirets rouges. Données simulées, 160 points.",
    "combiner": "Deux instruments non corrélés, dans un échantillon de 400 observations. Le trait rouge marque le vrai effet. Donnez un défaut au second instrument, puis augmentez sa force : la combinaison le suit. Les points et les intervalles sont limités au cadre.",
    "instrument": "Quatre cents échantillons simulés de 200 observations, avec les mêmes tirages à chaque réglage. Le trait rouge marque la vraie valeur, 1. Baissez la force de l'instrument : les estimations s'étalent. Donnez-lui ensuite un petit effet direct sur y, et regardez ce que devient l'erreur quand il est faible.",
    "exclusion": "Entrez les deux pentes de votre propre étude, avec une virgule ou un point : celle de y sur l'instrument, celle de x sur l'instrument. Au départ, celles des vagues sur le marché de Fulton. Le curseur suppose qu'une partie de l'effet de z sur y passe par un autre chemin que x.",
    "marche": "Deux cents jours d'un marché simulé, avec les mêmes tirages à chaque réglage. En tirets rouges, la demande moyenne ; en tirets gris, l'offre moyenne ; en trait plein, la droite des moindres carrés. Mettez les chocs d'offre à zéro : les points se placent sur l'offre. Faites ensuite l'inverse.",
    "sens": "Choisissez la source du problème, puis répondez à la question. Les réponses suivent les formules du chapitre. Elles valent quand il y a une seule source et quand x est la seule variable du modèle. Dans les autres cas, le sens peut changer.",
    "recherche": "On essaie plusieurs variables sans aucun effet, et l'on garde celle qui a le plus grand t. La courbe donne la loi exacte de ce plus grand t, pour des essais indépendants. En rouge, la probabilité d'annoncer un effet qui n'existe pas. Commencez avec une seule variable, puis augmentez.",
    "multiples": "Collez les p-valeurs de votre tableau de résultats : toutes, y compris celles qui ne sont pas significatives. Bonferroni et Holm limitent le risque d'une seule fausse alarme ; Benjamini et Hochberg limitent la part moyenne de fausses découvertes. Le calcul se fait dans votre navigateur : rien n'est envoyé ni enregistré.",
    "levier": "Déplacez le point rouge. En trait ambre, la droite des moindres carrés avec lui ; en tirets, la droite sans lui ; en trait sarcelle, la droite de Theil et Sen, qui résiste. Éloignez-le vers la droite : son résidu reste modéré alors que son influence devient énorme.",
    "diagnostic": "Collez deux colonnes copiées d'un tableur, ou tapez vos nombres. La virgule décimale est acceptée quand les colonnes sont séparées par un espace, une tabulation ou un point-virgule. En trait ambre, les moindres carrés ; en trait sarcelle, la droite résistante. Le calcul se fait dans votre navigateur : rien n'est envoyé ni enregistré. Au départ : les cinq points du calcul à la main.",
    "erreur": "Deux mille observations simulées, avec les mêmes tirages à chaque réglage ; les 200 premières sont dessinées. En tirets, la vraie droite, de pente 1. En trait plein, la droite estimée avec la variable mal mesurée. Augmentez l'erreur, puis le nombre d'observations : le biais reste.",
    "sensibilite": "Quelle force devrait avoir une variable oubliée pour changer votre conclusion ? Entrez un résultat de régression, avec une virgule ou un point. Au départ : l'écart « cantine gratuite » du chapitre, à note de lecture égale. Dans la zone colorée, le signe de la pente changerait. Le point sur la courbe est la valeur de robustesse ; le point isolé est la variable que vous supposez.",
    "grappes": "Un programme sans aucun effet est attribué à des groupes entiers. Un bon test à 5 % (trait rouge) ne devrait se tromper que dans 5 % des cas. Augmentez la ressemblance, puis la taille des groupes. Essayez enfin très peu de groupes traités : même le test par grappes se trompe. 4 000 expériences simulées à chaque réglage.",
    "enquete": "Combien valent vos observations ? Entrez la taille de votre enquête, avec une virgule ou un point. La courbe montre la part de l'échantillon qui reste utile, selon la taille des groupes. Le calcul suit la formule (5.3), pour une moyenne et des groupes de même taille.",
    "poids": "Revenus réels des 235 ménages d'Engel. On suppose que la variance de l'erreur est proportionnelle à une puissance du revenu : 0 pour une variance constante, 2 pour un écart-type proportionnel au revenu. La courbe donne, par la formule exacte, la précision obtenue selon la puissance que vous supposez. Au-delà de 200 %, le point reste en haut de la figure.",
    "memoire": "Une variable explicative et une erreur, toutes deux avec la même mémoire, mais sans aucun lien entre elles. La vraie pente est nulle : un bon test à 5 % ne devrait se tromper que dans 5 % des cas. Augmentez la mémoire, puis le nombre de retards corrigés.",
    "dispersion": "Revenus réels des ménages d'Engel, dépenses simulées avec une vraie pente de 0,5. À 0, la dispersion est constante. Au-dessus de 0, elle augmente avec le revenu ; en dessous, elle diminue. La zone colorée contient environ 95 % des ménages. Comparez les deux derniers nombres à 95 %.",
    "colineaire": "Trois cents échantillons simulés, avec les mêmes tirages au sort pour tous les réglages. Les vrais effets sont 2 et 3, l'erreur a une variance de 16 et les deux variables une variance de 1. L'ellipse contient 95 % des estimations en moyenne. Augmentez la corrélation : le nuage s'étire le long de la droite où la somme des effets vaut 5. Augmentez ensuite le nombre d'observations.",
    "prevision": "175 pays en 2019, Penn World Table 10.01, en milliers de dollars par habitant. La bande contient 95 % des pays si le modèle est juste. Changez de forme, puis déplacez le PIB du pays à prévoir vers les valeurs faibles, et vers les valeurs fortes.",
    "groupes": "144 pays en 2019, Penn World Table 10.01. En ambre, les 41 pays d'Afrique. Choisissez un modèle : une seule droite, deux droites parallèles, ou deux droites libres. La somme des carrés des résidus diminue toujours quand le modèle s'enrichit ; la question est de savoir si elle diminue assez.",
    "student": "Entrez vos propres nombres, avec une virgule ou un point. Au départ : l'effet du capital humain dans 144 pays, avec l'écart-type classique. Remplacez 0,175 par 0,263, l'écart-type robuste, et regardez la conclusion changer. La statistique est tracée au bord du cadre si elle dépasse 6.",
    "fisher": "SCR : somme des carrés des résidus. Au départ : le test de la publicité pour les cinq magasins du calcul à la main. Pour tester les deux coefficients à la fois, entrez 36, 10, 2 et 2.",
    "couverture": "Chaque trait est l'intervalle calculé sur un échantillon simulé de loi normale. La vraie valeur ne bouge pas ; ce sont les intervalles qui changent. En rouge, ceux qui la manquent.",
}
NOM_DEMO = {"regression": "D-REG-INT-01", "regles": "D-REG-INT-02", "student": "D-REG-INT-03", "groupes": "D-REG-INT-06", "prevision": "D-REG-INT-07", "colineaire": "D-DIA-INT-01", "dispersion": "D-DIA-INT-02", "memoire": "D-DIA-INT-03", "poids": "D-DIA-INT-04", "grappes": "D-DIA-INT-05", "enquete": "D-DIA-INT-06", "erreur": "D-DIA-INT-07", "sensibilite": "D-DIA-INT-08", "levier": "D-DIA-INT-09", "diagnostic": "D-DIA-INT-10", "recherche": "D-DIA-INT-11", "multiples": "D-DIA-INT-12", "marche": "D-END-INT-01", "sens": "D-END-INT-02", "instrument": "D-END-INT-03", "exclusion": "D-END-INT-04", "etapes": "D-END-INT-05", "combiner": "D-END-INT-06", "faible": "D-END-INT-07", "robuste": "D-END-INT-08", "hausman": "D-END-INT-09", "accord": "D-END-INT-10", "taxe": "D-END-INT-11", "depense": "D-END-INT-12", "gain": "D-END-INT-13", "klein": "D-END-INT-14", "types": "D-END-INT-15", "rebelles": "D-END-INT-16", "histoires": "F-UNI-INT-02", "nonsens": "F-UNI-INT-03", "signature": "F-UNI-INT-04", "barres": "F-UNI-INT-05", "choc": "F-UNI-INT-06", "attente": "F-UNI-INT-07", "saison": "F-UNI-INT-08", "ramadan": "F-UNI-INT-09", "puissance": "F-UNI-INT-10", "verdict": "F-UNI-INT-11", "rupture": "F-UNI-INT-12", "saut": "F-UNI-INT-13", "onde": "F-UNI-INT-14", "annee": "F-UNI-INT-15", "reservoir": "F-UNI-INT-16", "fraction": "F-UNI-INT-17", "anatomie": "E-STA-INT-01", "comparaisons": "E-STA-INT-02", "ecartpays": "E-STA-INT-03", "trompeur": "E-STA-INT-04", "glisser": "E-STA-INT-05", "signalbruit": "E-STA-INT-06", "reglage": "E-STA-INT-07", "verszero": "E-STA-INT-08", "deuxpentes": "E-STA-INT-09", "ecartvisible": "E-STA-INT-10", "grilles": "E-STA-INT-11", "hasard": "E-STA-INT-12", "rapprocher": "E-STA-INT-13", "prevoir": "E-STA-INT-14", "horscadre": "G-BIN-INT-01", "profil": "G-BIN-INT-02", "sommet": "G-BIN-INT-03", "cotes": "G-BIN-INT-04", "effetmoyen": "G-BIN-INT-05", "seuilcout": "G-BIN-INT-06", "troisniveaux": "G-BIN-INT-07", "echelle": "G-BIN-INT-08", "busbleu": "G-BIN-INT-09", "trainrapide": "G-BIN-INT-10", "prixtemps": "G-BIN-INT-11", "nbtirages": "G-BIN-INT-12", "surdispersion": "G-BIN-INT-13", "partenaires": "G-BIN-INT-14", "deuxreponses": "G-BIN-INT-15", "causechoisie": "G-BIN-INT-16", "wilayaspme": "G-BIN-INT-17", "quatreformes": "H-CAU-INT-01", "semblables": "H-CAU-INT-02", "hasardtirage": "H-CAU-INT-03", "exageration": "H-CAU-INT-04", "poidsscore": "H-CAU-INT-05", "doublerobuste": "H-CAU-INT-06", "tendances": "H-CAU-INT-07", "fausseslois": "H-CAU-INT-08", "interdite": "H-CAU-INT-09", "carrepoids": "H-CAU-INT-10", "troisgroupes": "H-CAU-INT-11", "secousses": "H-CAU-INT-12", "fenetreseuil": "H-CAU-INT-13", "tricheurs": "H-CAU-INT-14", "jumeau": "H-CAU-INT-15", "surajustement": "H-CAU-INT-16", "exposer": "H-CAU-INT-17", "fauxchocs": "H-CAU-INT-18", "valeure": "H-CAU-INT-19", "truquees": "H-CAU-INT-20", "pertes": "D-EST-INT-01", "newtonpas": "D-EST-INT-02", "vraisemblable": "D-EST-INT-03", "colline": "D-EST-INT-04", "troismesures": "D-EST-INT-05", "ecritures": "D-EST-INT-06", "croyance": "D-EST-INT-07", "moyennesurvit": "D-EST-INT-08", "deuxsources": "D-EST-INT-09", "poidsgmm": "D-EST-INT-10", "courbeces": "D-EST-INT-11", "vallees": "D-EST-INT-12", "deuxprix": "D-EST-INT-13", "eventailengel": "D-EST-INT-14", "unmenage": "D-EST-INT-15", "quatremondes": "D-EST-INT-16", "vardeux": "F-MUL-INT-01", "surprises": "F-MUL-INT-02", "causecachee": "F-MUL-INT-03", "detour": "F-MUL-INT-04", "rotation": "F-MUL-INT-05", "curseurcause": "F-MUL-INT-06", "prixprudence": "F-MUL-INT-07", "retardoublie": "F-MUL-INT-08", "promeneurs": "F-MUL-INT-09", "cordetendue": "F-MUL-INT-10", "troispromeneurs": "F-MUL-INT-11", "compter": "F-MUL-INT-12", "bornesf": "F-MUL-INT-13", "longterme": "F-MUL-INT-14", "escaliers": "F-MUL-INT-15", "deuxsens": "F-MUL-INT-16", "melange": "F-MUL-INT-17", "serrer": "F-MUL-INT-18", "fisher": "D-REG-INT-04", "couverture": "D-REG-INT-05", "normale": "B-PRO-INT-01", "gradient": "A-OPT-INT-01", "ar1": "F-UNI-INT-01"}


# ------------------------------------------------------------ motifs : une figure exacte par discipline
def motif(nom):
    tr = lambda L, c="t": f'<path class="{c}" d="' + "".join(("L" if k else "M") + f"{x:.1f} {y:.1f}" for k, (x, y) in enumerate(L)) + '"/>'
    pt = lambda x, y, r=4, c="f": f'<circle class="{c}" cx="{x:.1f}" cy="{y:.1f}" r="{r}"/>'
    if nom == "matrice":
        A, B2 = [[5, 30], [30, 220]], [["b₀"], ["b₁"]]
        s = '<path class="t" d="M34 30H24V130H34M126 30H136V130H126M166 30H156V130H166M196 30H206V130H196M246 30H236V130H246M290 30H300V130H290"/>'
        for (x, y, v) in [(52, 66, 5), (102, 66, 30), (52, 110, 30), (102, 110, 220), (181, 66, "b₀"), (181, 110, "b₁"), (268, 66, 20), (268, 110, 144)]:
            s += f'<text x="{x}" y="{y}" text-anchor="middle" style="font-size:21px">{v}</text>'
        s += '<text x="221" y="88" text-anchor="middle" style="font-size:21px">=</text>'
    elif nom == "densites":
        f = lambda x, m, e: math.exp(-(x - m) ** 2 / (2 * e * e)) / (e * math.sqrt(2 * math.pi))
        s = "".join(tr([(k * 3.2, 140 - 165 * f(-4 + k * .1, m, e)) for k in range(101)], c) for m, e, c in ((-1, .6, "a"), (0, 1, "t"), (2, 1.5, "g"))) + '<path class="g" d="M0 140H320"/>'
    elif nom == "marche":
        s = '<path class="g" d="M30 10V140H305"/>' + tr([(45 + k * 2.4, 25 + k) for k in range(100)], "t") + tr([(45 + k * 2.4, 125 - k) for k in range(100)], "a") + pt(45 + 50 * 2.4, 75, 6)
        s += '<path class="g" stroke-dasharray="4 4" d="M165 75V140M30 75H165"/><text x="290" y="32">O</text><text x="290" y="120">D</text>'
    elif nom == "regression":
        X, Y = [2, 4, 6, 8, 10], [2, 3, 3, 5, 7]
        px, py = lambda x: 20 + x * 26, lambda y: 145 - y * 18
        s = '<path class="g" d="M20 5V145H310"/>' + tr([(px(0), py(.4)), (px(11), py(7))], "a") + "".join(f'<path class="r" d="M{px(x)} {py(y):.1f}V{py(.4 + .6 * x):.1f}"/>' + pt(px(x), py(y), 5) for x, y in zip(X, Y))
    elif nom == "reseau":
        C = [[(40, y) for y in (35, 80, 125)], [(125, y) for y in (20, 60, 100, 140)], [(210, y) for y in (45, 80, 115)], [(290, 80)]]
        s = "".join(f'<path class="g" d="M{a[0]} {a[1]}L{b[0]} {b[1]}"/>' for u, v in zip(C, C[1:]) for a in u for b in v) + "".join(pt(x, y, 8) for c in C for x, y in c)
    elif nom == "langages":
        s = "".join(f'<text x="22" y="{y}" style="font:500 15px var(--mono)">{E(t)}</text>' for y, t in ((38, "R       0.4851784236"), (78, "Python  0.4851784236"), (118, "Julia   0.4851784236"))) + '<path class="g" d="M22 52H300M22 92H300M22 132H300"/>'
    elif nom == "serie":
        s = tr([(k * 3.2, 118 - .62 * k - 17 * math.sin(2 * math.pi * k / 20)) for k in range(101)], "t") + tr([(0, 118), (320, 56)], "a") + '<path class="g" d="M0 145H320"/>'
    elif nom == "montecarlo":
        n, p = 20, .5
        L = [math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(3, 18)]
        s = "".join(f'<rect class="f" fill-opacity=".45" x="{12 + k * 20}" y="{142 - v * 690:.1f}" width="17" height="{v * 690:.1f}"/>' for k, v in enumerate(L))
        s += tr([(20.5 + (x - 3) * 20, 142 - 690 * math.exp(-(x - 10) ** 2 / 10) / math.sqrt(10 * math.pi)) for x in [2.7 + .15 * k for k in range(98)]], "a")
    else:   # frise
        s = '<path class="t" d="M5 85H315"/>'
        for k, (a, t) in enumerate(((1927, "Working"), (1944, "Haavelmo"), (1963, "Lovell"), (1980, "Sims"), (2018, "ML causal"))):
            x = 25 + (a - 1927) / 91 * 262
            s += pt(x, 85, 6) + f'<text x="{x:.0f}" y="{62 if k % 2 == 0 else 116}" text-anchor="middle" style="font-size:14px">{t}</text><text x="{x:.0f}" y="{44 if k % 2 == 0 else 133}" text-anchor="middle" style="font-size:13px">{a}</text>'
    return f'<svg class="motif" viewBox="0 0 320 155" aria-hidden="true" focusable="false">{s}</svg>'


# ------------------------------------------------------------ pages
def sections():
    for k, s in S.items():
        vols = [i for i in V if i[0] in s["bibliotheques"]]
        L = de_section(k)
        h = f'<nav class="fil" aria-label="Fil d\'Ariane"><a href="../index.html">Accueil</a> › <a href="index.html">Domaines</a> › {E(s["titre"])}</nav>'
        h += f'<header class="section-tete"><div><titre-page>{icone(s["icone"])}{E(s["titre"])}</titre-page><p class="chapeau">{E(s["description"])}</p></div>{motif(s["motif"])}</header>'
        t = f'---\npagetitle: "{s["titre"]} | ECONOMETRICS"\ndescription: "{s["bref"]}"\nsidebar: false\ntoc: false\npage-layout: full\n---\n\n{NOTE}\n' + brut(h)
        t += "\n## Ce que vous saurez faire\n\n" + "\n".join(f"- {o}." for o in s["objectifs"]) + f"\n\n**Prérequis.** {s['prerequis']}\n"
        t += "\n## Les thèmes\n\n" + brut('<ul class="themes">' + "".join(
            f"<li><h3>{E(nom)}</h3><ul>" + "".join(
                f'<li><span class="cote">{i}</span><a href="{url_vol(i, "../")}">{E(V[i]["titre"])}</a> <span class="etat">({etat_volume(i, i in actifs, nch(i))})</span></li>' for i in v) + "</ul></li>"
            for nom, v in s["themes"]) + "</ul>")
        docs, med = [r for r in L if T[r["type"]]["groupe"] != "medias"], [r for r in L if T[r["type"]]["groupe"] == "medias"]
        t += "\n## Disponible maintenant\n\n"
        t += brut(liste_ressources(docs, "../")) if docs else "Aucun manuel ni diaporama n'est encore publié dans cette section.\n"
        her = [x for x in H if any(v[0] in s["bibliotheques"] for v in x["volumes"])]
        if her:
            t += "\nEn attendant les volumes de cette bibliothèque, ces documents de cours traitent déjà une partie du sujet :\n\n" + "\n".join(f"- [{x['titre']}]({x['url']}), {x['pages']} pages, site `{x['site']}`" for x in her) + "\n"
        if "demo" in s:
            t += "\n## À manipuler\n\n" + brut(figure_demo(s["demo"], LEG[s["demo"]]) + '<script>window.ENGEL=window.ENGEL||[]</script><script src="../commun/web/js/engel.js"></script><script src="../commun/web/js/demos.js"></script>')
        elif med:
            t += "\n## Animations et illustrations\n\n" + brut(liste_ressources(med, "../"))
        t += "\n## Exercices\n\n" + ("Les exercices corrigés sont dans les chapitres publiés : " + ", ".join(f"[chapitre {c} de {v}](../{u}#sec-{c:02d}-exercices)" for (v, c), u in publies().items() if v[0] == "D") + ".\n" if k == "econometrie" else "Chaque chapitre publié contiendra des exercices d'application et avancés, avec leurs corrigés.\n")
        cles = sorted({c for r in L for c in r["bibliographie"]})
        if cles:
            t += "\n## Références citées\n\n" + "\n".join(f"- @{c}" for c in cles) + "\n"
        t += "\n## Continuer\n\n" + brut('<ul class="grille">' + "".join(carte(x, "../", court=True) for x in s["liees"]) + "</ul>")
        if cles:
            t += "\n## Bibliographie détaillée\n\n::: {#refs}\n:::\n"
        ecrire(f"sections/{k}.qmd", t)
    ecrire("sections/index.qmd", f'---\ntitle: "Les domaines"\nsubtitle: "Neuf domaines du savoir, reliés par leurs prérequis."\nsidebar: false\ntoc: false\npage-layout: full\n---\n\n{NOTE}\n' + brut(('<ul class="grille">' + "".join(carte(k, "../") for k in S) + "</ul>").replace("<h3>", "<h2>").replace("</h3>", "</h2>")))


def carte(k, d="", court=False):
    s = S[k]
    n, c = sum(1 for i in V if i[0] in s["bibliotheques"]), len(de_section(k))
    bas = "" if court else f'<div class="bas">{n} volume{"s" if n > 1 else ""} prévu{"s" if n > 1 else ""}' + (f", {c} ressource{'s' if c > 1 else ''} publiée{'s' if c > 1 else ''}" if c else "") + "</div>"
    ic = icone(s["icone"]).replace('class="icone"', 'class="icone-carte"')
    return f'<li class="carte">{ic}<h3><a href="{d}sections/{k}.html">{E(s["titre"])}</a></h3><p>{E(s["bref"])}</p>{bas}</li>'


def accueil():
    ecrire("commun/web/js/engel.js", "/* 235 ménages, Koenker et Bassett (1982) : [revenu, dépense alimentaire], francs belges. Produit depuis manuels/d-reg/donnees/engel.csv. */\nwindow.ENGEL=" + json.dumps(P, separators=(",", ":")) + ";")
    ecrire("commun/web/_heros.qmd", NOTE + brut(f'''<div class="heros pleine-largeur"><div class="deux">
<div><titre-page>ECONOMETRICS</titre-page><p class="devise">Comprendre, mesurer, modéliser et prévoir les phénomènes économiques.</p>
<p class="intro">Une bibliothèque ouverte, en français, des premiers cours de licence à la recherche. Chaque résultat y est démontré, calculé à la main, vérifié en R, Python et Julia, puis appliqué à des données réelles.</p>
<div class="actions"><a class="bouton" href="sections/econometrie.html">Explorer l'économétrie {icone("arrow-right")}</a><a class="bouton second" href="catalogue.html">Chercher une ressource</a><a class="bouton second" href="sections/programmation.html">Programmer</a><a class="bouton second" href="sections/recherche.html">Recherche et innovation</a></div></div>
{figure_demo("regression", LEG["regression"], auto=True)}
</div></div>'''))
    ecrire("commun/web/_domaines.qmd", NOTE + brut('<ul class="grille">' + "".join(carte(k) for k in S) + "</ul>"))
    ecrire("commun/web/_a-lire.qmd", NOTE + brut(rayon()))
    ecrire("commun/web/_progression.qmd", NOTE + brut('<ol class="progression">' + "".join(
        f'<li><h3><a href="parcours.html#{n.lower()}">{E(x["nom"])}</a></h3><p>{E(x["bref"])}</p></li>' for n, x in N.items()) + "</ol>"))
    L = [r for _, _, r in sorted(((r["mise_a_jour"], k, r) for k, r in enumerate(R.values())), key=lambda x: x[:2], reverse=True)]
    blocs = [("Manuels", ("MAN", "DOS")), ("Présentations", ("BEA",)), ("Code et carnets", ("COD", "CAR")), ("Animations et illustrations", ("INT", "ANI", "VID"))]
    ecrire("commun/web/_recents.qmd", NOTE + brut('<div class="duo">' + "".join(
        f"<div><h3>{t}</h3>{liste_ressources(x[:4])}</div>" for t, ty in blocs if (x := [r for r in L if r["type"] in ty])) + "</div>"))


def barre(faits, n):
    return f'<div class="avancement" role="img" aria-label="{len(faits)} chapitre{"s" if len(faits) > 1 else ""} rédigé{"s" if len(faits) > 1 else ""} sur {n}">' + "".join(f'<i class="{"fait" if k in faits else ""}"></i>' for k in range(1, n + 1)) + "</div>"


def rayon(d=""):
    """Accueil : une ligne par volume commencé, puis le dernier chapitre écrit."""
    pub, h = publies(), ""
    for vol in dict.fromkeys(v for v, _ in pub):
        faits = [k for v, k in pub if v == vol]
        rev = (racine / f"manuels/{vol.lower()}/revision/_fiches.qmd").exists()
        h += (f'<li><p class="cote">{vol}</p><h3><a href="{d}lecture/{vol.lower()}/index.html">{E(V[vol]["titre"])}</a></h3>{barre(faits, nch(vol))}'
              f'<p class="compte">{len(faits)} chapitre{"s" if len(faits) > 1 else ""} sur {nch(vol)}, niveau {" et ".join(V[vol]["niveaux"])}</p>'
              f'<p class="liens"><a href="{d}lecture/{pathlib.Path(vol.lower()) / pathlib.Path(pub[vol, faits[0]]).name}">Commencer</a><a href="{d}telechargements/{vol}-MAN.pdf">Manuel PDF</a>'
              + (f'<a href="{d}lecture/{vol.lower()}/revision.html">Fiches de révision</a>' if rev else "") + "</p></li>")
    vol = list(LEC)[-1]; k = int(list(LEC[vol])[-1])
    return (f'<ul class="en-lecture">{h}</ul><p class="dernier"><span>Dernier chapitre écrit</span><a href="{d}{pub[vol, k]}">{E(V[vol]["chapitres"][k - 1])}</a><span>{E(LEC[vol][str(k)]["question"])}</span></p>'
            f'<div class="actions"><a class="bouton second" href="{d}lecture/index.html">Tous les chapitres à lire</a></div>')


def sommaire(vol, d="", court=False):
    """Liste des chapitres d'un volume ; ceux qui sont rédigés portent un lien et leur question."""
    pub, li = publies(), ""
    for k, c in enumerate(V[vol]["chapitres"], 1):
        u = pub.get((vol, k))
        if u:
            li += f'<li class="ecrit"><h3><a href="{d}{u}">{E(c)}</a></h3><p>{E(LEC[vol][str(k)]["question"])}</p></li>'
        elif not court:
            li += f'<li><h3>{E(c)}</h3><p>Prévu.</p></li>'
    return f'<ol class="sommaire">{li}</ol>'


def quiz(cle, suf=""):
    """Questions d'un chapitre. Sans JavaScript, les réponses se lisent dans un bloc repliable."""
    m = lambda t: re.sub(r"\$([^$]+)\$", r'<span class="math inline">\\(\1\\)</span>', E(re.sub(r" (?=[?!:;%»])|(?<=«) ", "\u00a0", t), quote=False))
    Q, s, rep = QUIZ[cle]["q"], "", ""
    for i, q in enumerate(Q, 1):
        if not 1 <= q["bonne"] <= len(q["choix"]):
            raise SystemExit(f"registre/quiz.toml : {cle}, question {i}, rang de la bonne réponse incorrect.")
        if any(not re.sub(r"\$[^$]+\$", "", c).strip() for c in q["choix"]):
            raise SystemExit(f"registre/quiz.toml : {cle}, question {i}, une réponse n'a aucun mot (illisible pour un lecteur d'écran).")
        s += (f'<fieldset data-bonne="{q["bonne"]}"><legend>{i}. {m(q["question"])}</legend>'
              + "".join(f'<label><input type="radio" name="quiz{suf}-{i}" value="{k}"> <span>{m(c)}</span></label>' for k, c in enumerate(q["choix"], 1))
              + f'<div class="retour" role="status"></div></fieldset>')
        rep += f'<li><strong>{m(q["choix"][q["bonne"]-1])}.</strong> <span class="pourquoi">{m(q["explication"])}</span></li>'
    return f'<form class="quiz">{s}<p class="score" role="status"></p><details class="reponses"><summary>Voir toutes les réponses</summary><ol>{rep}</ol></details></form>'


SCRIPTS = '<script src="{0}commun/web/js/engel.js"></script><script src="{0}commun/web/js/pays.js"></script><script src="{0}commun/web/js/conso.js"></script><script src="{0}commun/web/js/demos.js"></script>'


def contenu(vol, k, dos, stem, x):
    """Ligne « dans ce chapitre » : durée approximative (100 mots par minute, formules et tableaux compris, sans les codes ni les exercices) et contenu compté dans la source."""
    s = (racine / f"manuels/{dos}/chapitres/_{stem}.qmd").read_text(encoding="utf-8")
    s = re.sub(r"```\{=latex\}.*?```", "", s, flags=re.S)
    lu = re.sub(r"\n## Exercices.*?(?=\n## Synthèse|\Z)", "", s, flags=re.S)
    duree = max(10, 5 * round(len(re.findall(r"\w{2,}", lu)) / 100 / 5))
    nb = lambda n, un, des: [f"{n} {un if n == 1 else des}"] if n else []
    fig = x.get("figure", [])
    L = (nb(len(re.findall(r"^:::+ \{#exr-", s, re.M)), "exercice corrigé", "exercices corrigés") + nb(1 if isinstance(fig, str) else len(fig), "figure à manipuler", "figures à manipuler")
         + nb(len(QUIZ.get(f"{vol}.{k}", {}).get("q", [])), "question de quiz", "questions de quiz"))
    return f'<div class="supports prealable"><span>Dans ce chapitre :</span><ul><li>environ {duree} minutes de lecture, sans les exercices</li>' + "".join(f"<li>{e}</li>" for e in L) + "</ul></div>"


def lecture():
    pub = publies()
    t = f'---\ntitle: "Lire en ligne"\nsubtitle: "Tous les chapitres écrits, volume par volume, dans l\'ordre d\'apprentissage."\nsidebar: false\n---\n\n{NOTE}\n'
    for vol in dict.fromkeys(v for v, _ in pub):
        t += f"## {V[vol]['titre']} {{#{vol.lower()}}}\n\n" + brut(barre([k for w, k in pub if w == vol], nch(vol)) + sommaire(vol, "../", court=True)) + f"\n[Page du volume {vol}]({vol.lower()}/index.qmd)\n\n"
    ecrire("lecture/index.qmd", t)
    for vol in dict.fromkeys(v for v, _ in pub):
        v, man, dos = V[vol], f"{vol}-MAN", vol.lower()
        faits = [k for w, k in pub if w == vol]
        rev = (racine / f"manuels/{dos}/revision/_fiches.qmd").exists()
        for k in faits:
            stem, x = pathlib.Path(pub[vol, k]).stem, LEC.get(vol, {}).get(str(k))
            if not x:
                raise SystemExit(f"registre/lecture.toml : il manque [{vol}.{k}] avec sa question.")
            bea = f"{vol}-BEA-{k:02d}"
            sous = f"[{v['titre']}](index.qmd), chapitre {k} sur {len(v['chapitres'])}. Première version, en attente de relecture."
            t = f'---\ntitle: "{v["chapitres"][k-1]}"\nsubtitle: "{sous}"\ndescription: "{x["question"]}"\nsidebar: false\n---\n\n{NOTE}\n'
            t += brut('<div class="supports"><span>Pour ce chapitre :</span><ul>' + f'<li><a href="../../telechargements/{man}.pdf">manuel PDF</a></li>'
                      + (f'<li><a href="../../telechargements/{bea}-clair.pdf">Beamer clair</a></li><li><a href="../../telechargements/{bea}-sombre.pdf">Beamer sombre</a></li>' if bea in R else "")
                      + "".join(f'<li><a href="{E(u)}">carnet {E(a)}</a></li>' for a, u in R.get(f"{vol}-CAR-{k:02d}", {"liens": {}})["liens"].items()) + "</ul></div>")
            if rev:
                t = t.replace("</ul></div>", f'<li><a href="revision.html#fiche-{k:02d}">fiche de révision</a></li></ul></div>', 1)
            t += brut(contenu(vol, k, dos, stem, x))
            if x.get("avant"):
                cles = [(w, int(n)) for w, n in (c.rsplit(".", 1) for c in x["avant"])]
                if any(c not in pub or c == (vol, k) for c in cles):
                    raise SystemExit(f"registre/lecture.toml : [{vol}.{k}], « avant » cite un chapitre qui n'est pas publié.")
                t += brut('<div class="supports prealable"><span>À avoir lu :</span><ul>' + "".join(f'<li><a href="../{w.lower()}/{pathlib.Path(pub[w, n]).name}">{E(V[w]["chapitres"][n - 1])}</a> <span>({w}, chapitre {n})</span></li>' for w, n in cles) + "</ul></div>")
            t += f"\n{{{{< include ../../manuels/{dos}/chapitres/_{stem}.qmd >}}}}\n\n"
            if f"{vol}.{k}" in QUIZ:
                t += f"## Vérifiez vos acquis {{#sec-{k:02d}-quiz}}\n\nQuatre questions, une seule bonne réponse à chaque fois. Rien n'est enregistré ni envoyé.\n\n" + brut(quiz(f"{vol}.{k}")) + "\n"
            if "figure" in x:
                L = x["figure"] if isinstance(x["figure"], list) else [x["figure"]]
                t += f"## À manipuler {{#sec-{k:02d}-figure}}\n\n"
                for q in L:
                    t += (f"### {R[NOM_DEMO[q]]['titre']}\n\n" if len(L) > 1 else "") + brut(figure_demo(q, LEG[q])) + "\n"
                t += brut(SCRIPTS.format("../../")) + "\n"
            r, titre = R[man], v["chapitres"][k - 1]
            ad = f"https://kebhic.github.io/econometrics/{pub[vol, k]}"
            t += "## Citer ce chapitre\n\n" + brut(f'<div class="citer"><p>Kebieche, H. ({r["mise_a_jour"]:%Y}). {E(titre)}. Dans <cite>{E(v["titre"])}</cite> ({vol}, chapitre {k}, version {r["version"]}). Bibliothèque ECONOMETRICS, Université de Béjaïa. <a href="{ad}">{ad}</a></p>'
                      f'<details><summary>Entrée BibTeX</summary><pre><code>' + E(f"@incollection{{kebieche_{dos.replace('-', '')}_{k:02d},\n  author    = {{Kebieche, Hicham}},\n  title     = {{{titre}}},\n  booktitle = {{{v['titre']}}},\n  chapter   = {{{k}}},\n  publisher = {{Bibliothèque ECONOMETRICS, Université de Béjaïa}},\n  year      = {{{r['mise_a_jour']:%Y}}},\n  note      = {{Version {r['version']}, première version non relue}},\n  url       = {{{ad}}}\n}}", quote=False)
                      + "</code></pre></details></div>") + "\n"
            voisins = "".join(f'<a class="{c}" href="{pathlib.Path(pub[vol, n]).name}"><span>{a}</span>{E(v["chapitres"][n-1])}</a>' if n in faits else ""
                              for n, a, c in ((k - 1, "Chapitre précédent", "avant"), (k + 1, "Chapitre suivant", "apres")))
            if k == len(v["chapitres"]):
                suite = next((w for w, c in pub if vol in V[w]["prerequis"] and c == 1), None)
                if suite:
                    voisins += f'<a class="apres" href="../{suite.lower()}/index.html"><span>Volume suivant</span>{E(V[suite]["titre"])}</a>'
            t += "## Références {.unnumbered}\n\n::: {#refs}\n:::\n\n" + brut(f'<nav class="voisins" aria-label="Chapitres voisins">{voisins}<a class="tout" href="index.html">Sommaire du volume</a></nav><script src="../../commun/web/js/lecture.js"></script><script src="../../commun/web/js/reprise.js"></script>')
            ecrire(f"lecture/{dos}/{stem}.qmd", t)
        n, N2 = len(faits), len(v["chapitres"])
        t = f'---\npagetitle: "{v["titre"]} | ECONOMETRICS"\ntoc: false\nsidebar: false\nbody-classes: volume\n---\n\n{NOTE}\n'
        t += brut(f'<nav class="fil" aria-label="Fil d\'Ariane"><a href="../../index.html">Accueil</a> › <a href="../../sections/{section_de[vol[0]]}.html">{E(S[section_de[vol[0]]]["titre"])}</a> › {vol}</nav>'
                  f'<titre-page>{E(v["titre"])}</titre-page><p class="chapeau">{n} chapitre{"s" if n > 1 else ""} rédigé{"s" if n > 1 else ""} sur {N2}, en première version. Chaque chapitre part d\'une question économique, démontre, calcule à la main, puis vérifie sur des données réelles.</p>'
                  + barre(faits, N2) +
                  f'<div class="actions"><a class="bouton" href="{pathlib.Path(pub[vol, faits[0]]).name}">Commencer la lecture {icone("arrow-right")}</a><a class="bouton second" href="../../telechargements/{man}.pdf">Manuel PDF</a>' + ('<a class="bouton second" href="revision.html">Fiches de révision</a>' if rev else "") + ('<a class="bouton second" href="quiz.html">Quiz du volume</a>' if any(f"{vol}.{k}" in QUIZ for k in faits) else "") + "</div>")
        if (racine / f"manuels/{dos}/_guide.qmd").exists():
            t += f"\n## Quel chapitre pour votre problème ?\n\n{{{{< include ../../manuels/{dos}/_guide.qmd >}}}}\n"
        if (outil := racine / f"manuels/{dos}/_outil3.html").exists():   # guide de choix d'un volume, facultatif, placé en premier
            o = outil.read_text(encoding="utf-8")
            t += "\n## " + re.match(r"<!-- titre : (.+?) -->", o)[1] + "\n\n" + brut(o)
        if (outil := racine / f"manuels/{dos}/_outil.html").exists():
            o = outil.read_text(encoding="utf-8")
            t += "\n## " + (m[1] if (m := re.match(r"<!-- titre : (.+?) -->", o)) else "Quel écart-type choisir ?") + "\n\n" + brut(o + '<script src="../../commun/web/js/lecture.js"></script>')
        if (outil := racine / f"manuels/{dos}/_outil2.html").exists():   # second outil d'un volume, facultatif
            o = outil.read_text(encoding="utf-8")
            t += "\n## " + re.match(r"<!-- titre : (.+?) -->", o)[1] + "\n\n" + brut(o)
        for outil in sorted((o for o in (racine / f"manuels/{dos}").glob("_outil*.html") if int(re.sub(r"\D", "", o.name) or 0) > 3), key=lambda o: int(re.sub(r"\D", "", o.name))):   # autres outils d'un volume, facultatifs, dans l'ordre des numéros
            o = outil.read_text(encoding="utf-8")
            t += "\n## " + re.match(r"<!-- titre : (.+?) -->", o)[1] + "\n\n" + brut(o)
        t += "\n## Les chapitres\n\n" + brut(sommaire(vol, "../../"))
        t += "\n## Avant de commencer\n\n" + "Ce volume demande : " + ", ".join(f"[{p}, {V[p]['titre']}](../../{url_vol(p)})" for p in v["prerequis"]) + ".\n"
        t += "\n## Présentations, codes et carnets\n\n" + brut(liste_ressources([r for r in R.values() if r["volume"] == vol and r["type"] != "MAN"], "../../"))
        ecrire(f"lecture/{dos}/index.qmd", t)
        cles = [k for k in faits if f"{vol}.{k}" in QUIZ]
        if cles:
            q = sum(len(QUIZ[f"{vol}.{k}"]["q"]) for k in cles)
            ecrire(f"lecture/{dos}/quiz.qmd", f'---\ntitle: "Quiz du volume"\nsubtitle: "[{v["titre"]}](index.qmd). {q} questions, chapitre par chapitre. Une seule bonne réponse à chaque fois."\ndescription-meta: "Quiz du volume {v["titre"]} : {q} questions avec leurs explications."\nsidebar: false\nbody-classes: lecture\n---\n\n{NOTE}\nSeul le premier essai compte. Rien n\'est enregistré ni envoyé.\n\n'
                   + "".join(f"## {k}. {v['chapitres'][k - 1]} {{#quiz-{k:02d}}}\n\n[Relire le chapitre]({pathlib.Path(pub[vol, k]).stem}.qmd)\n\n" + brut(quiz(f"{vol}.{k}", f"-{k}")) + "\n" for k in cles)
                   + brut('<script src="../../commun/web/js/lecture.js"></script>'))
        if rev:
            ecrire(f"lecture/{dos}/revision.qmd", f'---\ntitle: "Fiches de révision"\nsubtitle: "[{v["titre"]}](index.qmd). Une page par chapitre : la question, les formules, un exemple, le piège."\ndescription-meta: "Fiches de révision du volume {v["titre"]}, une page par chapitre."\nsidebar: false\nbody-classes: lecture revision\n---\n\n{NOTE}\n'
                   + brut(f'<div class="actions"><a class="bouton" href="../../telechargements/{vol}-FIC-01.pdf">Les fiches en PDF, à imprimer</a><a class="bouton second" href="index.html">Sommaire du volume</a></div>')
                   + f"\n{{{{< include ../../manuels/{dos}/revision/_fiches.qmd >}}}}\n")


def parcours():
    s = f'---\ntitle: "Parcours, de la licence à la recherche"\nsubtitle: "Ce que chaque niveau apprend, ce qu\'il demande, et par quels volumes il passe."\nsidebar: false\n---\n\n{NOTE}\n'
    for n, x in N.items():
        L = [i for i in V if n in V[i]["niveaux"]]
        s += f"## {x['nom']} {{#{n.lower()}}}\n\n{x['bref']}\n\n**On le montre par :** {x['preuve'][0].lower() + x['preuve'][1:]}\n\n"
        dispo = [r for r in R.values() if n in r["niveaux"]]
        if dispo:
            s += "**Déjà disponible.**\n\n" + brut(liste_ressources(dispo))
        s += "\n**Les volumes de ce niveau.**\n\n" + brut('<ul class="themes">' + "".join(
            f"<li><h3>{E(B[b]['nom'])}</h3><ul>" + "".join(f'<li><span class="cote">{i}</span><a href="{url_vol(i)}">{E(V[i]["titre"])}</a></li>' for i in L if i[0] == b) + "</ul></li>"
            for b in B if any(i[0] == b for i in L)) + "</ul>")
        s += f"\n[Tout le catalogue pour ce niveau](catalogue.html?niveau={n})\n\n"
    ecrire("parcours.qmd", s)


def fiches():
    for i, r in R.items():
        v, t = V.get(r["volume"]), T[r["type"]]
        prem = f'<nav class="fil" aria-label="Fil d\'Ariane"><a href="../index.html">Accueil</a> › ' + (f'<a href="../sections/{section_de[r["volume"][0]]}.html">{E(S[section_de[r["volume"][0]]]["titre"])}</a> › <a href="{url_vol(r["volume"], "../")}">{r["volume"]}</a> › ' if v else "") + i + "</nav>"
        s = f'---\npagetitle: "{r["titre"]} ({t["nom"].lower()}) | ECONOMETRICS"\nsidebar: false\ntoc: false\n---\n\n{NOTE}\n'
        s += brut(prem + f'<titre-page>{E(r["titre"])}</titre-page>' + (f'<p class="chapeau">{t["nom"]} du volume {r["volume"]}, {E(v["titre"])}.</p>' if v else f'<p class="chapeau">{t["nom"]}.</p>') + badges(r))
        s += "\n" + brut('<div class="actions">' + "".join(f'<a class="bouton{" second" if k else ""}" href="{lien(u, "../")}">{E(a)}</a>' for k, (a, u) in enumerate(r["liens"].items())) + "</div>")
        s += "\n## Objectifs\n\n" + "\n".join(f"- {o}." for o in r["objectifs"]) + "\n\n"
        if r["type"] == "MAN":
            s += "## Table des matières\n\n" + "\n".join(f"{k}. {c}" for k, c in enumerate(v["chapitres"], 1)) + "\n\nLe sommaire en ligne indique les chapitres déjà rédigés.\n\n"
        if r["type"] in ("COD", "CAR"):
            s += "## Ce qu'il faut installer\n\n" + ("Rien : le carnet s'ouvre dans Google Colab. Choisissez l'environnement du langage si Colab le demande.\n\n" if r["type"] == "CAR" else "R seul ; Python avec NumPy ; ou Julia seul. Aucun package d'économétrie. Lancez le script depuis le dossier `code/`, pour qu'il trouve les données.\n\n")
            s += "Les trois langages donnent les mêmes résultats, à $10^{-8}$ près. Ce contrôle est refait à chaque modification.\n\n"
        s += "## Fiche\n\n" + brut('<dl class="fiche-meta">' + "".join(f"<dt>{a}</dt><dd>{b}</dd>" for a, b in [
            ("Identifiant", i), ("Auteur", "Hicham Kebieche, Université Abderrahmane Mira de Béjaïa"),
            ("Prérequis", ", ".join(f'<a href="{url_vol(p, "../")}">{p}</a>' for p in r["prerequis"]) or "aucun"),
            ("Version", f'{r["version"]}, créée le {date(r["creation"])}, mise à jour le {date(r["mise_a_jour"])}'),
            ("État", r["statut"]), ("Contrôles", ", ".join(n for n, k in (("compilation", "compilation"), ("calculs", "calculs"), ("références", "references")) if r["controles"][k])),
            ("Relecture scientifique", E(r["controles"]["relecture"]) or "à faire")]) + "</dl>")
        autres = [x for x in R.values() if x["volume"] == r["volume"] and x["id"] != i and v]
        if autres:
            s += "\n## Dans le même volume\n\n" + brut(liste_ressources(autres, "../"))
        if r["bibliographie"]:
            s += "\n## Références\n\n::: {#refs}\n:::\n"
            s = s.replace("sidebar: false\n", "sidebar: false\nnocite: |\n  " + ", ".join("@" + c for c in r["bibliographie"]) + "\n", 1)
        ecrire(f"fiches/{ident(i)}.qmd", s)


def mediatheque():
    vides = [t["nom"].lower() for k, t in T.items() if t["groupe"] == "medias" and not any(r["type"] == k for r in R.values())]
    s = f'---\ntitle: "Médiathèque"\nsubtitle: "Des figures à manipuler. Chacune est calculée à partir de sa formule."\nsidebar: false\n---\n\n{NOTE}\n'
    for d, i in NOM_DEMO.items():
        s += f"## {R[i]['titre']}\n\n" + brut(figure_demo(d, LEG[d])) + f"\nVolume [{R[i]['volume']}]({url_vol(R[i]['volume'])}). [Fiche de la ressource](fiches/{ident(i)}.qmd).\n\n"
    s += "## Présentations\n\n" + brut(liste_ressources([r for r in R.values() if r["type"] == "BEA"]))
    s += "\n## Vidéos et animations filmées\n\nAucune n'est encore publiée ici. " + "Une vidéo ne se corrige pas : elle est produite après la relecture du chapitre qu'elle illustre. La [feuille de route](gouvernance/feuille-de-route.qmd) dit quand.\n"
    s += "\n" + brut(SCRIPTS.format(""))
    ecrire("mediatheque.qmd", s)


def documents():
    s = f'---\ntitle: "Ressources"\nsubtitle: "Manuels, présentations, code, carnets et données, avec leur état réel."\nsidebar: false\n---\n\n{NOTE}\n'
    for k, t in T.items():
        L = [r for r in R.values() if r["type"] == k]
        if L:
            s += f"## {t['nom'] + ('x' if t['nom'].endswith('eau') else '' if t['nom'].endswith('s') or t['nom'] == 'Code' or t['nom'] == 'Beamer' else 's')}\n\n" + brut(liste_ressources(L)) + "\n"
    s += "## Jeux de données\n\n" + f"{len(DON)} jeux de données réelles, avec leurs variables, leurs unités et leurs sources : [page des données](donnees.qmd).\n\n"
    s += "## Documents de cours déjà en ligne\n\nCes manuels viennent des sites de cours. Ils seront repris volume par volume.\n\n" + "\n".join(f"- [{x['titre']}]({x['url']}), {x['pages']} pages" for x in H) + "\n\n"
    s += "## Chercher autrement\n\nLe [catalogue](catalogue.qmd) permet de filtrer par niveau, discipline, type, langage, difficulté et état. Les [références](references.qmd) réunissent toute la bibliographie.\n"
    ecrire("ressources.qmd", s)


def donnees():
    """Une fiche par jeu de données ; les chapitres qui l'utilisent sont trouvés dans les scripts."""
    pub, usage = publies(), {}
    for md in sorted(racine.glob("manuels/*/carnets/[0-9][0-9]-*.md")):
        vol, k = md.parent.parent.name.upper(), int(md.name[:2])
        code = (md.parent.parent / "code" / (re.search(r"<!-- script: (\w+) -->", md.read_text(encoding="utf-8"))[1] + ".py")).read_text(encoding="utf-8")
        for f in re.findall(r"donnees/([\w.-]+)", code):
            usage.setdefault(f, []).append((vol, k))
    s = f'---\ntitle: "Données"\nsubtitle: "{len(DON)} jeux de données réelles, prêts à charger. Chacun dit d\'où il vient et ce que mesurent ses colonnes."\nsidebar: false\n---\n\n{NOTE}\n'
    s += "Les fichiers sont au format CSV : une virgule sépare les colonnes, un point marque les décimales. Pour en charger un, copiez son adresse.\n\n"
    for i, d in DON.items():
        nom = pathlib.Path(d["fichier"]).name
        ad = "https://raw.githubusercontent.com/kebhic/econometrics/main/" + d["fichier"]
        ch = ", ".join(f'<a href="{pub[v, k]}">{v}, chapitre {k}</a>' for v, k in sorted(set(usage.get(nom, [])), key=lambda x: list(pub).index(x)))
        s += f"## {d['titre']} {{#{i.replace('_', '-')}}}\n\n" + brut(f'<dl class="fiche-meta"><dt>Observations</dt><dd>{d["observations"]}</dd><dt>Source</dt><dd>{E(d["source"])}</dd><dt>Conditions</dt><dd>{E(d["licence"])}</dd>'
              + (f"<dt>Utilisé dans</dt><dd>{ch}</dd>" if ch else "") + f'</dl><p class="telecharger"><a class="bouton second" href="{ad}">{nom}</a></p>'
              + '<table class="table"><caption>Colonnes</caption><thead><tr><th scope="col">Nom</th><th scope="col">Ce qu\'elle mesure</th></tr></thead><tbody>'
              + "".join(f'<tr><th scope="row"><code>{E(a)}</code></th><td>{E(b)}</td></tr>' for a, b in d["variables"].items()) + "</tbody></table>") + "\n"
    s += "## Charger un fichier\n\n| Langage | Commande |\n|:--|:--------|\n| R | `read.csv(\"adresse\")` |\n| Python | `pandas.read_csv(\"adresse\")` |\n| Julia | `readdlm(Downloads.download(\"adresse\"), ',', header = true)` |\n\n: Lire un fichier depuis son adresse {tbl-colwidths=\"[20,80]\"}\n"
    ecrire("donnees.qmd", s)


def algerie():
    """Résultats sur l'Algérie, avec leur limite et le chapitre qui les démontre."""
    pub, L, th = publies(), lire("algerie")["resultat"], ""
    s = f'---\ntitle: "L\'Algérie en données"\nsubtitle: "Ce que les chapitres déjà écrits disent de l\'économie algérienne, avec les limites de chaque résultat."\nsidebar: false\n---\n\n{NOTE}\nChaque nombre est calculé dans le chapitre indiqué, avec les données publiées sur ce site et dans trois langages. Ce sont des exemples de cours : aucun n\'a encore été relu par un spécialiste.\n\n'
    for r in L:
        vol, k = r["chapitre"].rsplit(".", 1)
        if (vol, int(k)) not in pub:
            raise SystemExit(f"registre/algerie.toml : {r['chapitre']} n'est pas publié.")
        if r["theme"] != th:
            th = r["theme"]; s += f"## {th}\n\n"
        s += f"### {r['question']}\n\n{r['reponse']}\n\n**Limite.** {r['limite']}\n\n" + brut(f'<p class="provenance">{E(r["source"])}. <a href="{pub[vol, int(k)]}">{E(V[vol]["chapitres"][int(k) - 1])}</a> <span>({vol}, chapitre {k})</span></p>') + "\n"
    s += "## Les données\n\nLes séries et leurs sources sont décrites sur la [page des données](donnees.qmd).\n"
    ecrire("algerie.qmd", s)


def methodes():
    """Réunit les guides « du problème au chapitre » de tous les volumes commencés, avec un lien vers chaque chapitre publié."""
    pub = publies()
    s = f'---\ntitle: "Trouver une méthode"\nsubtitle: "Partez de votre problème ; la table indique ce qu\'il faut faire, et le chapitre à lire."\nsidebar: false\n---\n\n{NOTE}\n'
    for vol in dict.fromkeys(v for v, _ in pub):
        f = racine / f"manuels/{vol.lower()}/_guide.qmd"
        if not f.exists():
            continue
        L = [[c.strip() for c in l.strip().strip("|").rsplit("|", 2)] for l in f.read_text(encoding="utf-8").splitlines() if l.startswith("|")]
        t = [f"| {L[0][0]} | {L[0][1]} | À lire |", "|:------|:-----|:----|"]
        for a, b, k in L[2:]:
            u = pub.get((vol, int(k)))
            t.append(f"| {a} | {b} | " + (f"[{V[vol]['chapitres'][int(k) - 1]}]({pathlib.Path(u).with_suffix('.qmd')})" if u else f"{V[vol]['chapitres'][int(k) - 1]} (prévu)") + " |")
        s += f"## {V[vol]['titre']} {{#{vol.lower()}}}\n\n" + "\n".join(t) + f'\n\n: Volume {vol} {{tbl-colwidths="[38,34,28]"}}\n\n'
    ecrire("methodes.qmd", s)


def binaire():
    """Réponses par oui ou non, pour les figures et l'outil du volume G-BIN."""
    lit = lambda n: list(csv.DictReader(open(racine / f"manuels/g-bin/donnees/{n}.csv", encoding="utf-8"))); c, a, g, h, v, w, x, q = (lit(n) for n in ("credit", "activite", "logement", "sante", "transport", "visites", "commerce", "pays"))
    pib = {r["pays"]: float(r["pib"]) for r in q}; dz = [r for r in x if r["origine"] == "DZA"]
    M = ("avion", "train", "bus", "voiture")
    foule = [(int(r["satisfaction"]), 1 + int(r["influence_moyenne"]) + 2 * int(r["influence_forte"])) for r in g for _ in range(int(r["nombre"]))]
    val = lambda L, k: [int(x) if x == int(x) else x for x in (float(r[k]) for r in L)]
    D = {"credit": [val(c, "refus"), val(c, "charges"), "refus;charges"], "etudes": [val(a, "activite"), val(a, "etudes"), "activite;etudes"], "enfants": [val(a, "activite"), val(a, "jeunes_enfants"), "activite;jeunes_enfants"],
         "femmes": [val(a, k) for k in ("grands_enfants", "age", "experience", "revenu")], "logement": [[r[0] for r in foule], [r[1] for r in foule], "satisfaction;influence"], "sante": [val(h, "sante"), val(h, "etudes"), "sante;etudes"], "transport": [[M[int(r["choix"]) - 1] for r in v], val(v, "revenu"), "choix;revenu"], "voyages": [val(v, "choix"), val(v, "revenu")] + [[val(v, f"{k}_{m}") for m in M] for k in ("attente", "cout", "duree")], "visites": [val(w, "visites"), val(w, "maladies"), "visites;maladies"], "pme": [val(lit("pme_2021"), "creations"), [round(math.log(float(r["population"])), 4) for r in lit("pme_2021")], "creations;log_population"], "ventes": [val(dz, "flux"), [round(math.log(pib[r["destination"]]), 4) for r in dz], "ventes;log_pib"], "dossiers": [val(c, k) for k in ("pret_valeur", "incident", "assurance_refusee")]}
    ecrire("commun/web/js/binaire.js", "/* Mroz (1987), Munnell et coll. (1996), Venables et Ripley (2002), Deb et Trivedi (2002), Greene (2003), Zeileis et coll. (2008), Head et coll. (2010), bulletins de la PME (Algérie). Produit par outils/site_web.py depuis manuels/g-bin/donnees. */\nwindow.BINAIRE=" + json.dumps(D, ensure_ascii=False, separators=(",", ":")) + ";")


def comparer():
    """Panel de 144 pays pour les figures, et page « Comparer des pays »."""
    pays = list(csv.DictReader(open(racine / "manuels/e-sta/donnees/pays.csv", encoding="utf-8")))
    L = list(csv.DictReader(open(racine / "manuels/e-sta/donnees/panel.csv", encoding="utf-8")))
    calc = {"revenu": lambda r: float(f"{1000 * float(r['pib']) / float(r['population']):.5g}"), "invest": lambda r: float(r["invest"]), "prix": lambda r: float(r["prix"]), "humain": lambda r: round(float(r["capital_humain"]), 3),
            "emploi": lambda r: round(100 * float(r["emploi"]) / float(r["population"]), 2), "population": lambda r: float(f"{float(r['population']):.5g}"),
            "travail": lambda r: float(f"{1000 * float(r['pib_vol']) / float(r['emploi']):.5g}"), "capital": lambda r: float(f"{1000 * float(r['capital_vol']) / float(r['emploi']):.5g}")}
    D = {"codes": [p["code"] for p in pays], "noms": [p["pays"] for p in pays]}
    for k, f in calc.items():
        v = [f(r) for r in L]
        D[k] = [[int(x) if x == int(x) else x for x in v[30 * i:30 * i + 30]] for i in range(len(pays))]
    assert [r["code"] for r in L[::30]] == D["codes"]
    ecrire("commun/web/js/panel.js", "/* 144 pays, 1990 à 2019, Penn World Table 10.01. Produit par outils/site_web.py depuis manuels/e-sta/donnees. */\nwindow.PANEL=" + json.dumps(D, ensure_ascii=False, separators=(",", ":")) + ";")
    sel = "".join(f'<label class="champ"><span>{t}</span><select data-pays></select></label>' for t in ("Premier pays", "Deuxième pays", "Troisième pays", "Quatrième pays"))
    opt = "".join(f'<option value="{a}">{b}</option>' for a, b in (("revenu", "Revenu par habitant"), ("invest", "Taux d'investissement"), ("prix", "Niveau des prix"), ("humain", "Capital humain"), ("emploi", "Personnes en emploi"), ("population", "Population"), ("travail", "Production par travailleur"), ("capital", "Capital par travailleur")))
    ecrire("comparer.qmd", f'---\ntitle: "Comparer des pays"\nsubtitle: "144 pays, de 1990 à 2019. Choisissez une variable et jusqu\'à quatre pays."\nsidebar: false\n---\n\n{NOTE}\n' + brut(
        f'''<div class="comparer" data-comparer><form><label class="champ"><span>Variable</span><select id="cmp-variable">{opt}</select></label>{sel}<label class="case"><input type="checkbox" id="cmp-log"> Échelle logarithmique</label></form>
<div class="trace" tabindex="0" role="region" aria-label="Graphique, à faire défiler sur un petit écran"></div><p class="lecture-courbe" role="status" aria-live="polite"></p><div class="valeurs"></div>
<noscript><p class="note">Cette page demande JavaScript. Sans lui, téléchargez le fichier : <a href="https://raw.githubusercontent.com/kebhic/econometrics/main/manuels/e-sta/donnees/panel.csv">panel.csv</a>.</p></noscript></div>
<script src="commun/web/js/panel.js"></script><script src="commun/web/js/comparer.js"></script>''') + """
## Lire ces courbes

L'adresse de la page change avec vos choix : copiez-la pour partager un graphique.

- **Revenu par habitant** : production réelle par habitant, en dollars de 2017, à parité de pouvoir d'achat. Un dollar achète à peu près la même chose partout.
- **Niveau des prix** : 100 pour les États-Unis en 2017. À 30, la même dépense coûte environ trois fois moins cher.
- **Capital humain** : indice calculé d'après les années d'études et leur rendement supposé.
- **Production et capital par travailleur** : en dollars de 2017, à prix constants. Ces deux mesures servent surtout à suivre un pays dans le temps. Leur niveau dépend des prix de 2017 : pour le Venezuela, il n'est pas crédible.
- **Échelle logarithmique** : deux courbes parallèles augmentent du même pourcentage.

Une différence entre deux courbes n'est pas une explication. [Le premier chapitre du volume sur les panels](lecture/e-sta/01-structure-variance.qmd) montre ce que l'on peut en tirer. Les données viennent de la Penn World Table 10.01 (Feenstra, Inklaar et Timmer, 2015), sous licence CC BY 4.0. Pour les pays pauvres et les périodes de crise, elles sont peu précises.
""")


def debut(t, m=120):
    """Première phrase d'un énoncé, coupée entre deux mots et jamais dans une formule."""
    t = re.split(r"(?<=[.?:]) (?=[A-ZÀ-Ý$(])", " ".join(t.split()))[0].rstrip(" :.")
    if len(t) <= m:
        return t
    mots = t.split(" ")
    while len(" ".join(mots)) > m or " ".join(mots).count("$") % 2 or re.search(r"[,;(]$|\b(de|du|la|le|les|et|à|un|une|des|en|sur)$", mots[-1]):
        mots.pop()
    return " ".join(mots) + "…"


def exercices():
    """Liste tous les exercices des chapitres publiés, avec un lien vers l'énoncé et un filtre par difficulté."""
    pub, h, tot = publies(), "", {"Application": 0, "Avancé": 0}
    for vol in dict.fromkeys(v for v, _ in pub):
        h += f'## {V[vol]["titre"]} {{#{vol.lower()}}}\n\n'
        for (v, k), u in pub.items():
            if v != vol:
                continue
            f = next((racine / f"manuels/{vol.lower()}/chapitres").glob(f"_{k:02d}-*.qmd")).read_text(encoding="utf-8")
            L = re.findall(r"^::: \{#(exr-[\w-]+)\}\n## (Application|Avancé)(?: : (.+))?\n\n(.+(?:\n.+)*)", f, re.M)
            assert len(L) == len(re.findall(r"^::: \{#exr-", f, re.M)), (vol, k)
            if L:
                h += f'::: {{.serie}}\n### {k}. {V[vol]["chapitres"][k - 1]}\n\n'
                for i, n, t, e in L:
                    tot[n] += 1
                    t = t or debut(e)
                    h += f'- [{t[0].upper() + t[1:]}]({pathlib.Path(u).with_suffix(".qmd")}#{i}) [{n}]{{.{"avance" if n == "Avancé" else "application"}}}\n'
                h += ":::\n\n"
    choix = "".join(f'<label><input type="radio" name="niveau" id="f-{i}"{c}> {t}</label>' for i, t, c in (("tous", f"Tous ({sum(tot.values())})", " checked"), ("application", f"Application ({tot['Application']})", ""), ("avance", f"Avancé ({tot['Avancé']})", "")))
    ecrire("exercices.qmd", '---\ntitle: "Exercices"\nsubtitle: "Tous les exercices des manuels, avec leur corrigé. Cherchez d\'abord, puis ouvrez le corrigé sous l\'énoncé."\nsidebar: false\ntoc: true\ntoc-depth: 2\n---\n\n' + NOTE + "\n:::: {.exercices}\n"
           + brut(f'<fieldset><legend>Montrer</legend>{choix}</fieldset>') + "\n" + h + "::::\n")


def references():
    ecrire("references.qmd", f'---\ntitle: "Références"\nsubtitle: "Toute la bibliographie de la plateforme. Chaque entrée a été contrôlée dans une base indépendante ou sur le site de son éditeur."\nsidebar: false\ntoc: false\nnocite: |\n  @*\n---\n\n{NOTE}\n::: {{#refs}}\n:::\n')


def catalogue():
    noms_b = {b: d["nom"] for b, d in B.items()}
    L = []
    dif = lambda ns: list(dict.fromkeys(DIFF[n] for n in ns))
    for i, r in R.items():
        L.append(dict(id=i, titre=r["titre"], resume=" ; ".join(r["objectifs"]) + ".", texte=" ".join(r["bibliographie"]) + (" " + V[r["volume"]]["titre"] if r["volume"] else ""), url=f"fiches/{ident(i)}.html",
                      type=T[r["type"]]["nom"], discipline=r["volume"][:1], niveau=r["niveaux"], langage=r["langages"], difficulte=dif(r["niveaux"]), statut=r["statut"], disponible=1))
    for x in H:
        ns = sorted({n for v in x["volumes"] for n in V[v]["niveaux"]}, key=NIV.index)
        L.append(dict(id="", titre=x["titre"], resume=f"Manuel de cours de {x['pages']} pages, sur le site {x['site']}.", texte=" ".join(V[v]["titre"] for v in x["volumes"]), url=x["url"], type="Manuel de cours",
                      discipline=x["volumes"][0][0], niveau=ns, langage=[], difficulte=dif(ns), statut="Sur un site de cours", disponible=1))
    for t in G:
        L.append(dict(id="", titre=t["fr"][0].upper() + t["fr"][1:], resume=f"{t['en']}. {t['definition']}", texte="", url="glossaire.html#" + ancre(t["fr"]), type="Notion", discipline=t["volume"][0], niveau=[], langage=[], difficulte=[], statut="", disponible=1))
    for c, a in entrees_bib():
        L.append(dict(id="", titre=a["title"], resume=f"{a['author']}, {a['year']}.", texte=c + " " + a.get("journal", ""), url=f"references.html#ref-{c}", type="Référence", discipline="", niveau=[], langage=[], difficulte=[], statut="", disponible=1))
    for i, v in V.items():
        L.append(dict(id=i, titre=v["titre"], resume=f"Volume de {nch(i)} chapitres, vague {v['vague']}.", texte=B[i[0]]["nom"], url=url_vol(i), type="Volume", discipline=i[0], niveau=v["niveaux"], langage=v["langages"], difficulte=dif(v["niveaux"]), statut=v["statut"], disponible=0))
        for k, c in enumerate(v["chapitres"], 1):
            pub = publies().get((i, k))
            L.append(dict(id=i, titre=c, resume=f"Chapitre {k} du volume {v['titre']}.", texte="", url=pub or url_vol(i), type="Chapitre", discipline=i[0], niveau=v["niveaux"], langage=v["langages"], difficulte=dif(v["niveaux"]),
                          statut="Première version" if pub else "Planifié", disponible=int(bool(pub))))
    syn = [[t["fr"], *re.split(r"[(),]", t["en"])] for t in G]
    syn = [[x.strip() for x in g if x.strip()] for g in syn] + [["MCO", "moindres carrés ordinaires", "OLS"], ["2SLS", "doubles moindres carrés", "DMC"], ["panel", "panel data", "longitudinal"], ["série temporelle", "time series", "chronique"],
        ["apprentissage automatique", "machine learning", "apprentissage statistique"], ["apprentissage profond", "deep learning", "réseaux de neurones", "neural networks"], ["forêts aléatoires", "random forest"], ["économétrie spatiale", "spatial econometrics"],
        ["prévision", "forecasting"], ["volatilité", "GARCH", "volatility"], ["bayésien", "bayesian"], ["ACP", "analyse en composantes principales", "PCA"], ["appariement", "matching", "propensity score"], ["contrôle synthétique", "synthetic control"]]
    ecrire("commun/web/js/catalogue-donnees.js", "/* Produit par outils/site_web.py depuis le registre. */\nwindow.CATALOGUE=" + json.dumps(L, ensure_ascii=False, separators=(",", ":")) + ";\nwindow.SYNONYMES=" + json.dumps(syn, ensure_ascii=False, separators=(",", ":")) + ";\nwindow.NIVEAUX=" + json.dumps({k: x["nom"] for k, x in N.items()}, ensure_ascii=False) + ";")
    opt = lambda vals: "".join(f'<option value="{E(a)}">{E(b)}</option>' for a, b in vals)
    uniq = lambda k: [(x, x) for x in dict.fromkeys(y for e in L for y in ([e[k]] if isinstance(e[k], str) else e[k]) if y)]
    f = lambda i, nom, tous, vals: f'<label for="{i}">{nom}<select id="{i}"><option value="">{tous}</option>{opt(vals)}</select></label>'
    ecrire("catalogue.qmd", f'---\ntitle: "Catalogue"\nsubtitle: "Manuels, chapitres, notions, références et volumes. En français ou en anglais."\nsidebar: false\ntoc: false\npage-layout: full\n---\n\n{NOTE}\n' + brut(
        f'''<form class="filtres" role="search" aria-label="Catalogue" onsubmit="return false"><label class="q" for="q">Rechercher<input id="q" type="search" autocomplete="off" placeholder="cointégration, instrumental variable, D-REG"></label>
{f("discipline", "Discipline", "toutes", noms_b.items())}{f("niveau", "Niveau", "tous", [(k, x["nom"]) for k, x in N.items()])}{f("type", "Type", "tous", uniq("type"))}{f("langage", "Langage", "tous", uniq("langage"))}{f("difficulte", "Difficulté", "toutes", [(x, x) for x in dict.fromkeys(DIFF.values())])}{f("statut", "État", "tous", uniq("statut"))}</form>
<div class="bilan"><span id="nb" role="status" aria-live="polite"></span><button type="button" class="bouton second" data-effacer>Effacer les filtres</button></div>
<noscript><p class="note">Le catalogue demande JavaScript. Sans lui, passez par les <a href="ressources.html">ressources</a> ou les <a href="bibliotheques/index.html">bibliothèques</a>.</p></noscript>
<ul class="resultats" id="resultats"></ul>
<div id="vide" class="note" hidden><p><strong>Aucun résultat.</strong> Essayez un mot plus court, le terme anglais, ou retirez un filtre.</p><p><button type="button" class="bouton second" data-effacer>Tout effacer</button></p></div>
<p><button type="button" class="bouton second" id="plus" hidden>Afficher la suite</button></p>
<script src="commun/web/js/catalogue-donnees.js"></script><script src="commun/web/js/catalogue.js"></script>'''))


def ancre(t):
    import unicodedata
    t = "".join(c for c in unicodedata.normalize("NFD", t.lower()) if not unicodedata.combining(c))
    return re.sub(r"[^a-z0-9]+", "-", t).strip("-")


def entrees_bib():
    s = (racine / "bibliographie/references.bib").read_text(encoding="utf-8")
    for c, corps in re.findall(r"@\w+\{([^,]+),(.*?)\}\s*(?=@|\Z|%)", s, re.S):
        a = {k: re.sub(r"[{}]", "", v).replace("``", "« ").replace("''", " »") for k, v in re.findall(r"(\w+)=\{((?:[^{}]|\{[^{}]*\})*)\}", corps)}
        a["author"] = a["author"].replace(" and others", " et al.").replace(" and ", " ; ")
        yield c, a


def guide_couleurs():
    c = D["couleurs"]
    pas = lambda h: f'<span style="display:inline-block;width:1.5em;height:1.5em;border:1px solid var(--bordure-forte);background:{h};vertical-align:-.4em"></span> <code>{h}</code>'
    ecrire("gouvernance/_gen_palette.qmd", brut('<table class="table"><caption>Jetons de couleur</caption><thead><tr><th scope="col">Jeton</th><th scope="col">Rôle</th><th scope="col">Clair</th><th scope="col">Sombre</th></tr></thead><tbody>' + "".join(
        f'<tr><th scope="row"><code>--{k}</code></th><td>{E(v["role"])}</td><td>{pas(v["clair"])}</td><td>{pas(v["sombre"])}</td></tr>' for k, v in c.items()) + "</tbody></table>"))
    f = lambda x: f"{x:.1f}".replace(".", ",")
    ecrire("gouvernance/_gen_contrastes.qmd", "| Texte ou contour | Fond | Clair | Sombre | Minimum |\n|:--|:--|--:|--:|--:|\n" + "\n".join(
        f"| {a} | {b} | {f(contraste(c[a]['clair'], c[b]['clair']))} | {f(contraste(c[a]['sombre'], c[b]['sombre']))} | {f(s)} |" for a, b, s in D["controle"]["paires"]) + '\n\n: Rapports de contraste, calculés à chaque génération {tbl-colwidths="[30,25,15,15,15]"}\n')


def tout():
    jetons(); sections(); accueil(); lecture(); parcours(); fiches(); mediatheque(); documents(); donnees(); algerie(); methodes(); exercices(); comparer(); binaire(); references(); catalogue(); guide_couleurs()
    print(f"interface : {len(S)} sections, {len(R)} fiches, {len(N)} niveaux ; {caches} ménage(s) hors cadre")


if __name__ == "__main__":
    tout()
