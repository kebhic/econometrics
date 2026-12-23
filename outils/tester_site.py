"""Teste le site compilé dans un navigateur : axe-core, débordements, erreurs, liens, poids des pages.

    python outils/tester_site.py chemin/vers/axe.min.js [chemin/vers/chrome]
"""
import collections, functools, gzip, http.server, json, pathlib, re, sys, threading, urllib.parse

from playwright.sync_api import sync_playwright

site = pathlib.Path(__file__).resolve().parent.parent / "_site"
axe = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
chrome = sys.argv[2] if len(sys.argv) > 2 else None
TAILLES = [(320, 640), (390, 844), (820, 1180), (1366, 768), (1920, 1080)]


class Muet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def translate_path(self, p):   # le site est publié sous /econometrics/
        return super().translate_path(p.removeprefix("/econometrics"))

    def end_headers(self):
        self.send_header("Cache-Control", "no-store"); super().end_headers()


@functools.cache
def taille(url, base):
    """Poids transmis : GitHub Pages compresse le texte, pas les polices ni les images."""
    f = site / urllib.parse.unquote(url.removeprefix(base).split("?")[0])
    if not f.is_file():
        return 0
    b = f.read_bytes()
    return len(gzip.compress(b)) if f.suffix in {".html", ".css", ".js", ".json", ".svg"} else len(b)


def liens():
    ids, casses, n = {}, set(), 0
    for f in site.rglob("*.html"):
        if "site_libs" in f.parts:
            continue
        for u in re.findall(r'(?:href|src)="([^"]*)"', f.read_text(encoding="utf-8")):
            if not u or re.match(r"^(https?:|mailto:|data:|javascript:)", u):
                continue
            a, _, h = u.partition("#")
            a = urllib.parse.unquote(a.split("?")[0])
            t = (f if not a else (site / a[1:].removeprefix("econometrics/") if a[0] == "/" else f.parent / a)).resolve()
            t = t / "index.html" if t.is_dir() else t
            n += 1
            if t.exists() and t.suffix == ".html" and t not in ids:
                ids[t] = set(re.findall(r'id="([^"]+)"', t.read_text(encoding="utf-8")))
            if not t.exists() or (h and t.suffix == ".html" and urllib.parse.unquote(h) not in ids[t]):
                casses.add(f"{f.relative_to(site)} -> {u}")
    return n, sorted(casses)


def main():
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Muet, directory=str(site)))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_port}/econometrics/"
    pages = sorted(str(f.relative_to(site)).replace("\\", "/") for f in site.rglob("*.html") if "site_libs" not in f.parts)
    regles, debord, erreurs, tiers, poids = collections.defaultdict(set), [], [], set(), {}
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
        for mode in ("light", "dark"):
            c = b.new_context(color_scheme=mode, viewport={"width": 1366, "height": 768}, reduced_motion="reduce")
            for u in pages:
                g, oct_ = c.new_page(), [0]
                g.on("pageerror", lambda e, u=u: erreurs.append(f"{u} : {e}"))
                g.on("request", lambda r: tiers.add(r.url) if not r.url.startswith((base, "data:", "blob:")) else None)
                g.on("response", lambda r, o=oct_: o.__setitem__(0, o[0] + taille(r.url, base)))
                g.goto(base + u, wait_until="load"); g.wait_for_timeout(700)
                if mode == "light":
                    poids[u] = oct_[0]
                g.evaluate(axe)
                r = g.evaluate("axe.run(document,{runOnly:['wcag2a','wcag2aa','wcag21a','wcag21aa','wcag22aa','best-practice']})")
                for v in r["violations"]:
                    regles[(v["id"], v["impact"], v["help"])].add((mode, u, v["nodes"][0]["target"][0] if isinstance(v["nodes"][0]["target"][0], str) else str(v["nodes"][0]["target"][0]), len(v["nodes"])))
                if mode == "light":
                    for w, h in TAILLES:
                        g.set_viewport_size({"width": w, "height": h}); g.wait_for_timeout(60)
                        d = g.evaluate("document.documentElement.scrollWidth-document.documentElement.clientWidth")
                        if d > 1:
                            debord.append(f"{u} à {w} px : +{d}")
                g.close()
            c.close()
        b.close()
    n, casses = liens()
    print(f"{len(pages)} pages, deux modes")
    for (i, imp, aide), s in sorted(regles.items(), key=lambda x: -len(x[1])):
        print(f"  axe {imp} {i} : {len(s)} pages | {aide} | ex. {sorted(s)[0]}")
    print("  règles axe enfreintes :", len(regles))
    print("  débordements :", len(debord), debord[:8]); print("  erreurs JavaScript :", len(erreurs), erreurs[:5])
    print("  requêtes vers des tiers :", len(tiers), sorted(tiers)[:5]); print(f"  liens internes : {n}, cassés : {len(casses)}", casses[:15])
    print("  poids transmis, première visite (Ko) :", {u: round(poids[u] / 1000) for u in ("index.html", "catalogue.html", "lecture/d-reg/01-modele.html", "sections/econometrie.html") if u in poids}, "max", max(poids, key=poids.get), round(max(poids.values()) / 1000))
    return bool(regles or debord or erreurs or casses)


if __name__ == "__main__":
    sys.exit(main())
