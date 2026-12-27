# Analyse de sensibilité, équations (10.1) à (10.10) : exemples à la main, plan d'épargne, wilayas d'Algérie, rapport de risques, paires, cause cachée simulée, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270410); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
reste(y, X) = y - X * ((X' * X) \ (X' * y)); scr(y, X) = sum(abs2, reste(y, X))                                                      # somme des carrés des résidus
function pente(y, d, X)                                              # pente de d, écart-type classique, degrés de liberté, R² du modèle
    D = reste(d, X); b = dot(D, y) / dot(D, D); s = scr(y, [X d]); v = length(y) - size(X, 2) - 1; (b, sqrt(s / v / dot(D, D)), v, 1 - s / sum(abs2, y .- mean(y)))
end
ajuster(b, se, v, ry, rd) = (b - sign(b) * se * sqrt(v * ry * rd / (1 - rd)), se * sqrt((1 - ry) / (1 - rd) * v / (v - 1)))          # (10.3) et (10.4)
robustesse(f) = f > 0 ? 0.5 * (sqrt(f^4 + 4 * f^2) - f^2) : 0.0      # (10.5)
visible(y, d, X, j) = (R = X[:, setdiff(1:size(X, 2), j)]; (1 - scr(y, [X d]) / scr(y, [R d]), 1 - scr(d, X) / scr(d, R)))           # force d'une variable connue : colonnes j de X
cachee(k, (ry, rd)) = (z = k * rd^2 / ((1 - k * rd) * (1 - rd)); (((sqrt(k) + sqrt(z)) / sqrt(1 - z))^2 * ry / (1 - ry), k * rd / (1 - rd)))      # (10.7) : k fois plus forte
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
function bilan(nom, y, d, X, T)                                      # T : valeur critique au seuil de 5 %
    b, se, v, r2 = pente(y, d, X); f = abs(b / se) / sqrt(v); sortir(nom, ["effet" => b, "ecart_type" => se, "t" => b / se, "libertes" => v, "r2" => r2, "r2_partiel" => f^2 / (1 + f^2), "robustesse" => robustesse(f), "robustesse_5" => robustesse(f - T / sqrt(v - 1))]); (b, se, v)
end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); Dict(k => Float64.(M[1][:, findfirst(==(k), n)]) for k in c))

let (b, se) = ajuster(10, 2, 100, 0.2, 0.1); sortir("main", ["biais" => 10 - b, "effet" => b, "ecart_type" => se, "robustesse" => robustesse(5 / 10), "oster_1" => 8 - 2 * 0.15 / 0.3, "oster_zero" => 8 * 0.3 / (2 * 0.15), "e_2" => 2 + sqrt(2), "e_9" => 9 + sqrt(72)]); end
paires(n, k, G) = (p = G / (1 + G); sum(Float64(binomial(big(n), i)) * p^i * (1 - p)^(n - i) for i in k:n))                          # (10.10)
limite(n, k) = (a = 1.0; b = 100.0; for _ in 1:80; m = (a + b) / 2; paires(n, k, m) < 0.05 ? (a = m) : (b = m); end; a)
sortir("paires", ["sans" => paires(10, 9, 1), "double" => paires(10, 9, 2), "limite" => limite(10, 9), "limite_100" => limite(100, 90)])

function epargne()                                                   # 9 275 ménages, plan d'épargne de l'employeur
    d = lire("../donnees/epargne.csv", ("patrimoine", "eligible", "revenu", "age", "marie", "taille")); y, e, q, a = d["patrimoine"], d["eligible"], d["revenu"], d["age"]; un = ones(length(y)); X = [un q / 10 q .^ 2 / 1000 a / 10 a .^ 2 / 100 d["marie"] d["taille"]]
    b0, s0, _, r0 = pente(y, e, reshape(un, :, 1)); sortir("epargne_brut", ["effet" => b0, "ecart_type" => s0, "r2" => r0]); p = bilan("epargne", y, e, X, 1.96); b, r1 = p[1], pente(y, e, X)[4]
    D = reste(e, X); u = reste(y, [X e]); sortir("epargne", ["ecart_robuste" => sqrt(sum(abs2, D .* u) * length(y) / p[3]) / dot(D, D)])
    for (n, j) in (("revenu", [2, 3]), ("age", [4, 5]), ("marie", [6]), ("taille", [7]))
        r = visible(y, e, X, j); sortir("epargne_$n", ["r2_y" => r[1], "r2_d" => r[2]])
        for k in 1:2; z = cachee(k, r); h = ajuster(p..., z...); sortir("epargne_$(n)_$k", ["r2_y" => z[1], "r2_d" => z[2], "effet" => h[1], "ecart_type" => h[2]]); end
    end
    r = visible(y, e, X, [2, 3]); g, h = 0.0, 1.0; for _ in 1:80; m = (g + h) / 2; ajuster(p..., cachee(m, r)...)[1] > 0 ? (g = m) : (h = m); end; sortir("epargne_revenu", ["force_zero" => g])
    for (n, M) in (("prudent", 1.3 * r1), ("maximum", 1.0)); sortir("oster_$n", ["r2_max" => M, "effet" => b - (b0 - b) * (M - r1) / (r1 - r0), "delta" => b * (r1 - r0) / ((b0 - b) * (M - r1))]); end      # (10.8)
end
epargne()
function wilayas()                                                   # 48 wilayas : entreprises créées en 2021 pour 1 000 habitants, logarithme fois 100
    d = lire("../donnees/wilayas.csv", ("population", "urbanisation", "analphabetisme", "creations", "littoral", "sud")); y = 100 * log.(1000 * d["creations"] ./ d["population"]); e = d["analphabetisme"]; un = ones(48); X = [un d["urbanisation"]]
    p = bilan("wilayas", y, e, X, 2.0153675744); r = visible(y, e, X, [2]); sortir("wilayas_urbanisation", ["r2_y" => r[1], "r2_d" => r[2]])
    for k in 1:2; z = cachee(k, r); h = ajuster(p..., z...); sortir("wilayas_urbanisation_$k", ["r2_y" => z[1], "r2_d" => z[2], "effet" => h[1], "ecart_type" => h[2]]); end
    Z = [X d["littoral"]]; r = visible(y, e, Z, [3]); h = ajuster(p..., r...); sortir("littoral", ["r2_y" => r[1], "r2_d" => r[2], "prevu" => h[1], "prevu_ecart_type" => h[2]])      # la formule (10.3) retrouve exactement la régression
    for (n, W) in (("simple", reshape(un, :, 1)), ("littoral", Z), ("sud", [X d["sud"]]), ("tout", [Z d["sud"] log.(d["population"])])); h = pente(y, e, W); sortir("wilayas_avec_$n", ["effet" => h[1], "ecart_type" => h[2]]); end
end
wilayas()
function simuler(k, tau, R = 1000, n = 300)                          # une cause visible x, une cause cachée u, k fois plus forte ; règle : on résiste à une cause aussi forte que x
    F = zeros(3); N() = [normale() for _ in 1:n]
    for _ in 1:R
        x = N(); u = N(); D = 0.4 * x + 0.4 * sqrt(k) * u + N(); Y = tau * D + 0.4 * x + 0.4 * sqrt(k) * u + N(); X = [ones(n) x]; b, se, v, _ = pente(Y, D, X); h, t = ajuster(b, se, v, cachee(1, visible(Y, D, X, [2]))...)
        F += [b, abs(b) > 1.968 * se, h * b > 0 && abs(h) > 1.968 * t]
    end
    sortir(@sprintf("sim_%g_%g", k, tau), ["effet" => round(F[1] / R, digits = 8), "habituel" => 100 * F[2] / R, "resiste" => 100 * F[3] / R])
end
for (k, tau) in ((0, 0), (0.5, 0), (1, 0), (2, 0), (0, 0.3), (1, 0.3)); simuler(k, tau); end
