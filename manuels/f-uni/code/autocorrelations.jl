# Autocorrélations, équations (2.1) à (2.10) : hausse mensuelle des prix à Alger et bruits blancs simulés, bibliothèque standard
using DelimitedFiles, Printf, Statistics

d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; p = log.(d[:, 3]); x = 100 * diff(p); mois = Int.(d[2:end, 2])
acf(v, m) = (c = v .- mean(v); [c[l+1:end]'c[1:end-l] for l in 1:m] / c'c)                # autocorrélations estimées (2.1)
function pacf(r)                                                     # récurrence de Durbin et Levinson (2.6)
    f, a = [r[1]], [r[1]]
    for k in 2:length(r)
        w = r[1:k-1]; b = (r[k] - f'reverse(w)) / (1 - f'w); f = [f - b * reverse(f); b]; push!(a, b)
    end
    a
end
portemanteau(r, n) = (n * sum(r .^ 2), n * (n + 2) * sum(r .^ 2 ./ (n .- (1:length(r)))))  # Box-Pierce et Ljung-Box (2.10)
queue(q, m) = exp(-q / 2) * sum((q / 2)^k / factorial(k) for k in 0:m÷2-1)                # P(khi-deux à m degrés > q), m pair
sans_saison(v, mois) = v - [mean(v[mois .== k]) for k in 1:12][mois]                      # écart à la moyenne de chaque mois
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
r = acf([3, 6, 4, 7, 5, 5], 3); q = portemanteau(r[1:2], 6)          # calcul à la main
sortir("main", ["r1" => r[1], "r2" => r[2], "r3" => r[3], "phi22" => pacf(r)[2], "bp" => q[1], "lb" => q[2], "p" => queue(q[2], 2)])
s = sans_saison(x, mois); n = length(x); sortir("saison", ["part" => 1 - s's / sum((x .- mean(x)) .^ 2), "bande" => 1.96 / sqrt(n)])
function decrire(nom, v)
    r = acf(v, 24); a = pacf(r); t = Pair{String,Float64}[["r$l" => r[l] for l in (1, 2, 6, 11, 12, 13)]; ["phi$l" => a[l] for l in (1, 2, 12, 13)]]
    push!(t, "hors" => count(abs.(r) .> 1.96 / sqrt(length(v))), "prevu12" => 1 - prod(1 .- a[1:12] .^ 2))                                           # part prévisible (2.7)
    for m in (6, 12, 24)
        g = portemanteau(r[1:m], length(v))[2]; push!(t, "lb$m" => g); nom == "annuelle" || push!(t, "p$m" => queue(g, m))
    end
    sortir(nom, t)
end
decrire("brute", x); decrire("corrigee", s); decrire("annuelle", 100 * (p[13:end] - p[1:end-12]))
etat = Ref(20261227); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
z() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u()))
function hasard(seuil)                                               # 2 000 bruits blancs : 275 dates, puis 50 dates
    une = hors = l24 = sais = bp = lb = 0
    for _ in 1:2000
        e = [z() for _ in 1:n]; r = acf(e, 24); k = count(abs.(r) .> 1.96 / sqrt(n)); une += k > 0; hors += k
        l24 += queue(portemanteau(r, n)[2], 24) < 0.05; sais += portemanteau(acf(sans_saison(e, mois), 12), n)[2] > seuil
        g = portemanteau(acf([z() for _ in 1:50], 12), 50); bp += queue(g[1], 12) < 0.05; lb += queue(g[2], 12) < 0.05
    end
    sortir("hasard", ["une_barre" => une / 2000, "nombre" => hors / 2000, "rejet24" => l24 / 2000, "p_saison" => sais / 2000, "bp50" => bp / 2000, "lb50" => lb / 2000])
end
hasard(portemanteau(acf(s, 12), n)[2])
