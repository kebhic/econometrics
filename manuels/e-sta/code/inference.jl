# Inférence en panel, équations (6.1) à (6.9) : grappes par individu, par date, à deux dimensions, Driscoll et Kraay, placebos, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

intra(Z) = Z .- mean(Z, dims = 2)                                    # retire la moyenne de l'individu
double(Z) = (W = intra(Z); W .- mean(W, dims = 1))                   # retire aussi la moyenne de la date
const cles = ["classique", "pays", "annee", "deux", "DK"]
function ecarts_types(Y, X, ddl)                                     # Y et X déjà transformés ; une variable ; ddl : degrés de liberté de la formule classique
    N, T = size(Y); S = sum(X .^ 2); b = sum(X .* Y) / S; e = Y - b * X; s = X .* e; q = vec(sum(s, dims = 1)); L = floor(Int, 4 * (T / 100)^(2 / 9))
    V0 = sum(s .^ 2); VI = N / (N - 1) * sum(sum(s, dims = 2) .^ 2); VT = T / (T - 1) * sum(q .^ 2); V2 = max(VI + VT - V0, VI, VT)                                      # (6.2), (6.3), (6.4)
    VK = sum(q .^ 2) + 2 * sum((1 - l / (L + 1)) * dot(q[l+1:end], q[1:end-l]) for l in 1:L)                                                                              # (6.6)
    b, [sqrt(sum(e .^ 2) / ddl / S), sqrt(VI) / S, sqrt(VT) / S, sqrt(V2) / S, sqrt(max(VK, 0)) / S], e
end
dependance(E) = (N = size(E, 1); C = cor(E, dims = 2); r = mean(C[i, j] for j in 2:N for i in 1:j-1); (r, sqrt(size(E, 2) * N * (N - 1) / 2) * r))                          # corrélation moyenne des résidus entre deux individus, et test CD (6.7)
etat = Ref(20270206); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
function series(n, T, phi)                                           # n séries de T dates, variance 1, liées à la date précédente par phi
    Z = permutedims(reshape(normales(n * T), T, n)); for t in 2:T; Z[:, t] = phi * Z[:, t-1] + sqrt(1 - phi^2) * Z[:, t]; end; Z
end
sortir(nom, t) = for (c, val) in t; @printf("%-28s %.10g\n", "$(nom)_$c", val); end
X = [1.0 2 3; 1 2 3; 1 2 3]; Y = [6.0 13 11; 1 8 6; 17 24 19]; b, m, e = ecarts_types(intra(Y), intra(X), 5); s = intra(X) .* e; v = vec(mean(Y, dims = 1)); c0 = [-1.0, 0, 1]; bm = dot(c0, v) / 2; r = v .- mean(v) - bm * c0   # calcul à la main : trois pays, trois années, même x pour tous
sortir("main", ["b" => b; [cles[i] => m[i] for i in 1:4]; "croise" => sqrt(9 + 75 - sum(s .^ 2)) / 6; "b_moyennes" => bm; "se_moyennes" => sqrt(sum(r .^ 2) / 2)])
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; garde = d[1:30:end, 1] .!= "VEN"; col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144))                    # sans le Venezuela (chapitre 2)
y = log.(col(5) ./ col(8))[garde, :]; k = log.(col(6) ./ col(8))[garde, :]; N = 143; diffe(Z) = Z[:, 2:end] - Z[:, 1:end-1]; dy = diffe(y); dk = diffe(k)
for (nom, A, B) in (("niveau", y, k), ("croissance", dy, dk))
    n = size(A, 2); local b, m, e = ecarts_types(double(A), double(B), (N - 1) * (n - 1) - 1); local r, cd = dependance(ecarts_types(intra(A), intra(B), 1)[3])
    sortir(nom, ["b" => b; cles .=> m; "r1" => cor(vec(e[:, 2:end]), vec(e[:, 1:end-1])); "rho" => r; "CD" => cd])                                                          # r1 : corrélation des résidus d'une année à la suivante
end
X = zeros(N, 29); X[:, 19] .= 1; b, m, _ = ecarts_types(intra(dy), intra(X), N * 28 - 1); v = vec(mean(dy, dims = 1)); ecart = (v .- mean(v)) * 29 / 28; plus = abs.(ecart) .>= abs(ecart[19]) - 1e-12   # indicatrice de 2009, puis écart de chaque année aux autres (6.9)
sortir("crise", ["b" => b; cles .=> m; "annees" => sum(plus); "p" => mean(plus)])
function placebo(Y, phi)                                             # une variable tirée au hasard, la même pour tous les pays : elle n'a aucun vrai effet
    N, T = size(Y); b, m, _ = ecarts_types(Y, intra(repeat(series(1, T, phi), N)), N * (T - 1) - 1); (abs(b) .> [1.96, 1.977, 2.045, 2.045, 2.045] .* m)'
end
for (nom, A) in (("niveau", y), ("croissance", dy)), (suf, phi) in (("bruit", 0.0), ("lente", 0.8))
    sortir("placebo_$(nom)_$suf", cles .=> vec(mean(reduce(vcat, [placebo(intra(A), phi) for _ in 1:1000]), dims = 1)))
end
morceau(N, T, phi, c) = (P = series(N, T, phi); sqrt(1 - c) * P .+ sqrt(c) * normales(T)')                                                                                 # partie propre, persistante (phi), et choc commun de variance c
function essai(N, T, phi, c, q1, q2)                                 # vraie pente nulle ; seuils de Student à N - 1, T - 1 et min(N, T) - 1 degrés de liberté (6.5)
    X = morceau(N, T, phi, c); U = morceau(N, T, phi, c); b, m, _ = ecarts_types(intra(U), intra(X), N * (T - 1) - 1); (abs(b) .> [1.96, q1, q2, max(q1, q2), q2] .* m)'
end
for (nom, a...) in (("lent", 40, 20, 0.8, 0.0, 2.0227, 2.0930), ("commun", 40, 20, 0.0, 0.3, 2.0227, 2.0930), ("les_deux", 40, 20, 0.8, 0.3, 2.0227, 2.0930), ("petit", 10, 10, 0.8, 0.3, 2.2622, 2.2622))
    sortir("sim_" * nom, cles .=> vec(mean(reduce(vcat, [essai(a...) for _ in 1:1000]), dims = 1)))                                                                         # 1 000 panels par cas
end
