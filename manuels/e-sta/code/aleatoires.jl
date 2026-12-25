# Effets aléatoires, équations (4.1) à (4.12) : production, capital et éducation, 143 pays, 1990 à 2019, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

lignes(Z) = vec(mean(Z, dims = 2)); intra(Z) = Z .- lignes(Z)        # moyenne de chaque individu, et écarts à cette moyenne
mco(Z, y) = (A = inv(Z'Z); b = A * (Z' * y); (b, y - Z * b, A))      # moindres carrés : coefficients, résidus et (Z'Z)^-1
function composantes(Y, X, F = [])                                   # variances estimées (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
    N, T = size(Y); bw, e, _ = mco(hcat((vec(intra(x)) for x in X)...), vec(intra(Y))); su = sum(e .^ 2) / (N * (T - 1) - length(X)); V = [X; F]
    bb, e, _ = mco(hcat(ones(N), (lignes(v) for v in V)...), lignes(Y)); su, max(T * sum(e .^ 2) / (N - length(V) - 1), su), bw, bb
end
function aleatoire(Y, X, F = [])                                     # on retire une partie lambda de la moyenne (4.4), puis moindres carrés (4.6)
    N, T = size(Y); su, s1, bw, bb = composantes(Y, X, F); lam = 1 - sqrt(su / s1); q(Z) = vec(Z .- lam * lignes(Z)); Z = hcat(q(ones(N, T)), (q(v) for v in [X; F])...); b, e, A = mco(Z, q(Y)); n, p = size(Z)
    S = dropdims(sum(reshape(Z .* e, N, T, p), dims = 2), dims = 2); G = N / (N - 1) * (n - 1) / (n - p) * A * (S'S) * A; (b = b, s = sqrt.(su * diag(A)), g = sqrt.(diag(G)), lam = lam, su = su, sa = (s1 - su) / T, s1 = s1, intra = bw, inter = bb)
end
poids(X, m) = (B = size(X, 2) * sum((lignes(X) .- mean(X)) .^ 2) * m.su / m.s1; B / (B + sum(intra(X) .^ 2)))                                                            # poids de la comparaison entre individus dans la pente (4.7)
etat = Ref(20270204); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-24s %.10g\n", "$(nom)_$c", val); end
X = [1.0 3; 3 5; 5 7]; Y = [3.0 7; 5 5; 7 9]; m = aleatoire(Y, [X]); a = 2 * m.sa / m.s1 * (lignes(Y) .- m.b[1] - m.b[2] * lignes(X))                                    # calcul à la main : trois individus, deux dates ; effets prédits (4.10)
sortir("main", ["intra" => m.intra[1], "inter" => m.inter[2], "su" => m.su, "s1" => m.s1, "sa" => m.sa, "lam" => m.lam, "b" => m.b[2], "se" => m.s[2], "poids" => poids(X, m), "mu" => m.b[1], "a_A" => a[1], "a_B" => a[2], "a_C" => a[3]])
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; pays = readdlm("../donnees/pays.csv", ',', header = true)[1]; codes = d[1:30:end, 1]; continent = Dict(pays[i, 1] => pays[i, 3] for i in axes(pays, 1)); col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144)); garde = codes .!= "VEN"   # sans le Venezuela (chapitre 2)
y = log.(col(5) ./ col(8))[garde, :]; k = log.(col(6) ./ col(8))[garde, :]; h = log.(col(9))[garde, :]; af = [1.0 * (continent[c] == "Afrique") for c in codes[garde], t in 1:30]
sans(Z) = Z .- mean(Z, dims = 1)                                     # retire ce qui est commun à l'année
for (nom, V, F) in (("k", [k], []), ("kh", [k, h], []), ("afrique", [k], [af])), (f, suf) in ((identity, ""), (sans, "_an"))
    local m = aleatoire(f(y), f.(V), f.(F)); sortir(nom * suf, ["lam" => m.lam, "b_k" => m.b[2], "g_k" => m.g[2]])
    nom == "k" && sortir(nom * suf, ["intra" => m.intra[1], "inter" => m.inter[2], "poids" => poids(f(k), m), "su" => m.su, "sa" => m.sa, "s_k" => m.s[2]])
    nom == "kh" && sortir(nom * suf, ["b_h" => m.b[3], "g_h" => m.g[3], "intra_h" => m.intra[2], "inter_h" => m.inter[3]])
    nom == "afrique" && sortir(nom * suf, ["b" => m.b[3], "g" => m.g[3], "inter" => m.inter[3]])
end
for t in (2, 5, 10); local m = aleatoire(y[:, 1:t], [k[:, 1:t]]); sortir("T$t", ["lam" => m.lam, "b" => m.b[2], "intra" => m.intra[1], "inter" => m.inter[2], "poids" => poids(k[:, 1:t], m)]); end         # les t premières années seulement
p = log.(col(7)); m = aleatoire(log.(col(3) ./ col(7)), [p]); sortir("population", ["lam" => m.lam, "b" => m.b[2], "g" => m.g[2], "intra" => m.intra[1], "inter" => m.inter[2], "poids" => poids(p, m)])    # 144 pays, comme au chapitre 1
ecran(N, T) = permutedims(reshape(normales(N * T), T, N))
function panel(c, N = 50, T = 3)                                     # 50 individus, 3 dates, vraie pente nulle ; x : 80 % de variance entre individus ; c : lien entre l'effet et x (4.11)
    z = normales(N); a = c * z + sqrt(1 - c^2) * normales(N); X = sqrt(0.8) * z .+ sqrt(0.2) * ecran(N, T); Y = a .+ ecran(N, T); m = aleatoire(Y, [X])
    [mco(hcat(ones(N * T), vec(X)), vec(Y))[1][2] m.intra[1] m.b[2] abs(m.b[2] / m.s[2])>1.976 abs(m.b[2] / m.g[2])>2.0096]
end
for (nom, c) in (("libre", 0.0), ("lie", 0.5))                       # 1 000 panels
    D = reduce(vcat, [panel(c) for _ in 1:1000]); mo = vec(mean(D, dims = 1)); sd = vec(std(D, dims = 1)); sortir("sim_" * nom, ["empile" => mo[1], "fixe" => mo[2], "alea" => mo[3], "sd_empile" => sd[1], "sd_fixe" => sd[2], "sd_alea" => sd[3], "rejet" => mo[4], "rejet_g" => mo[5]])
end
