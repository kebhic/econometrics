# Test de Hausman et approche de Mundlak, équations (5.1) à (5.10) : production, capital et éducation, 143 pays, 1990 à 2019, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

lignes(Z) = vec(mean(Z, dims = 2)); moyenne(Z) = repeat(lignes(Z), 1, size(Z, 2))                                                                                      # moyenne de l'individu, puis la même répétée à chaque date
mco(Z, y) = (A = inv(Z'Z); b = A * (Z' * y); (b, y - Z * b, A))      # moindres carrés : coefficients, résidus et (Z'Z)^-1
function variances(Y, X, F = [])                                     # variances intra et inter (4.8) ; X : variables qui bougent, F : variables fixes dans le temps
    N, T = size(Y); bw, e, _ = mco(hcat((vec(x - moyenne(x)) for x in X)...), vec(Y - moyenne(Y))); su = sum(e .^ 2) / (N * (T - 1) - length(X)); V = [X; F]
    bb, e, _ = mco(hcat(ones(N), (lignes(v) for v in V)...), lignes(Y)); su, max(T * sum(e .^ 2) / (N - length(V) - 1), su), bw, bb
end
function aleatoire(Y, X, F, su, s1)                                  # effets aléatoires (4.6), variances données ; matrices de variance classique et par grappes
    N, T = size(Y); lam = 1 - sqrt(su / s1); q(Z) = vec(Z - lam * moyenne(Z)); Z = hcat(q(ones(N, T)), (q(v) for v in [X; F])...); b, e, A = mco(Z, q(Y)); n, p = size(Z)
    S = dropdims(sum(reshape(Z .* e, N, T, p), dims = 2), dims = 2); b, su * A, N / (N - 1) * (n - 1) / (n - p) * A * (S'S) * A
end
function mundlak(Y, X, F = [])                                       # on ajoute les moyennes de X (5.6) ; H : Hausman classique (5.4), W : version par grappes (5.9)
    q = length(X); su, s1, _, _ = variances(Y, X, F); b, V, G = aleatoire(Y, [X; moyenne.(X)], F, su, s1); j = 2+q:1+2q; z = 2+2q:length(b); p = b[j]; g = sqrt.(diag(G)); (b = b[2:1+q], pi = p, g_pi = g[j], z = b[z], g_z = g[z], H = p' * (V[j, j] \ p), W = p' * (G[j, j] \ p))
end
etat = Ref(20270205); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-24s %.10g\n", "$(nom)_$c", val); end
X = [1.0 3; 3 5; 5 7]; Y = [3.0 7; 5 5; 7 9]; su, s1, bw, bb = variances(Y, [X]); b, V, _ = aleatoire(Y, [X], [], su, s1); m = mundlak(Y, [X]); Sw = sum((X - moyenne(X)) .^ 2); Sb = 2 * sum((lignes(X) .- 4) .^ 2)   # calcul à la main : trois individus, deux dates
sortir("main", ["H" => (bw[1] - b[2])^2 / (su / Sw - V[2, 2]), "H2" => (bw[1] - bb[2])^2 / (su / Sw + s1 / Sb), "H3" => m.H, "b" => m.b[1], "pi" => m.pi[1]])
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; pays = readdlm("../donnees/pays.csv", ',', header = true)[1]; codes = d[1:30:end, 1]; continent = Dict(pays[i, 1] => pays[i, 3] for i in axes(pays, 1)); col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144)); garde = codes .!= "VEN"   # sans le Venezuela (chapitre 2)
y = log.(col(5) ./ col(8))[garde, :]; k = log.(col(6) ./ col(8))[garde, :]; h = log.(col(9))[garde, :]; af = [1.0 * (continent[c] == "Afrique") for c in codes[garde], t in 1:30]; p = log.(col(7)); r = log.(col(3) ./ col(7))
sans(Z) = Z .- mean(Z, dims = 1)                                     # retire ce qui est commun à l'année
for (nom, f, t, Y, X, F) in (("k", identity, 30, y, [k], []), ("k_an", sans, 30, y, [k], []), ("kh_an", sans, 30, y, [k, h], []), ("afrique", identity, 30, y, [k], [af]), ("afrique_an", sans, 30, y, [k], [af]), ("T2", identity, 2, y, [k], []), ("T5_an", sans, 5, y, [k], []), ("population", identity, 30, r, [p], []), ("prix", identity, 30, log.(col(11)), [r], []))
    c(Z) = f(Z[:, 1:t]); local m = mundlak(c(Y), c.(X), c.(F)); sortir(nom, ["b" => m.b[1], "pi" => m.pi[1], "g_pi" => m.g_pi[1], "H" => m.H, "W" => m.W])
    nom == "kh_an" && sortir(nom, ["b_h" => m.b[2], "pi_h" => m.pi[2], "g_pi_h" => m.g_pi[2]]); isempty(F) || sortir(nom, ["z" => m.z[1], "g_z" => m.g_z[1]])
end
function persistant(N, T, phi)                                       # N séries de T dates, variance 1, chacune liée à la date précédente par phi
    Z = permutedims(reshape(normales(N * T), T, N)); for t in 2:T; Z[:, t] = phi * Z[:, t-1] + sqrt(1 - phi^2) * Z[:, t]; end; Z
end
function essai(N, T, c, phi)                                         # x : 80 % de variance entre individus ; c : lien entre l'effet et x ; vraie pente nulle
    z = normales(N); a = c * z + sqrt(1 - c^2) * normales(N); X = sqrt(0.8) * z .+ sqrt(0.2) * persistant(N, T, phi); Y = a .+ persistant(N, T, phi); su, s1, bw, _ = variances(Y, [X]); b, V, _ = aleatoire(Y, [X], [], su, s1); m = mundlak(Y, [X]); rejet = m.H > 3.8415
    ta = abs(b[2] / sqrt(V[2, 2])) > 1.96; tf = abs(bw[1]) / sqrt(su / sum((X - moyenne(X)) .^ 2)) > 1.96; [rejet m.W>4.0384 ta tf (rejet ? tf : ta)]                     # seuils : khi-deux à 1 degré, puis Fisher (1, 49)
end
for (nom, N, T, c, phi) in (("simple", 50, 10, 0.0, 0.0), ("persistant", 50, 10, 0.0, 0.8), ("faible", 50, 3, 0.2, 0.0), ("fort", 50, 3, 0.5, 0.0))                     # 1 000 panels par cas
    D = vec(mean(reduce(vcat, [essai(N, T, c, phi) for _ in 1:1000]), dims = 1)); sortir("sim_" * nom, ["H" => D[1], "W" => D[2], "alea" => D[3], "fixe" => D[4], "deux_etapes" => D[5]])
end
