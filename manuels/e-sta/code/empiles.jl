# Moindres carrés empilés, équations (2.1) à (2.10) : capital et production par travailleur, 143 pays, 1990 à 2019, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

lignes(Y) = vec(mean(Y, dims = 2)); ecarts(Y) = Y .- lignes(Y)       # moyennes par individu, et écarts à ces moyennes
part_inter(Y) = mean((lignes(Y) .- mean(Y)) .^ 2) / mean((Y .- mean(Y)) .^ 2)                                                              # part de la variance entre les individus (chapitre 1)
rho(E) = ((N, T) = size(E); a = lignes(E); B = T * sum((a .- mean(a)) .^ 2) / (N - 1); W = sum(ecarts(E) .^ 2) / (N * (T - 1)); (B - W) / (B + (T - 1) * W))   # corrélation entre deux dates d'un même individu
function empiler(Y, X)                                               # Y : N x T ; X : liste de tableaux N x T ; une seule régression sur les NT lignes (2.2)
    N, T = size(Y); n = N * T; Z = hcat(ones(n), (vec(x) for x in X)...); p = size(Z, 2); A = inv(Z'Z); b = A * (Z' * vec(Y)); e = vec(Y) - Z * b
    V = A * sum(e .^ 2) / (n - p); S = dropdims(sum(reshape(Z .* e, N, T, p), dims = 2), dims = 2); G = N / (N - 1) * (n - 1) / (n - p) * A * (S'S) * A                      # formule classique (2.4), puis par grappes (2.8)
    b, sqrt.(diag(V)), sqrt.(diag(G)), reshape(e, N, T)
end
etat = Ref(20270202); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-24s %.10g\n", "$(nom)_$c", val); end
X = [1.0 1; 2 2; 3 3]; Y = [1.0 1; 5 5; 3 3]; b, s, g, _ = empiler(Y, [X]); sortir("main", ["b" => b[2], "classique" => s[2], "une_ligne" => empiler(Y[:, 1:1], [X[:, 1:1]])[2][2], "grappes" => g[2]])   # calcul à la main : trois pays, deux années identiques
d = readdlm("../donnees/panel.csv", ',', header = true)[1]; codes = d[1:30:end, 1]; col(j) = permutedims(reshape(Float64.(d[:, j]), 30, 144))
y = log.(col(5) ./ col(8)); k = log.(col(6) ./ col(8)); h = log.(col(9))
b, s, g, _ = empiler(y, [k, h]); sortir("avec_ven", ["b" => b[2], "grappes" => g[2], "b_h" => b[3], "classique_h" => s[3], "grappes_h" => g[3]])            # avec le Venezuela, dont la production est mal mesurée
q = codes .!= "VEN"; codes = codes[q]; y = y[q, :]; k = k[q, :]; h = h[q, :]; annees = [[1.0 * (j == t) for i in 1:143, j in 1:30] for t in 2:30]
function modele(nom, V)
    b, s, g, e = empiler(y, V); sortir(nom, ["b" => b[2], "classique" => s[2], "grappes" => g[2], "R2" => 1 - sum(e .^ 2) / sum((y .- mean(y)) .^ 2), "rho" => rho(e)]); b, s, g, e
end
b, s, g, E = modele("simple", [k]); N, T = size(y); th = part_inter(k)
sortir("facteur", ["theta" => th, "prevu" => sqrt(1 + (T * th - 1) * rho(E)), "observe" => g[2] / s[2]]); sortir("LM", ["LM" => N * T / (2 * (T - 1)) * (sum(sum(E, dims = 2) .^ 2) / sum(E .^ 2) - 1)^2])   # facteur prévu (2.7), test de Breusch et Pagan (2.9)
b, s, g, _ = modele("humain", [k, h]); sortir("humain", ["b_h" => b[3], "classique_h" => s[3], "grappes_h" => g[3]]); modele("annees", [k, annees...])
a = lignes(E); sortir("effets", [[c => a[findfirst(==(c), codes)] for c in ("DZA", "EGY", "TTO", "FRA", "UKR", "TJK")]; "sd" => std(a, corrected = false); "corr_29" => cor(E[:, 1], E[:, 30])])               # effets moyens par pays
for t in (1, 30); r = empiler(y[:, t:t], [k[:, t:t]]); sortir("a$(1989 + t)", ["b" => r[1][2], "se" => r[2][2]]); end                        # une seule année
r = empiler(reshape(lignes(y), :, 1), [reshape(lignes(k), :, 1)]); sortir("inter", ["b" => r[1][2], "se" => r[2][2]]); sortir("intra", ["b" => sum(ecarts(k) .* ecarts(y)) / sum(ecarts(k) .^ 2)])
function panel(N, T, c, th = 0.8, ro = 0.8)                          # vraie pente nulle ; effet individuel sans lien, ou lié à x (2.3)
    a = normales(N); w = normales(N); bruit() = permutedims(reshape(normales(N * T), T, N)); X = sqrt(th) * a .+ sqrt(1 - th) * bruit(); b, s, g, _ = empiler(sqrt(ro) * (c * a + sqrt(1 - c^2) * w) .+ sqrt(1 - ro) * bruit(), [X]); [b[2] s[2] g[2]]
end
for (nom, N, T, c, q) in (("libre", 50, 10, 0.0, 2.0096), ("lie", 50, 10, 0.5, 2.0096), ("peu", 10, 10, 0.0, 2.2622))                      # 1 000 panels
    D = reduce(vcat, [panel(N, T, c) for _ in 1:1000]); t = D[:, 1]; sortir("sim_" * nom, ["b" => mean(t), "sd" => std(t), "classique" => mean(D[:, 2]), "grappes" => mean(D[:, 3]), "rejet" => mean(abs.(t ./ D[:, 2]) .> 1.96), "rejet_g" => mean(abs.(t ./ D[:, 3]) .> q)])
end
