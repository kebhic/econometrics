# Expériences randomisées, équations (2.1) à (2.9) : variance de Neyman, test de Fisher par permutation, contrôles, taille d'échantillon, hameaux, départs, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270402); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function tirer(n, k); v = collect(1:n); for i in 1:k; j = i + floor(Int, u01() * (n - i + 1)); v[i], v[j] = v[j], v[i]; end; v[1:k]; end   # k personnes tirées au sort parmi n, sans remise
ecart(y, T) = mean(y[T]) - mean(y[.!T])                              # (2.1)
neyman(y, T) = sqrt(var(y[T]) / sum(T) + var(y[.!T]) / sum(.!T))     # (2.2), sans le dernier terme
function permutation(y, T, B)                                        # part des tirages au moins aussi extrêmes (2.3)
    t = abs(ecart(y, T)); n = length(y); k = sum(T); s = sum(y); c = 0; for _ in 1:B; m = sum(y[tirer(n, k)]); c += abs(m / k - (s - m) / (n - k)) >= t - 1e-9; end; c / B
end
function mc(y, X, g = nothing)                                       # moindres carrés ; écarts-types robustes, ou groupés par g
    A = inv(X' * X); b = A * (X' * y); S = X .* (y - X * b); n, k = size(X)
    if g === nothing; f = n / (n - k); else; S = reduce(vcat, [sum(S[g .== j, :], dims = 1) for j in unique(g)]); G = size(S, 1); f = G / (G - 1) * (n - 1) / (n - k); end
    b, sqrt.(diag(f * A * S' * S * A))
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end; lire(f) = (r = readdlm(f, ',', Float64, header = true); Dict(c => r[1][:, j] for (j, c) in enumerate(vec(r[2]))))

const Z = 1.96 + 0.84; ya = [9.0, 7, 8, 5, 6, 4]; Ta = Bool[1, 1, 1, 0, 0, 0]                                                          # six personnes ; puis trois calculs de taille
C = [(c = [i, j, k]; mean(ya[c]) - mean(ya[setdiff(1:6, c)])) for i in 1:6 for j in i+1:6 for k in j+1:6]
sortir("main", ["ecart" => ecart(ya, Ta), "ecart_type" => neyman(ya, Ta), "tirages" => length(C), "p" => mean(abs.(C) .>= 3 - 1e-9), "taille" => 4 * 0.24 * Z^2 / 0.1^2, "taille_hameaux" => 4 * 0.24 * Z^2 / 0.1^2 * (1 + 8 * 0.07), "rognage" => (0.90 - 0.75) / 0.90])

function formation()                                                 # 445 candidats à une formation, tirés au sort
    d = lire("../donnees/formation.csv"); i = d["tirage"] .== 1; c(v) = d[v][i]; y = c("revenu78"); T = c("formation") .== 1; D = Float64.(T); X = hcat(c("age"), c("sans_diplome"), c("marie"), c("revenu74") / 1000, c("revenu75") / 1000); X = X .- mean(X, dims = 1)
    s = neyman(y, T); p = permutation(y, T, 4000); b, e = mc(y, hcat(ones(length(y)), D, X, D .* X))                                    # (2.4)
    sortir("formation", ["effet" => ecart(y, T), "ecart_type" => s, "t" => ecart(y, T) / s, "p_permutation" => p, "ajuste" => b[2], "ecart_ajuste" => e[2], "detectable" => Z * s, "sans_revenu_formes" => 100 * mean(y[T] .== 0), "sans_revenu_autres" => 100 * mean(y[.!T] .== 0)])
    for nom in ("age", "sans_diplome", "marie", "revenu74", "revenu75"); v = c(nom); sortir("equilibre_$nom", ["formes" => mean(v[T]), "autres" => mean(v[.!T]), "t" => ecart(v, T) / neyman(v, T)]); end
end
formation()
function assurance()                                                 # 1 410 riziculteurs, 166 hameaux
    d = lire("../donnees/assurance.csv"); y, D, h = d["achat"], d["defaut"], d["hameau"]; n = length(y); un = ones(n); T = D .== 1; J = unique(h); G = length(J); m = [count(==(j), h) for j in J]; S = [sum(y[h .== j]) for j in J]; Tj = [T[findfirst(==(j), h)] for j in J]
    b, e = mc(y, hcat(un, D)); _, c = mc(y, hcat(un, D), h); entre = sum(m .* (S ./ m .- mean(y)) .^ 2) / (G - 1); dans = sum(sum((y[h .== j] .- mean(y[h .== j])) .^ 2) for j in J) / (n - G); m0 = (n - sum(m .^ 2) / n) / (G - 1); rho = (entre - dans) / (entre + (m0 - 1) * dans)
    t0 = abs(ecart(y, T)); x = 0; for _ in 1:4000; i = tirer(G, sum(Tj)); a, q = sum(S[i]), sum(m[i]); x += abs(a / q - (sum(S) - a) / (n - q)) >= t0 - 1e-9; end       # on tire au sort des hameaux, pas des personnes
    b2, c2 = mc(y, hcat(un, D, d["proches"]), h); b3, c3 = mc(d["proches"], hcat(un, D), h)
    sortir("assurance", ["sans" => 100 * mean(y[.!T]), "avec" => 100 * mean(y[T]), "effet" => 100 * b[2], "simple" => 100 * e[2], "hameaux" => 100 * c[2], "p_permutation" => x / 4000, "rho" => rho, "taille" => n / G, "plan" => (c[2] / e[2])^2, "plan_formule" => 1 + (sum(m .^ 2) / n - 1) * rho, "proches" => 100 * b3[2], "ecart_proches" => 100 * c3[2], "avec_controle" => 100 * b2[2], "ecart_controle" => 100 * c2[2], "detectable" => 100 * Z * c[2]])
    for v in ("catastrophe", "prudence", "seance_longue"); q, r = mc(d[v], hcat(un, D), h); sortir("equilibre_$v", ["avec" => mean(d[v][T]), "sans" => mean(d[v][.!T]), "t" => q[2] / r[2]]); end
end
assurance()
function suivi()                                                     # 5 786 élèves, un an après
    d = lire("../donnees/suivi.csv"); T = d["petite"] .== 1; V = d["revu"] .== 1; y = d["note_an1"]; r1, r0 = mean(V[T]), mean(V[.!T]); q = (r1 - r0) / r1; a = sort(y[T .& V]); k = floor(Int, q * length(a)); w = mean(y[(.!T) .& V])
    sortir("suivi", ["revus_petites" => 100 * r1, "revus_autres" => 100 * r0, "rognage" => 100 * q, "retires" => k, "effet" => mean(a) - w, "ecart_type" => neyman(y[V], T[V]), "bas" => mean(a[1:end-k]) - w, "haut" => mean(a[k+1:end]) - w, "note_revus" => mean(d["note"][V]), "note_partis" => mean(d["note"][.!V])])
end
suivi()

function essai()                                                     # 60 personnes ; effet 1 ; une variable x connue avant explique la moitié du reste
    x = [normale() for _ in 1:60]; y0 = x + [normale() for _ in 1:60]; D = zeros(60); D[tirer(60, 30)] .= 1; o = sortperm(x); B = zeros(60)
    for j in 1:2:59; B[o[j+(u01()<0.5)]] = 1; end                    # par paires : deux voisins de x, un seul traité
    y1 = y0 + D; [ecart(y1, D .== 1), mc(y1, hcat(ones(60), D, x))[1][2], ecart(y0 + B, B .== 1)]
end
F = reduce(hcat, [essai() for _ in 1:400]); f = mean(F, dims = 2); g = sqrt.(mean(F .^ 2, dims = 2) - f .^ 2); for (j, a) in enumerate(("simple", "controle", "paires")); sortir("sim", [a => f[j], a * "_dispersion" => g[j]]); end
P(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2)); dens(z) = exp(-z * z / 2) / sqrt(2 * pi)
for n in (100, 400, 800, 1600); s = 2 / sqrt(n); z = 0.2 / s; p1, p2 = 1 - P(1.96 - z), P(-1.96 - z); sortir("taille_$n", ["puissance" => 100 * (p1 + p2), "exageration" => ((0.2 * p1 + s * dens(1.96 - z)) - (0.2 * p2 - s * dens(-1.96 - z))) / (p1 + p2) / 0.2, "mauvais_signe" => 100 * p2 / (p1 + p2)]); end     # effet vrai : 0,2 écart-type
