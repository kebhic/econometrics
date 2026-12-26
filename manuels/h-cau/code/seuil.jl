# Régression sur discontinuité, équations (7.1) à (7.9) : droites locales, fenêtre, courbure, programme PANES, élections serrées, tricheurs, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270407); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
plan(x, T, h, p) = (m = abs.(x) .< h; z = x[m]; t = 1.0 * T[m]; P = z .^ (1:p)'; X = [t ones(length(z)) P t .* P]; w = 1 .- abs.(z) ./ h; (m, X, w, inv(X' * (w .* X))))                                   # (7.4) : noyau triangulaire, un polynôme de degré p de chaque côté
function saut(y, x, T, h, p, g = 1:length(x))                        # saut au seuil, écart-type groupé par g, nombre d'observations
    m, X, w, A = plan(x, T, h, p); v = y[m]; b = A * (X' * (w .* v)); S = X .* (w .* (v - X * b)); n, k = size(X); D = Dict{Any,Vector{Float64}}(); for (i, c) in enumerate(g[m]); D[c] = get(D, c, zeros(k)) + S[i, :]; end
    G = length(D); Q = sum(s * s' for s in values(D)); (b[1], sqrt((A * Q * A)[1, 1] * G / (G - 1) * (n - 1) / (n - k)), n)
end
function fenetre(y, x, T, h)                                         # (7.6) : fenêtre qui équilibre biais et variance, avec un ajustement pilote de degré 2 sur la fenêtre h
    m = abs.(x) .< h; r = map((true, false)) do k; i = m .& (T .== k); X = x[i] .^ (0:2)'; b = (X' * X) \ (X' * y[i]); (2 * b[3], sum(abs2, y[i] - X * b) / (sum(i) - 3)); end
    D = r[1][1] - r[2][1]; ["courbure" => D, "fenetre" => (480 * (r[1][2] + r[2][2]) / (sum(m) / (2 * h) * D^2))^0.2]
end
function densite(c, x, pas, h)                                       # (7.9) : saut du logarithme de la densité, droites locales sur l'histogramme
    f = map((-1, 1)) do s; i = (s * x .> 0) .& (abs.(x) .< h); w = 1 .- abs.(x[i]) ./ h; X = x[i] .^ (0:1)'; ((X' * (w .* X)) \ (X' * (w .* c[i])))[1] / (sum(c) * pas); end
    ["saut" => log(f[1] / f[2]), "ecart_type" => sqrt(4.8 / (sum(c) * h) * sum(1 ./ f))]
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
deux(r) = ["saut" => r[1], "ecart_type" => r[2]]

function exemple()                                                   # quatre ménages, seuil de 20 ; puis une aide mal suivie ; puis 60 et 40 ménages près du seuil
    x = [-4.0, -2, 2, 4]; y = [14.0, 13, 8, 7]; d = ([x .< 0 ones(4) x (x .< 0) .* x] \ y)[1]; sortir("main", ["moyennes" => mean(y[1:2]) - mean(y[3:4]), "saut" => d, "flou" => d / (0.8 - 0.2), "z" => (60 - 50) / sqrt(100 / 4)])
end
exemple()
function panes()                                                     # programme PANES, Uruguay
    M = readdlm("../donnees/panes.csv", ',', header = true)[1]; x = Float64.(M[:, 1]); T = x .< 0; y = Float64.(M[:, 4]); sortir("panes", ["aides" => sum(T), "autres" => sum(.!T), "moyenne_aides" => mean(y[T]), "moyenne_autres" => mean(y[.!T])])
    for p in 1:2, h in (0.005, 0.01, 0.015, 0.02); r = saut(y, x, T, h, p, x); sortir("panes_d$(p)_h$(round(Int, 1000 * h))", [deux(r); "menages" => r[3]]); end
    sortir("panes", fenetre(y, x, T, 0.02)); i = abs.(x) .>= 0.001; sortir("panes_beignet", deux(saut(y[i], x[i], T[i], 0.02, 1, x[i])))
    for (c, j) in (("age", 3), ("etudes", 2)); i = M[:, j] .!= ""; sortir("panes_$c", deux(saut(Float64.(M[i, j]), x[i], T[i], 0.02, 1, x[i]))); end
    for c in (-0.01, 0.01); i = T .== (c < 0); sortir("panes_faux_" * (c < 0 ? "bas" : "haut"), deux(saut(y[i], x[i] .- c, x[i] .< c, 0.01, 1, x[i]))); end
    M = readdlm("../donnees/panes_densite.csv", ',', Float64, header = true)[1]; z = M[:, 1] .+ 0.00025; c = M[:, 2]; sortir("densite", ["menages" => sum(c), "juste_avant" => sum(c[-0.001 .< z .< 0]), "juste_apres" => sum(c[0 .< z .< 0.001])])
    for h in (0.01, 0.02); sortir("densite_h$(round(Int, 1000 * h))", densite(c, z, 0.0005, h)); end
end
panes()
function elus()                                                      # élections serrées, Chambre des représentants, 1948 à 1990
    M = readdlm("../donnees/elections.csv", ',', Float64, header = true)[1]; x = M[:, 3]; T = x .> 0; g = M[:, 1]; y = M[:, 5]
    for p in 1:2, h in (2, 5, 10); r = saut(y, x, T, h, p, g); sortir("elus_d$(p)_h$h", [deux(r); "votes" => r[3]]); end
    sortir("elus", fenetre(y, x, T, 10)); sortir("elus_avant", deux(saut(M[:, 4], x, T, 5, 1, g)))
end
elus()
function simulation()                                                # aucun saut, mais une courbure à droite
    N = 500; x = ((1:N) .- 0.5) ./ 250 .- 1; T = x .> 0; Y = [normale() for _ in 1:N, _ in 1:1000]' .+ (T .* 3 .* x .^ 2)'
    for (nom, h, p) in (("h20", 0.2, 1), ("h50", 0.5, 1), ("h100", 1.0, 1), ("h100_d2", 1.0, 2), ("h100_d5", 1.0, 5))
        m, X, w, A = plan(x, T, h, p); H = A * (w .* X)'; L = H[1, :]; V = Y[:, m]; E = V * L; U = V - V * H' * X'; n = length(L); S = sqrt.((U .^ 2) * (L .^ 2) .* n ./ (n - size(X, 2)))
        sortir("sim_$nom", ["biais" => round(mean(E), digits = 8), "dispersion" => std(E), "couverture" => 100 * mean(abs.(E) .<= 1.96 .* S)])
    end
    sortir("sim", ["fenetre" => (480 * 2 / (N / 2 * 6^2))^0.2])
end
simulation()
function tricheurs()                                                 # 30 % de ménages rusés ; ceux qui dépassent le seuil de peu déclarent moins
    N = 4000; V = zeros(N, 3); for i in 1:N; a = 2 * u01() - 1; b = u01(); V[i, :] = [a, b, normale()]; end; ruse = V[:, 2] .< 0.3; y = 1 .+ 0.5 .* V[:, 1] .+ ruse .+ V[:, 3]
    x = V[:, 1]; i = ruse .& (0 .< x .< 0.2); q = saut(y, x, x .< 0, 0.5, 1); x = ifelse.(i, -x ./ 2, x); b = saut(y, x, x .< 0, 0.5, 1); c = zeros(40); for v in x; c[floor(Int, (v + 1) * 20)+1] += 1; end; d = densite(c, ((1:40) .- 0.5) ./ 20 .- 1, 0.05, 0.5)
    sortir("ruse", ["sans" => q[1], "sans_ecart_type" => q[2], "avec" => b[1], "avec_ecart_type" => b[2], "menages_deplaces" => sum(i), "densite" => d[1][2], "densite_ecart_type" => d[2][2]])
end
tricheurs()
