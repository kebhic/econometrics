# Modèles ordonnés, équations (4.1) à (4.9) : seuils, maximum de vraisemblance par la méthode de Newton, effets par niveau, test des pentes parallèles, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

L(z) = 1 / (1 + exp(-z))
Phi(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2))                                                    # fonction de répartition de la loi normale
function courbe(z, loi)                                              # fonction de répartition, densité, dérivée de la densité
    if loi == "logit"; f = L.(z) .* L.(-z); return L.(z), f, f .* (L.(-z) - L.(z)); end
    f = exp.(-z .^ 2 / 2) / sqrt(2 * pi); Phi.(z), f, -z .* f
end
function ordonne(y, X, w = ones(length(y)), loi = "logit")           # Newton sur la log-vraisemblance (4.4) ; rend les pentes puis les seuils, la matrice des variances, la log-vraisemblance
    J = Int(maximum(y)); B = hcat(-X, [Float64(v == j) for v in y, j in 1:J-1]); A = hcat(-X, [Float64(v == j + 1) for v in y, j in 1:J-1]); haut = 40.0 * (y .== J); bas = -40.0 * (y .== 1)                 # les deux bouts valent plus et moins l'infini : 40 suffit
    part = [sum(w[y .<= j]) for j in 1:J-1] / sum(w); t = [zeros(size(X, 2)); log.(part ./ (1 .- part))]
    function etat(t)
        Fb, fb, db = courbe(B * t + haut, loi); Fa, fa, da = courbe(A * t + bas, loi); p = Fb - Fa; M = B' * (w .* fb .* fa ./ p .^ 2 .* A)
        B' * (w .* fb ./ p) - A' * (w .* fa ./ p), B' * (w .* (db ./ p - (fb ./ p) .^ 2) .* B) - A' * (w .* (da ./ p + (fa ./ p) .^ 2) .* A) + M + M', p
    end
    for _ in 1:100; g, H, _ = etat(t); pas = H \ g; t -= pas; maximum(abs, pas) < 1e-11 && break; end
    _, H, p = etat(t); t, inv(-H), sum(w .* log.(p))
end
function niveaux(t, X, J)                                            # probabilité de chaque niveau (4.2), et sa dérivée pour chaque coefficient
    n, k = size(X); F = [zeros(n)]; G = [zeros(n, k + J - 1)]
    for j in 1:J-1; s = hcat(-X, repeat([Float64(i == j) for i in 1:J-1]', n)); f = L.(s * t); push!(F, f); push!(G, f .* (1 .- f) .* s); end
    push!(F, ones(n)); push!(G, zeros(n, k + J - 1)); [F[j+1] - F[j] for j in 1:J], [G[j+1] - G[j] for j in 1:J]
end
function effets(t, V, X0, X1, J, w)                                  # effet moyen du passage de X0 à X1 sur chaque niveau (4.6), et son écart-type
    (p, g), (q, h) = niveaux(t, X0, J), niveaux(t, X1, J); w = w / sum(w)
    r = Pair{String, Float64}[]; for j in 1:J; d = (h[j] - g[j])' * w; push!(r, "n$j" => w' * (q[j] - p[j]), "e$j" => sqrt(d' * V * d)); end; r
end
function logit(y, X, w)                                              # logit à deux réponses, avec des poids (chapitre 2)
    b = zeros(size(X, 2)); local I, p
    for _ in 1:100; p = L.(X * b); I = inv(X' * (w .* p .* (1 .- p) .* X)); pas = I * (X' * (w .* (y - p))); b += pas; maximum(abs, pas) < 1e-11 && break; end
    b, I, p
end
function coupures(y, X, w)                                           # un logit par coupure (4.7), puis test de Brant (4.8) : toutes les pentes, et chaque variable
    J = Int(maximum(y)); k = size(X, 2); Z = hcat(ones(length(y)), X); S = [logit(Float64.(y .> j), Z, w) for j in 1:J-1]; C = zeros((J - 1) * k, (J - 1) * k)
    for a in 1:J-1, b in a:J-1; c = (S[a][2] * (Z' * (w .* S[b][3] .* (1 .- S[a][3]) .* Z)) * S[b][2])[2:end, 2:end]; i, j = (a - 1) * k .+ (1:k), (b - 1) * k .+ (1:k); C[i, j] = c; C[j, i] = c'; end
    b = reduce(vcat, [s[1][2:end] for s in S]); D = kron(hcat(ones(J - 2), -Matrix(1.0I, J - 2, J - 2)), Matrix(1.0I, k, k)); d = D * b; W = D * C * D'
    seul = [(i = v:k:length(d); d[i]' * (W[i, i] \ d[i])) for v in 1:k]; permutedims(reshape(b, k, J - 1)), permutedims(reshape(sqrt.(diag(C)), k, J - 1)), d' * (W \ d), seul
end
change(X, j, v) = (Z = copy(X); Z[:, j] .= v; Z)
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

y = [1.0, 2, 3, 1, 2, 3]; deux = reshape([0.0, 0, 0, 1, 1, 1], 6, 1); t, V, v = ordonne(y, deux, [40.0, 30, 30, 20, 30, 50]); p = niveaux(t, [0.0; 1.0;;], 3)[1]
sortir("main", ["cote_1" => log(2 / 3 / 0.25); "cote_2" => log(7 / 3); "pente" => t[1]; "ecart" => sqrt(V[1, 1]); "seuil_1" => t[2]; "seuil_2" => t[3]; ["p$(j)_$n" => p[j][i] for (i, n) in enumerate(("A", "B")) for j in 1:3]])
g, tete = readdlm("../donnees/logement.csv", ',', Float64, header = true); noms = vec(tete)[2:7]; y, X, w = g[:, 1], g[:, 2:7], g[:, 8]; t, V, v = ordonne(y, X, w); u, _, vp = ordonne(y, X, w, "probit")         # 1 681 locataires, Copenhague
sortir("logement", [[noms; "seuil_1"; "seuil_2"] .=> t; "vrais" => v; "vrais_probit" => vp]); sortir("ecart", noms .=> sqrt.(diag(V))[1:6]); sortir("probit", noms .=> u[1:6])
Z = hcat(ones(length(y)), X); sortir("droite", noms .=> ((Z' * (w .* Z)) \ (Z' * (w .* y)))[2:end])                                                           # droite sur les codes 1, 2, 3
Z = change(change(X, 1, 0), 2, 0); sortir("effet_influence", effets(t, V, Z, change(Z, 2, 1), 3, w)); Z = change(change(change(X, 3, 0), 4, 0), 5, 0); sortir("effet_terrasse", effets(t, V, Z, change(Z, 5, 1), 3, w)); sortir("effet_contacts", effets(t, V, change(X, 6, 0), change(X, 6, 1), 3, w))
p = niveaux(t, [0.0 0 0 0 1 0; 0 1 0 0 0 1], 3)[1]; sortir("profil", ["$(n)_$j" => p[j][i] for (i, n) in enumerate(("moins", "plus")) for j in 1:3])
b, e, T, s = coupures(y, X, w); sortir("brant_logement", ["total" => T; ["$(n)_$j" => b[j, i] for (i, n) in enumerate(noms) for j in 1:2]])

g, tete = readdlm("../donnees/sante.csv", ',', Float64, header = true); noms = vec(tete)[2:6]; y, X = g[:, 1], g[:, 2:6]; w = ones(length(y)); t, V, v = ordonne(y, X)                                          # 3 307 adultes, États-Unis, années 1970
sortir("sante", [[noms; ["seuil_$j" for j in 1:3]] .=> t; "vrais" => v]); sortir("ecart_sante", noms .=> sqrt.(diag(V))[1:5])
m = effets(t, V, X, change(X, 1, X[:, 1] .+ 4), 4, w); sortir("effet_revenu", m); sortir("effet_etudes", effets(t, V, X, change(X, 2, X[:, 2] .+ 4), 4, w))
b, e, T, s = coupures(y, X, w); sortir("brant_sante", ["total" => T; "test_" .* noms .=> s])
for j in 1:3; sortir("coupure_$j", [noms .=> b[j, :]; "ecart_revenu" => e[j, 1]; "ecart_etudes" => e[j, 2]]); end
for j in 1:3; U = hcat(w, X); c = logit(Float64.(y .> j), U, w)[1]; sortir("depasser", ["commune_$j" => sum(m[2i-1][2] for i in j+1:4), "propre_$j" => mean(L.(U * c .+ 4 * c[2]) - L.(U * c))]); end                    # 4 000 dollars de plus : chance de dépasser chaque niveau, avec une pente commune puis avec trois pentes

for (nom, h) in (("hautes", [0.5, 1.5]), ("basses", [-1.5, -0.5]))   # même satisfaction moyenne, mais le groupe B est deux fois plus dispersé
    F(s) = diff([0; Phi.(h / s); 1]); sortir("disperse_" * nom, ["probit_B" => ordonne([1.0, 2, 3, 1, 2, 3], deux, [F(1); F(2)], "probit")[1][1], "A3" => F(1)[3], "B3" => F(2)[3]])
end
etat = Ref(20270304); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
D = zeros(300, 5)
for i in 1:300                                                       # 300 fois 400 personnes ; pente vraie 0,8 ; quatre niveaux, seuils -1, 0,5 et 2
    local x, s, y, t, V, Z; x = zeros(400); s = zeros(400); for k in 1:400; a = u01(); c = u01(); z = u01(); x[k] = sqrt(-2 * log(a)) * cos(2 * pi * c); s[k] = 0.8 * x[k] + log(z / (1 - z)); end
    y = 1.0 .+ (s .> -1) .+ (s .> 0.5) .+ (s .> 2); t, V, _ = ordonne(y, x[:, :]); Z = hcat(ones(400), x)
    D[i, :] = [t[1], abs(t[1] - 0.8) < 1.96 * sqrt(V[1, 1]), logit(Float64.(y .> 2), Z, ones(400))[1][2], logit(Float64.(y .> 3), Z, ones(400))[1][2], ordonne(max.(y, 2) .- 1, x[:, :])[1][1]]
end
m = vec(mean(D, dims = 1)); s = vec(std(D, dims = 1, corrected = false))
sortir("sim", ["quatre" => m[1], "couverture" => m[2], "coupe_2" => m[3], "coupe_3" => m[4], "trois" => m[5], "dispersion_quatre" => s[1], "dispersion_coupe_2" => s[3], "dispersion_coupe_3" => s[4], "dispersion_trois" => s[5]])
