# Logit multinomial, conditionnel et emboîté, équations (5.1) à (5.9) : maximum de vraisemblance, valeur du temps, test de Hausman et McFadden, scénarios, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

# X : un vecteur, un tableau par choix ; une ligne par personne, une colonne par variable
utilite(X, b) = reduce(hcat, [x * b for x in X])
moyenne(X, p) = sum(p[:, j] .* X[j] for j in eachindex(X))
prise(X, y) = reduce(vcat, [X[y[i]][i:i, :] for i in eachindex(y)])                                                                  # variables du choix observé
vrais(p, y) = sum(log(p[i, y[i]]) for i in eachindex(y))
proba(X, b, garde = trues(length(X))) = (v = utilite(X, b); v[:, .!garde] .= -1e9; e = exp.(v .- maximum(v, dims = 2)); e ./ sum(e, dims = 2))                  # probabilités du logit (5.3) ; garde : choix possibles
function logit(y, X, garde = trues(length(X)))                       # Newton sur (5.4) ; rend les coefficients, la matrice des variances, la log-vraisemblance
    b = zeros(size(X[1], 2)); x = prise(X, y); info(p, m) = sum(X[j]' * (p[:, j] .* X[j]) for j in eachindex(X)) - m' * m
    for _ in 1:100; p = proba(X, b, garde); m = moyenne(X, p); pas = info(p, m) \ vec(sum(x - m, dims = 1)); b += pas; maximum(abs, pas) < 1e-11 && break; end
    p = proba(X, b, garde); b, inv(info(p, moyenne(X, p))), vrais(p, y)
end
function nid(X, t)                                                   # logit emboîté (5.7) : le premier choix est seul, les autres sont dans un nid ; t : coefficients, puis lambda
    l = t[end]; v = utilite(X, t[1:end-1]); w = v[:, 2:end] / l; m = maximum(w, dims = 2); I = vec(m + log.(sum(exp.(w .- m), dims = 2))); q = exp.(w .- I); g = 1 ./ (1 .+ exp.(v[:, 1] - l * I)); hcat(1 .- g, g .* q), q, g, I, v
end
function score(y, X, t)                                              # log-vraisemblance (5.8) et ses dérivées
    p, q, g, I, v = nid(X, t); l = t[end]; s = Float64.(y .> 1); x = moyenne(X[2:end], q); u = vec(sum(q .* v[:, 2:end], dims = 2)); c = [v[i, y[i]] for i in eachindex(y)]
    db = s .* (prise(X, y) / l + (l - 1) / l * x) + (1 .- s) .* X[1] - g .* x - (1 .- g) .* X[1]; dl = s .* (-c / l^2 + I + (1 - l) / l^2 * u) - g .* (I - u / l); vrais(p, y), [vec(sum(db, dims = 1)); sum(dl)]
end
function emboite(y, X, t)                                            # Newton ; la dérivée seconde est calculée par différences du score
    k = length(t); pointe(j) = [i == j ? 1e-4 : 0.0 for i in 1:k]; courbure(t) = reduce(hcat, [(score(y, X, t + pointe(j))[2] - score(y, X, t - pointe(j))[2]) / 2e-4 for j in 1:k]); l, g = score(y, X, t)
    for _ in 1:100
        H = courbure(t); pas = (H + H') \ (-2 * g); a = 1.0; dot(pas, g) < 0 && (pas = g / maximum(abs, g) / 10)                      # le sommet n'est pas dans cette direction : on suit la pente
        local u, n, h
        while true; u = t + a * pas; n, h = u[end] > 0.02 ? score(y, X, u) : (-Inf, g); (n >= l - 1e-10 || a < 1e-8) && break; a /= 2; end
        t, l, g = u, n, h; maximum(abs, a * pas) < 1e-10 && break
    end
    H = courbure(t); t, inv(-(H + H') / 2), l
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

v = [-0.05 * 20 - 0.02 * 60, -0.05 * 50 - 0.02 * 30, -0.05 * 30 - 0.02 * 40]; p = exp.(v) / sum(exp.(v))                              # calcul à la main : bus, voiture, train ; puis un second bus
sortir("main", ["bus" => p[1], "voiture" => p[2], "train" => p[3], "valeur_heure" => 60 * 0.02 / 0.05, "voiture_sans_train" => p[2] / (p[1] + p[2]), "deux_bus_logit" => 2 / 3, "deux_bus_nid" => 2^0.3 / (1 + 2^0.3)])
d = readdlm("../donnees/transport.csv", ',', Float64, header = true)[1]; M = ["avion", "train", "bus", "voiture"]; y = Int.(d[:, 1]); n = length(y); r = d[:, 2] / 10; A, C, D = d[:, 4:7] / 60, d[:, 8:11] / 10, d[:, 12:15] / 60       # 210 voyages entre Sydney et Melbourne ; attente et durée en heures, coût en dizaines de dollars, revenu en dizaines de milliers
K = [repeat([Float64(i == j) for i in 1:3]', n) for j in 1:4]; avec(r) = [hcat(k, k .* r) for k in K]; sortir("parts", M .=> [mean(y .== j) for j in 1:4])
b, S, l = logit(y, avec(r)); f = vec(mean(proba(avec(r .+ 1), b) - proba(avec(r), b), dims = 1))
sortir("multinomial", ["constante_" .* M[1:3] .=> b[1:3]; "revenu_" .* M[1:3] .=> b[4:6]; "ecart_" .* M[1:3] .=> sqrt.(diag(S))[4:6]; "vrais" => l; "LR" => 2 * (l - logit(y, K)[3]); "effet_" .* M .=> f])
table(A, C, D) = [hcat(K[j], A[:, j], C[:, j], D[:, j], j == 1 ? r : zeros(n)) for j in 1:4]; noms = ["c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion"]; X = table(A, C, D); b, S, l = logit(y, X)
sortir("conditionnel", [noms .=> b; "vrais" => l]); sortir("ecart", noms .=> sqrt.(diag(S)))
valeur(b, S, j) = (g = zeros(length(b)); g[j] = 1 / b[5]; g[5] = -b[j] / b[5]^2; (10 * b[j] / b[5], 10 * sqrt(g' * S * g)))            # valeur d'une heure (5.5), en dollars, et son écart-type
sortir("valeur", ["duree", "ecart_duree", "attente", "ecart_attente"] .=> [valeur(b, S, 6)...; valeur(b, S, 4)...])
s = y .> 1; c, Q, _ = logit(y[s], [x[s, 2:6] for x in X], BitVector([0, 1, 1, 1])); u = c - b[2:6]; Q = Q - S[2:6, 2:6]                 # test de Hausman et McFadden (5.6), sans l'avion
sortir("HM", ["T" => u' * (Q \ u); "minimum" => minimum(eigvals(Symmetric(Q))); ["train", "bus", "attente", "cout", "duree"] .=> c])
t, W, m = emboite(y, X, [b; 1.0]); sortir("emboite", [[noms; "lambda"] .=> t; "vrais" => m; "LR" => 2 * (m - l)]); sortir("ecart_nid", [noms; "lambda"] .=> sqrt.(diag(W))); sortir("valeur_nid", ["duree", "ecart_duree"] .=> collect(valeur(t, W, 6)))
plus(Z, j, a) = (z = copy(Z); z[:, j] .+= a; z)
for (nom, Z) in (("train_rapide", table(A, C, plus(D, 2, -2))), ("avion_cher", table(A, plus(C, 1, 2), D)))                           # deux scénarios : un train plus rapide de deux heures ; un avion plus cher de vingt dollars
    sortir(nom, ["logit_" .* M .=> vec(mean(proba(Z, b) - proba(X, b), dims = 1)); "nid_" .* M .=> vec(mean(nid(Z, t)[1] - nid(X, t)[1], dims = 1))])
end

etat = Ref(20270305); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
function essai(vrai)                                                 # 500 personnes, trois choix ; le premier est seul, les deux autres sont dans un nid, lambda 0,4
    x = permutedims(reshape([(a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())) for _ in 1:1500], 3, 500)); X = [hcat(fill(Float64(j == 1), 500), x[:, j]) for j in 1:3]; p = nid(X, vrai)[1]; z = [u01() for _ in 1:500]
    y = 1 .+ (z .> p[:, 1]) .+ (z .> p[:, 1] + p[:, 2]); b, _, l = logit(y, X); t, W, m = emboite(y, X, [b; 1.0]); Z = [X[1], plus(X[2], 2, 1), X[3]]; ecart(P, Q) = (a = vec(mean(P - Q, dims = 1)); a[1] / a[2])
    [t[3], abs(t[3] - 0.4) < 1.96 * sqrt(W[3, 3]), 2 * (m - l) > 3.841458821, ecart(nid(Z, vrai)[1], p), ecart(proba(Z, b), proba(X, b)), ecart(nid(Z, t)[1], nid(X, t)[1]), t[2]]
end
F = reduce(hcat, [essai([0.5, -1.0, 0.4]) for _ in 1:200]); sortir("sim", [["lambda", "couverture", "rejet", "vient_vrai", "vient_logit", "vient_nid", "pente"] .=> vec(mean(F, dims = 2)); "dispersion" => std(F[1, :], corrected = false)])
