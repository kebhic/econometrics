# Effets marginaux et qualité de l'ajustement, équations (3.1) à (3.10) : effets moyens, méthode delta, pseudo-R2, Brier, seuils, aire sous la courbe, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

L(z) = 1 / (1 + exp(-z))
function logit(y, X)                                                 # maximum de vraisemblance par la méthode de Newton (chapitre 2)
    b = zeros(size(X, 2))
    for _ in 1:100; p = L.(X * b); pas = (X' * (p .* (1 .- p) .* X)) \ (X' * (y - p)); b += pas; maximum(abs, pas) < 1e-11 && break; end
    p = L.(X * b); b, inv(X' * (p .* (1 .- p) .* X)), p
end
avec(c...) = hcat(ones(size(c[1], 1)), c...)                         # ajoute la constante
moyennes(Z) = vec(mean(Z, dims = 1))
function continu(b, V, X, C)                                         # effet moyen d'une petite hausse (3.2) et son écart-type (3.4) ; C : dérivée de chaque ligne de X
    p = L.(X * b); f = p .* (1 .- p); c = C * b; g = moyennes(f .* (1 .- 2p) .* c .* X + f .* C); mean(f .* c), sqrt(g' * V * g)
end
function discret(b, V, X0, X1)                                       # effet moyen du passage de X0 à X1 (3.3)
    p = L.(X0 * b); q = L.(X1 * b); g = moyennes(q .* (1 .- q) .* X1 - p .* (1 .- p) .* X0); mean(q - p), sqrt(g' * V * g)
end
aire(y, p) = (d = p[y.==1] .- p[y.==0]'; mean((d .> 0) + 0.5 * (d .== 0)))                                                          # part des paires bien classées (3.9) ; une égalité compte pour un demi
function qualite(y, p)                                               # pseudo-R2 (3.6), Brier (3.7), aire (3.9), test de Hosmer et Lemeshow avec dix groupes
    n = length(y); m = mean(y); l0 = n * (m * log(m) + (1 - m) * log(1 - m)); o = sortperm(p); g = floor.(Int, 10 * (0:n-1) / n); h = 0.0
    for j in 0:9; i = o[g.==j]; h += (sum(y[i]) - sum(p[i]))^2 / (length(i) * mean(p[i]) * (1 - mean(p[i]))); end
    ["pseudo_R2" => 1 - sum(log.(ifelse.(y .== 1, p, 1 .- p))) / l0, "brier" => mean((y - p) .^ 2), "aire" => aire(y, p), "HL" => h]
end
seuil(y, p, s) = (o = p .> s; ["sensibilite" => mean(o[y.==1]), "specificite" => mean(.!o[y.==0]), "exact" => mean(o .== (y .== 1)), "precision" => mean(y[o])])   # sensibilité, spécificité, part de bonnes réponses (3.8), justesse des alertes
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

p = [0.8, 0.6, 0.3, 0.7, 0.4, 0.2, 0.1]; y = [1.0, 1, 1, 0, 0, 0, 0]; q = [0.9, 0.5, 0.1]                                         # calcul à la main : trois effets, puis sept prévisions
sortir("main", ["effet" => mean(q .* (1 .- q) * 2); "brier" => mean((y - p) .^ 2); "aire" => aire(y, p); seuil(y, p, 0.5)[1:3]])

d, tete = readdlm("../donnees/activite.csv", ',', Float64, header = true); y = d[:, 1]; X = avec(d[:, 2:7], d[:, 6] .^ 2); noms = vec(tete)[2:7]; b, V, p = logit(y, X)                                             # activité de 753 femmes mariées, 1975
m = moyennes(X); m[8] = m[6]^2; pm = L(dot(m, b)); E = zeros(6, 3)
for j in 1:6
    C = zeros(size(X)); C[:, j+1] .= 1; c = b[j+1]
    if noms[j] == "experience"; C[:, 8] = 2 * X[:, 6]; c = b[6] + 2 * b[8] * m[6]; end                                              # l'expérience entre deux fois dans la courbe (3.5)
    E[j, 1:2] .= continu(b, V, X, C); E[j, 3] = pm * (1 - pm) * c
end
for (k, nom) in enumerate(("effet", "ecart", "femme_moyenne")); sortir(nom, noms .=> E[:, k]); end
change(j, v) = (Z = copy(X); Z[:, j] .= v; Z)
u, su = discret(b, V, change(2, 0), change(2, 1)); w, sw = discret(b, V, change(2, 1), change(2, 2)); t, st = discret(b, V, X, change(5, X[:, 5] .+ 4)); e = L.(change(2, 1) * b) - L.(change(2, 0) * b)
sortir("discret", ["premier_enfant" => u, "ecart_premier" => su, "deuxieme_enfant" => w, "ecart_deuxieme" => sw, "quatre_ans" => t, "ecart_quatre" => st, "plus_fort" => minimum(e), "plus_faible" => maximum(e)])
sortir("activite", [qualite(y, p); seuil(y, p, 0.5)[1:3]])

d = readdlm("../donnees/credit.csv", ',', Float64, header = true)[1]; y = d[:, 1]; pair = iseven.(eachindex(y))                     # 2 380 demandes de crédit ; une sur deux sert à estimer, l'autre à juger
for (nom, v) in (("charges", [2]), ("trois", [2, 3, 5]), ("quatre", [2, 3, 5, 4]))
    local X = avec(d[:, v]); local p = logit(y, X)[3]; local q = L.(X[pair, :] * logit(y[.!pair], X[.!pair, :])[1]); sortir("credit_" * nom, [qualite(y, p); "aire_nouvelle" => aire(y[pair], q)])
    if nom == "quatre"; for (k, s) in ((50, 0.5), (20, 0.2), (12, 0.125)); sortir("seuil_$k", seuil(y, p, s)); end; end
    if nom == "charges"; sortir("credit_charges", seuil(y, p, 0.5)[1:3]); end
end

etat = Ref(20270303); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
tableau(n, k) = permutedims(reshape([normale() for _ in 1:n*k], k, n))                                                              # n lignes, k colonnes, loi normale
echantillon() = (X = tableau(200, 16); (X, [u01() < L(X[i, 1] - 1) ? 1.0 : 0.0 for i in 1:200]))                                    # seule la première variable compte ; les quinze autres sont du bruit
z = ((0:1599) .+ 0.5) / 100 .- 8; f = L.(z .- 1); const vrai = sum(0.01 * exp.(-z .^ 2 / 2) / sqrt(2 * pi) .* f .* (1 .- f))
function essai()                                                     # 200 personnes pour estimer, 200 nouvelles pour juger
    X, y = echantillon(); Z, t = echantillon(); r = Float64[]; ok = 0.0
    for k in (1, 16)
        A = avec(X[:, 1:k]); b, V, p = logit(y, A); append!(r, [aire(y, p), aire(t, L.(avec(Z[:, 1:k]) * b))]); if k == 1; m, s = continu(b, V, A, [zeros(200) ones(200)]); ok = abs(m - vrai) < 1.96 * s; end
    end
    [r; ok]'
end
sortir("sim", [["aire_1", "aire_1_nouvelle", "aire_16", "aire_16_nouvelle", "couverture"] .=> moyennes(reduce(vcat, [essai() for _ in 1:300])); "effet_vrai" => vrai])
