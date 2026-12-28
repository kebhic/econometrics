# Causalité au sens de Granger, équations (2.1) à (2.12) : deux séries à la main, puis pétrole, monnaie et prix en Algérie, et simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270502); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
function queue(f, q, nu, N = 4000)                                   # P(F > f), par la méthode de Simpson
    aire(a) = (t = range(a, pi / 2, length = N + 1); g = @.(sin(t)^(q - 1) * abs(cos(t))^(nu - 1)); step(t) / 3 * (g[1] + g[end] + 4sum(g[2:2:end-1]) + 2sum(g[3:2:end-2])))
    aire(atan(sqrt(q * f / nu))) / aire(0.0)
end
empiler(Y, D, P) = (n = size(Y, 1); hcat(D[P+1:n, :], (Y[P+1-i:n-i, :] for i in 1:P)...))
carres(Z, y) = (I = inv(Z' * Z); b = I * (Z' * y); (b, y - Z * b, I))
function granger(Y, D, i, J, p, sup = 0, garde = trues(size(Y, 1)))   # (2.4) : le passé des séries J aide-t-il la série i ? sup retards en plus, non testés (2.11)
    k = size(Y, 2); d = size(D, 2); P = p + sup; ici = garde[P+1:end]; Z = empiler(Y, D, P)[ici, :]; y = Y[P+1:end, i][ici]
    c = [d + k * r + j for r in 0:p-1 for j in J]; b, u, I = carres(Z, y); v = carres(Z[:, setdiff(1:size(Z, 2), c)], y)[2]; q = length(c); nu = length(y) - size(Z, 2)
    (F = (v'v - u'u) / q / (u'u / nu), q = q, nu = nu, contraint = v'v, complet = u'u, b = b, c = c, Z = Z, u = u, I = I)
end
proba(r) = queue(r.F, r.q, r.nu)
robuste(r) = (h = vec(sum(r.Z * r.I .* r.Z, dims = 2)); G = r.Z .* (r.u ./ (1 .- h)); V = r.I * (G' * G) * r.I; c = r.c; f = r.b[c]' * inv(V[c, c]) * r.b[c] / r.q; (f, queue(f, r.q, r.nu)))      # variances différentes d'une date à l'autre
holm(P) = (o = sortperm(P); m = length(P); a = 0.0; R = zeros(m); for (r, i) in enumerate(o); a = max(a, min(1.0, (m - r + 1) * P[i])); R[i] = a; end; R)      # (2.10)

const nom = ("petrole", "monnaie", "prix"); const paires = [(i, j) for i in 1:3 for j in 1:3 if i != j]
saisons(n) = [ones(n) [(t % 4 == j) - 0.25 for t in 1:n, j in 1:3]]
function exemple()                                                   # neuf dates, à la main
    H = Float64[-3 -1; -3 1; 1 1; 3 -1; 1 1; 1 1; 1 -1; -1 -1; -3 -1]; for (i, a) in ((1, "z_vers_x"), (2, "x_vers_z")); r = granger(H, ones(9, 0), i, [3 - i], 1); sortir("main_" * a, ["memoire" => r.b[i], "effet" => r.b[3-i], "contraint" => r.contraint, "complet" => r.complet, "F" => r.F, "p" => proba(r)]); end
    A = [0.5 0.4 0; 0 0.5 0.4; 0 0 0.5]; sortir("chaine", ["direct" => A[1, 3], "deux" => (A^2)[1, 3], "trois" => (A^3)[1, 3]])      # z agit sur w, w agit sur x (2.8)
    s = 0.5; sortir("cachee", ["sans" => 1 + s, "avec" => s + s / (1 + s), "gain" => 100 * (1 - (s + s / (1 + s)) / (1 + s))])          # (2.12)
    for m in (1, 6, 20); sortir("plusieurs_$m", ["risque" => 100 * (1 - 0.95^m)]); end
end
function donnees()
    M = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(M[:, j]), 3, :); 100 * log.([vec(mean(q(3), dims = 1)) q(4)[3, :] vec(mean(q(5), dims = 1))])
end
function algerie(N)
    Y = diff(N, dims = 1); n = size(Y, 1); D = saisons(n); R = [granger(Y, D, i, [j], 2) for (i, j) in paires]; P = proba.(R); K = holm(P)
    for (l, (i, j)) in enumerate(paires); sortir("test_$(nom[j])_$(nom[i])", ["F" => R[l].F, "p" => P[l], "holm" => K[l]]); end
    for i in 1:3; r = granger(Y, D, i, setdiff(1:3, i), 2); sortir("tous_" * nom[i], ["F" => r.F, "p" => proba(r)]); end
    r = R[3]; f, p = robuste(r); sortir("monnaie", ["contraint" => r.contraint, "complet" => r.complet, "gain" => 100 * (1 - r.complet / r.contraint), "mesure" => log(r.contraint / r.complet), "nu" => r.nu, "F_robuste" => f, "p_robuste" => p])      # (2.5)
    for p in (1, 2, 3, 4, 6); a = granger(Y, D, 2, [1], p); sortir("retards_$p", ["F" => a.F, "p" => proba(a), "deux_series" => proba(granger(Y[:, 1:2], D, 2, [1], p)), "niveaux" => proba(granger(N, saisons(n + 1), 2, [1], p + 1, 1))]); end
    t = 1:n; for (v, g) in (("sans_crise", (t .< 27) .| (t .> 30)), ("avant_2014", t .< 50), ("depuis_2014", t .>= 50)); r = granger(Y, D, 2, [1], 2, 0, g); sortir("periode_" * v, ["n" => r.nu + 10, "F" => r.F, "p" => proba(r), "robuste" => robuste(r)[2]]); end
    Z = empiler(Y, D, 2); y = Y[3:n, :]; B, U, _ = carres(Z, y); T = n - 2; C = cor(U); for (i, j) in ((1, 2), (1, 3), (2, 3)); sortir("instant_$(nom[i])_$(nom[j])", ["r" => C[i, j], "Q" => T * C[i, j]^2]); end      # même trimestre (2.6)
    libre = setdiff(1:size(Z, 2), R[3].c); b, u, _ = carres(Z[:, libre], y[:, 2]); B0 = copy(B); B0[:, 2] .= 0; B0[libre, 2] = b; U0 = copy(U); U0[:, 2] = u
    F0 = sort([(e = U0[[1 + floor(Int, T * u01()) for _ in 1:T], :]; W = [Y[1:2, :]; zeros(T, 3)]; for s in 3:T+2; W[s, :] = vec([D[s, :]; W[s-1, :]; W[s-2, :]]' * B0) + e[s-2, :]; end; granger(W, D, 2, [1], 2).F) for _ in 1:999])      # 999 histoires où le pétrole n'aide pas la monnaie, avec les surprises observées
    sortir("rejeu", ["p" => (1 + count(>=(R[3].F), F0)) / 1000, "seuil" => F0[950], "max" => F0[999]])
    B, U' * U / (T - 10)
end
fois(n, f, noms, titre) = (S = mean([f() for _ in 1:n]); sortir(titre, [a => 100s for (a, s) in zip(noms, S)]))
mat(n, k) = Matrix(reshape(normales(n * k), k, :)'); pt(a...) = proba(granger(a...)) < 0.05
function cachee()                                                    # une cause cachée w agit sur x puis, une date plus tard, sur z
    v = mat(93, 3); w = v[:, 1]; H = [w[2:92] + sqrt(0.5) * v[3:93, 2] w[1:91] + sqrt(0.5) * v[3:93, 3] w[3:93]]; u = ones(91, 1); [pt(H[:, 1:2], u, 2, [1], 2), pt(H, u, 2, [1], 2), pt(H[:, 1:2], u, 1, [2], 2)]
end
marches(n) = (W = cumsum(mat(n, 2), dims = 1); u = ones(n, 1); [pt(W, u, 1, [2], 2), pt(diff(W, dims = 1), u[2:n, :], 1, [2], 2), pt(W, u, 1, [2], 2, 1)])      # deux marches au hasard sans aucun lien
six() = (W = mat(91, 3); P = [proba(granger(W, ones(91, 1), i, [j], 2)) for (i, j) in paires]; [minimum(P) < 0.05, minimum(holm(P)) < 0.05])      # trois séries sans aucun lien : six tests
function vrai(B, L, X)                                               # le lien estimé est vrai : combien de fois le voit-on ?
    e = mat(141, 3) * L'; W = zeros(141, 3); for s in 3:141; W[s, :] = vec([X[s, :]; W[s-1, :]; W[s-2, :]]' * B) + e[s, :]; end
    W = W[51:141, :]; [pt(W, X[51:141, :], 2, [1], 2), pt([zeros(1, 3); cumsum(W, dims = 1)], X[50:141, :], 2, [1], 3, 1)]
end
exemple(); B, V = algerie(donnees()); fois(1000, cachee, ("sans", "avec", "retour"), "simulation_cachee")
for n in (92, 400); fois(1000, () -> marches(n), ("niveaux", "hausses", "retard_en_plus"), "simulation_marches_$n"); end
fois(1000, six, ("sans", "holm"), "simulation_six"); L = cholesky(Symmetric(V)).L; X = saisons(141); fois(500, () -> vrai(B, L, X), ("hausses", "retard_en_plus"), "simulation_vrai")
