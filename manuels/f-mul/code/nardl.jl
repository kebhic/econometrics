# Modèles NARDL, équations (8.1) à (8.10) : six dates à la main, chômage et production aux États-Unis, prix, monnaie et pétrole en Algérie, puis des mondes où l'on connaît la vérité, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270508); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
couper(x) = (d = diff(x); ([0; cumsum(max.(d, 0))], [0; cumsum(min.(d, 0))]))      # (8.1) : hausses cumulées, baisses cumulées
serie(y, x) = hcat(y, couper(x)...)
recul(p, q) = max(p - 1, maximum(q) - 1, 0)                          # nombre de dates perdues au début
function colonnes(Y, p, q, s, m, temps = 0)                          # (8.3) : niveaux d'hier, variations passées de y, variations de chaque x, constante, saison, temps
    d = diff(Y, dims = 1); t = m+1:size(d, 1); n = length(t); f = [j == 0 ? 1.0 : j == s ? (i - n / 2) / 10 : (i % s == j - 1) - 1 / s for i in 0:n-1, j in 0:s-1+temps]
    hcat(Y[t, :], [d[t.-i, 1] for i in 1:p-1]..., [d[t.-i, j+1] for j in eachindex(q) for i in 0:q[j]-1]..., f), d[t, 1]
end
carres(X, y) = (I = inv(X' * X); b = I * (X' * y); (b, y - X * b, I))
function estimer(Y, p, q, s, temps = 0)                              # (8.4) à (8.7) : F, t, effets de long terme, et les deux tests d'égalité
    X, y = colonnes(Y, p, q, s, recul(p, q), temps); b, e, I = carres(X, y); N, K = size(X); V = I * (e'e / (N - K)); h = size(Y, 2); r = Pair{String,Float64}["T" => N, "F" => b[1:h]' * (V[1:h, 1:h] \ b[1:h]) / h, "t" => b[1] / sqrt(V[1, 1]), "rho" => b[1]]
    rapport(w) = (g = -w'b / b[1]; v = copy(w); v[1] += g; (g, sqrt(v' * V * v) / abs(b[1])))      # un rapport et son écart-type, méthode delta
    un(j) = [Float64(i == j) for i in 1:K]; for j in 1:h-1; g, v = rapport(un(j + 1)); push!(r, "b$j" => g, "e$j" => v); end
    if h == 3; g, v = rapport(un(2) - un(3)); push!(r, "long" => g / v); w = zeros(K); w[2+p.+(1:q[1])] .= 1; w[2+p+q[1].+(1:q[2])] .= -1; sum(q) > 0 && push!(r, "court" => w'b / sqrt(w' * V * w)); end
    r
end
val(r, c) = r[findfirst(z -> z[1] == c, r)][2]
memoire(X, y, h = 4) = (e = carres(X, y)[2]; n = length(e); u = carres(hcat(X, [[zeros(i); e[1:n-i]] for i in 1:h]...), e)[2]; n * (1 - u'u / e'e))      # les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
function choisir(Y, s, critere = "bic", M = 4)                       # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
    note(c) = ((X, y) = colonnes(Y, c[1], c[2:end], s, M - 1); n = length(y); n * log(sum(abs2, carres(X, y)[2]) / n) + (critere == "aic" ? 2 : log(n)) * size(X, 2)); k = size(Y, 2) - 1
    G = vec([reverse(c) for c in Iterators.product(fill(0:M, k)..., 1:M)]); c = G[argmin(note.(G))]; c[1], collect(c[2:end])
end
function rejouer(y, x, p, q, s, r, N, temps = 0)                     # histoires sans aucun lien durable, mais avec les mêmes surprises ; x est retiré, puis coupé en hausses et baisses
    Y = serie(y, x); d = diff(Y, dims = 1); dx = diff(x); n = length(dx); m = max(recul(p, q), 1); Z, v = colonnes(Y, p, q, s, m); Z = Z[:, 4:end]; g, e, _ = carres(Z, v); f = Z[:, end-s+1:end]; t = m+1:n; T = n - m
    G, ex, _ = carres(hcat([dx[t.-i] for i in 1:m]..., f), dx[t]); fy = f * g[end-s+1:end]; fx = f * G[m+1:end]; F = zeros(N); S = zeros(N); L = zeros(N)
    for i in 1:N
        a = d[:, 1]; b = copy(dx); k = [floor(Int, u01() * T) + 1 for _ in 1:T]
        for t in m+1:n; b[t] = fx[t-m] + ex[k[t-m]] + sum(G[j] * b[t-j] for j in 1:m); w = [[a[t-j] for j in 1:p-1]; [max(b[t-j], 0) for j in 0:q[1]-1]; [min(b[t-j], 0) for j in 0:q[2]-1]]; a[t] = fy[t-m] + e[k[t-m]] + sum(g[1:length(w)] .* w); end
        z = estimer(serie([0; cumsum(a)], [0; cumsum(b)]), p, q, s, temps); F[i] = val(z, "F"); S[i] = val(z, "t"); L[i] = abs(val(z, "long"))
    end
    ["rejeu_F" => (1 + count(F .>= val(r, "F"))) / (N + 1), "rejeu_t" => (1 + count(S .<= val(r, "t"))) / (N + 1), "rejeu_long" => (1 + count(L .>= abs(val(r, "long")))) / (N + 1), "fausse" => 100mean(L .> 1.96)]
end
function ecrire(nom, y, x, p, q, s, N = 0, temps = 0)
    Y = serie(y, x); r = estimer(Y, p, q, s, temps); push!(r, "p" => p, "q1" => q[1], "q2" => q[2], "memoire" => memoire(colonnes(Y, p, q, s, recul(p, q), temps)...)); N > 0 && append!(r, rejouer(y, x, p, q, s, r, N, temps)); sortir(nom, r)
end
resume(nom, y, x, j, s, temps = 0) = (Y = serie(y, x); q = [j, j]; r = estimer(Y, j, q, s, temps); sortir(nom, [[c => val(r, c) for c in ("F", "t", "long", "court")]; "memoire" => memoire(colonnes(Y, j, q, s, recul(j, q), temps)...)]))      # le même modèle avec j retards partout
function chemin(b, p, q, j, H)                                       # (8.8) : x monte (j = 1) ou baisse (j = 2) de 1 pour toujours ; où est y, h dates plus tard ?
    g = j == 1 ? 1 : -1; w = g * b[2+p+(j == 2 ? q[1] : 0).+(1:q[j])]; y = [0.0]; d = Float64[]
    for t in 0:H; v = b[1] * y[end] + (t > 0 ? g * b[j+1] : 0) + (t < length(w) ? w[t+1] : 0) + sum(b[3+i] * d[end+1-i] for i in 1:min(p - 1, t); init = 0.0); push!(d, v); push!(y, y[end] + v); end
    y[2:end]
end
quantile_(v, a) = sort(v)[floor(Int, a * (length(v) + 1) + 1e-9)]

function main()
    dx = [1.0, -1, 2, -2, 1, -1]; dy = [1.0, -2, 1, -3, 0, -1]; up = max.(dx, 0); dn = min.(dx, 0)                         # six dates, à la main
    a = up'dy / up'up; b = dn'dy / dn'dn; s2 = sum(abs2, dy - a * up - b * dn) / 4; sortir("main", ["hausse" => a, "baisse" => b, "variance" => s2, "t" => (a - b) / sqrt(s2 / up'up + s2 / dn'dn)])
    c = [-0.5, 0.2, 0.6, 0.1, 0.5]; for (j, n) in ((1, "h"), (2, "b")); v = chemin(c, 1, [1, 1], j, 30); sortir("main", ["$n$h" => v[h+1] for h in (0, 1, 2, 30)]); end
end
function etats_unis()                                                # États-Unis, 1959 à 2009
    d = readdlm("../donnees/etats_unis.csv", ',', header = true)[1]; x = 100 * log.(d[:, 3]); y = d[:, 4]; H = (0, 1, 2, 4, 8, 20, 40)
    L = [y x]; p, q = choisir(L, 1); sortir("us_droit", [estimer(L, p, q, 1); "p" => p; "q1" => q[1]; "memoire" => memoire(colonnes(L, p, q, 1, recul(p, q))...)])
    Y = serie(y, x); p, q = choisir(Y, 1); ecrire("us_bic", y, x, p, q, 1, 499); ecrire("us_aic", y, x, choisir(Y, 1, "aic")..., 1); ecrire("us_temps", y, x, p, q, 1, 0, 1)
    for j in 1:4; resume("us_$j", y, x, j, 1); end
    for (nom, i) in (("avant_1984", 1:100), ("depuis_1984", 101:203), ("avant_2008", 1:196)); ecrire("us_$nom", y[i], x[i], p, q, 1); end
    z = x - mean(diff(x)) * (0:202); Z = serie(y, z); pa, qa = choisir(Z, 1); ecrire("us_moyenne", y, z, pa, qa, 1); c = carres(colonnes(Z, pa, qa, 1, recul(pa, qa))...)[1]; sortir("us_moyenne", ["h4" => chemin(c, pa, qa, 1, 4)[5], "b4" => chemin(c, pa, qa, 2, 4)[5]])      # on coupe à la croissance moyenne, et non à zéro
    m = recul(p, q); X, v = colonnes(Y, p, q, 1, m); b, e, _ = carres(X, v); A = chemin(b, p, q, 1, 40); B = chemin(b, p, q, 2, 40); n = length(e); fixe = X[:, 2:3] * b[2:3] + X[:, p+3:end] * b[p+3:end]; R = zeros(499, 3, 41)
    for i in 1:499                                                   # (8.9) : l'incertitude des chemins ; x reste le même, les surprises de y sont retirées
        k = [floor(Int, u01() * n) + 1 for _ in 1:n]; w = Y[1:m+1, 1]; for t in 1:n; push!(w, w[end] + b[1] * w[end] + fixe[t] + e[k[t]] + sum(b[3+j] * (w[end+1-j] - w[end-j]) for j in 1:p-1; init = 0.0)); end
        c = carres(colonnes([w Y[:, 2:3]], p, q, 1, m)...)[1]; R[i, 1, :] = chemin(c, p, q, 1, 40); R[i, 2, :] = chemin(c, p, q, 2, 40); R[i, 3, :] = R[i, 1, :] + R[i, 2, :]
    end
    for (j, n, v) in ((1, "hausse", A), (2, "baisse", B), (3, "somme", A + B)), h in H; sortir("us_$n", ["h$h" => v[h+1], "bas$h" => quantile_(R[:, j, h+1], 0.025), "haut$h" => quantile_(R[:, j, h+1], 0.975)]); end
end
function algerie()                                                   # Algérie, par trimestre
    d = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q3(j) = reshape(Float64.(d[:, j]), 3, :); x = 100 * log.(vec(mean(q3(3), dims = 1))); P = 100 * log.(vec(mean(q3(5), dims = 1))); M2 = 100 * log.(q3(4)[3, :])
    h, b = couper(x); t = 0:91; sortir("alg", ["hausses" => h[end], "baisses" => b[end], "n_hausses" => count(diff(x) .> 0), "corr_h" => cor(h, t), "corr_b" => cor(b, t), "corr_chemin" => cor(h - b, t), "corr_x" => cor(x, t)])
    for (nom, y) in (("prix", P), ("monnaie", M2))
        p, q = choisir(serie(y, x), 4); ecrire(nom, y, x, p, q, 4, 499); ecrire("$(nom)_temps", y, x, p, q, 4, 499, 1)
        for j in 1:4; resume("$(nom)_$j", y, x, j, 4); resume("$(nom)_$(j)_temps", y, x, j, 4, 1); end
    end
end
function seuils(nom, pente)                                          # les seuils quand x est coupé en deux, sans aucun lien
    L = zeros(2, 2000); for i in 1:2000; w = reshape(normales(400), 2, 200); r = estimer(serie(cumsum(w[1, :]), cumsum(w[2, :] .+ pente)), 1, [0, 0], 1); L[:, i] = [val(r, "F"), val(r, "t")]; end
    sortir("bornes_$nom", ["F" => sort(L[1, :])[1900], "t" => sort(L[2, :])[100]])
end
function monde(nom, pente, lien, bh, bb)                             # 92 dates : on compte les liens trouvés, et les fausses différences entre hausses et baisses
    C = zeros(5)
    for _ in 1:1000
        w = reshape(normales(184), 2, 92); x = cumsum(w[2, :]); h, b = couper(x); u = bh * h + bb * b; y = zeros(92); for t in 2:92; y[t] = y[t-1] + pente + w[1, t] - lien * (y[t-1] - u[t-1]); end
        r = estimer(serie(y, x), 1, [1, 1], 1); z = estimer(serie(y, x), 1, [1, 1], 1, 1); l = estimer([y x], 1, [1], 1)
        C += [val(r, "F") > 5.73 && val(r, "t") < -3.53, val(l, "F") > 5.73 && val(l, "t") < -3.22, abs(val(r, "long")) > 1.96, abs(val(z, "long")) > 1.96, abs(val(r, "court")) > 1.96]
    end
    sortir("monde_$nom", ["lien" => C[1] / 10, "lien_droit" => C[2] / 10, "long" => C[3] / 10, "long_temps" => C[4] / 10, "court" => C[5] / 10])
end
main(); etats_unis(); algerie(); seuils("sans", 0); seuils("avec", 0.5)
monde("rien", 0, 0, 0, 0); monde("rien_monte", 0.5, 0, 0, 0); monde("rien_monte_vite", 1, 0, 0, 0); monde("egal", 0, 0.2, 1, 1); monde("inegal", 0, 0.2, 1, 0.5)
let d = readdlm("../donnees/etats_unis.csv", ',', header = true)[1], x = 100 * log.(d[:, 3]), y = d[:, 4]; ecrire("us_temps_rejoue", y, x, choisir(serie(y, x), 1)..., 1, 499, 1); end      # dernière vérification : le lien américain, avec le temps
