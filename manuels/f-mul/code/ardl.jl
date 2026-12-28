# Modèles ARDL et test des bornes, équations (7.1) à (7.10) : huit dates à la main, demande de monnaie au Danemark, monnaie, pétrole et prix en Algérie, et trois simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270507); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
fixes(n, s) = [j == 0 ? 1.0 : (t % s == j - 1) - 1 / s for t in 0:n-1, j in 0:s-1]      # constante et saison
function colonnes(Y, p, q, s, m)                                     # (7.2) : niveaux d'hier, variations passées de y, variations de x à partir d'aujourd'hui
    d = diff(Y, dims = 1); t = m+1:size(d, 1); hcat(Y[t, :], [d[t.-i, 1] for i in 1:p-1]..., [d[t.-i, j+1] for j in eachindex(q) for i in 0:q[j]-1]..., fixes(length(t), s)), d[t, 1]
end
carres(X, y) = (I = inv(X' * X); b = I * (X' * y); (b, y - X * b, I))
recul(p, q) = max(p - 1, maximum(q) - 1, 0)                          # nombre de dates perdues au début
function bornes(X, y, k)                                             # (7.5), (7.6), (7.8) : F, t, relation de long terme et ses écarts-types
    b, e, I = carres(X, y); V = e'e / (size(X, 1) - size(X, 2)) * I; h = 1:k+1; g = -b[2:k+1] / b[1]
    (T = size(X, 1), F = b[h]' * (V[h, h] \ b[h]) / (k + 1), t = b[1] / sqrt(V[1, 1]), rho = b[1], b = g, e = [sqrt(V[j+1, j+1] + 2g[j] * V[1, j+1] + g[j]^2 * V[1, 1]) / abs(b[1]) for j in 1:k])
end
ardl(Y, p, q, s) = bornes(colonnes(Y, p, q, s, recul(p, q))..., size(Y, 2) - 1)
liste(r) = Any["T"=>r.T, "F"=>r.F, "t"=>r.t, "rho"=>r.rho, [x for j in eachindex(r.b) for x in ("b$j" => r.b[j], "e$j" => r.e[j])]...]
memoire(X, y, h = 4) = (e = carres(X, y)[2]; n = length(e); u = carres(hcat(X, [[zeros(i); e[1:n-i]] for i in 1:h]...), e)[2]; n * (1 - u'u / e'e))      # (7.10) : les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
function choisir(Y, s, critere, M = 4)                               # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
    note(c) = ((X, y) = colonnes(Y, c[1], c[2:end], s, M - 1); n = length(y); n * log(sum(abs2, carres(X, y)[2]) / n) + (critere == "aic" ? 2 : log(n)) * size(X, 2)); k = size(Y, 2) - 1
    G = vec([reverse(c) for c in Iterators.product(fill(0:M, k)..., 1:M)]); c = G[argmin(note.(G))]; c[1], collect(c[2:end])
end
const BORNES = [(4.94, 5.73, -2.86, -3.22), (3.79, 4.85, -2.86, -3.53), (3.23, 4.35, -2.86, -3.78)]                       # seuils à 5 % de Pesaran, Shin et Smith, constante libre : F, puis t
verdict(v, bas, haut) = abs(v) > abs(haut) ? 1 : abs(v) < abs(bas) ? 0 : 0.5                                              # (7.7) : 1 lien, 0 pas de lien, 0,5 on ne sait pas
function rejouer(Y, p, q, s, r, N)                                   # histoires fabriquées sans lien entre les niveaux, avec les mêmes surprises
    d = diff(Y, dims = 1); n, h = size(d); m = max(recul(p, q), 1); Z, y = colonnes(Y, p, q, s, m); Z = Z[:, h+1:end]; g, e, _ = carres(Z, y); f = fixes(n - m, s); t = m+1:n; W = hcat([d[t.-i, :] for i in 1:m]..., f); G = (W' * W) \ (W' * d[t, 2:end])
    E = [e d[t, 2:end] - W * G]; T = n - m; a = size(Z, 2) - s; fy = f * g[a+1:end]; fx = f * G[h*m+1:end, :]; A = G[1:h*m, :]'; F = zeros(N); S = zeros(N)
    for i in 1:N
        u = E[[floor(Int, u01() * T) + 1 for _ in 1:T], :]; D = [d[1:m, :]; zeros(T, h)]
        for t in m+1:n; D[t, 2:end] = fx[t-m, :] + u[t-m, 2:end] + A * vcat([D[t-j, :] for j in 1:m]...); w = [[D[t-j, 1] for j in 1:p-1]; [D[t-j, c+1] for c in eachindex(q) for j in 0:q[c]-1]]; D[t, 1] = fy[t-m] + u[t-m, 1] + sum(g[1:a] .* w); end
        x = ardl([zeros(1, h); cumsum(D, dims = 1)] .+ Y[1:1, :], p, q, s); F[i] = x.F; S[i] = x.t
    end
    ["rejeu_F" => (1 + count(F .>= r.F)) / (N + 1), "rejeu_t" => (1 + count(S .<= r.t)) / (N + 1)]
end
function ecrire(nom, Y, p, q, s, N = 0)
    r = ardl(Y, p, q, s); B = BORNES[size(Y, 2)-1]; l = [liste(r); "p" => p; ["q$j" => q[j] for j in eachindex(q)]; "verdict_F" => verdict(r.F, B[1], B[2]); "verdict_t" => verdict(r.t, B[3], B[4]); "demi_vie" => log(0.5) / log(1 + r.rho); "memoire" => memoire(colonnes(Y, p, q, s, recul(p, q))...)]; N > 0 && append!(l, rejouer(Y, p, q, s, r, N)); sortir(nom, l)
end
function chemin(Y, p, q, s, j, H)                                    # (7.9) : x_j monte de 1 pour toujours ; où est y, h dates plus tard ?
    b = carres(colonnes(Y, p, q, s, recul(p, q))...)[1]; h = size(Y, 2); w = b[h+p-1+sum(q[1:j-1]).+(1:q[j])]; y = [0.0]; d = Float64[]
    for t in 0:H; v = b[1] * y[end] + (t > 0 ? b[j+1] : 0) + (t < length(w) ? w[t+1] : 0) + sum(b[h+i] * d[end+1-i] for i in 1:min(p - 1, t); init = 0.0); push!(d, v); push!(y, y[end] + v); end
    y[2:end]
end

a = [1.0, 1, 1, 1, -1, -1, -1, -1]; x = [1.0, 1, -1, -1, 1, 1, -1, -1]; sortir("main", liste(bornes([a x ones(8)], [1.0, 0, -1, -2, 2, 1, 0, -1], 1)))      # huit dates, à la main
Y = readdlm("../donnees/danemark.csv", ',', header = true)[1][:, 3:6]      # Danemark, 1974 à 1987
etude(nom, Y, critere, M, N = 0) = ecrire(nom, Y, choisir(Y, 4, critere, M)..., 4, N)
for c in ("bic", "aic"); etude("danemark_$c", Y, c, 3, 499); end
etude("danemark_revenu", Y[:, [2, 1, 3, 4]], "bic", 3)
d = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q3(j) = reshape(Float64.(d[:, j]), 3, :); Y = log.([q3(4)[3, :] vec(mean(q3(3), dims = 1)) vec(mean(q3(5), dims = 1))])      # Algérie, par trimestre
for c in ("bic", "aic"); etude("algerie_$c", Y, c, 4, 499); end
for j in 1:4; ecrire("algerie_$j", Y, j, [j, j], 4); end
m = chemin(Y, choisir(Y, 4, "bic")..., 4, 1, 400); sortir("chemin", ["h$h" => 10m[h+1] for h in (0, 1, 4, 8, 20, 40)])
for (nom, o) in (("prix", [3, 1, 2]), ("petrole", [2, 1, 3])); etude("algerie_$nom", Y[:, o], "bic", 4); end

for k in 1:3, nom in ("bas", "haut")                                 # les bornes, retrouvées avec des séries sans aucun lien
    L = zeros(2, 2000); for i in 1:2000; w = Matrix(reshape(normales(200 * (k + 1)), k + 1, 200)'); w[:, 1] = cumsum(w[:, 1]); if nom == "haut"; w[:, 2:end] = cumsum(w[:, 2:end], dims = 1); end; r = ardl(w, 1, zeros(Int, k), 1); L[:, i] = [r.F, r.t]; end
    sortir("bornes_$(k)_$nom", ["F" => sort(L[1, :])[1900], "t" => sort(L[2, :])[100]])
end
for n in (92, 400), lien in 0:1, phi in (0.5, 0.9, 1)                # sait-on répondre sans savoir si x est stationnaire ?
    C = zeros(4)
    for _ in 1:1000
        w = Matrix(reshape(normales(2n), 2, n)'); for t in 2:n; w[t, 2] += phi * w[t-1, 2]; w[t, 1] += w[t-1, 1] - 0.2lien * (w[t-1, 1] - w[t-1, 2]); end
        r = ardl(w, 1, [1], 1); f = verdict(r.F, 4.94, 5.73); g = verdict(r.t, -2.86, -3.22); C += [f == 1, f == 0.5, f == 0, f == 1 && g == 1]
    end
    sortir("monde_$(n)_$(lien)_$phi", ["lien" => C[1] / 10, "doute" => C[2] / 10, "non" => C[3] / 10, "les_deux" => C[4] / 10])
end
