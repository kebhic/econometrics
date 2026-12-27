# Méthode des moments généralisés, équations (5.1) à (5.8) : deux enquêtes, loi gamma pour 48 wilayas, consommation américaine et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270415); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
digamma(x) = (s = 0.0; while x < 12; s -= 1 / x; x += 1; end; z = 1 / x^2; s + log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132)))))      # on monte jusqu'à 12, puis série
trigamma(x) = (s = 0.0; while x < 12; s += 1 / x^2; x += 1; end; z = 1 / x^2; s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66)))))
function proba(x, q)                                                 # loi du khi-deux, 1, 2 ou 3 degrés
    q == 2 && return exp(-x / 2); a = sqrt(x); d = exp(-x / 2) / sqrt(2pi); q == 3 && return proba(x, 1) + 2a * d
    a > 3 && (f = 0.0; for k in 400:-1:1; f = k / (a + f); end; return 2d / (a + f)); s = t = a; for k in 1:200; t *= x / (2k + 1); s += t; end; 1 - 2d * s
end
function gmm(f, t, W, etapes)                                        # f(t) rend les conditions, ligne par ligne, et leurs dérivées moyennes G
    R = []
    for _ in 1:etapes
        for _ in 1:300; F, G = f(t); pas = (G' * W * G) \ (G' * W * vec(mean(F, dims = 1))); pas /= max(1, 2 * maximum(abs, pas)); t = t - pas; maximum(abs, pas) < 1e-13 && break; end      # minimum de (5.3)
        F, G = f(t); n = size(F, 1); S = F' * F / n; C = inv(G' * W * G) * G' * W; m = vec(mean(F, dims = 1)); push!(R, (t = t, e = sqrt.(diag(C * S * C') / n), J = n * dot(m, S \ m))); W = inv(S)      # (5.4), (5.6), puis W = 1/S (5.5)
    end
    R
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])

function enquetes(a = 10, b = 13, s = 1, r = 2)                      # deux enquêtes : 10 % (1) et 13 % (2)
    w = r^2 / (s^2 + r^2); J = (a - b)^2 / (s^2 + r^2); sortir("main", ["poids" => w, "optimal" => w * a + (1 - w) * b, "ecart_optimal" => sqrt(1 / (1 / s^2 + 1 / r^2)), "egal" => (a + b) / 2, "ecart_egal" => sqrt(s^2 + r^2) / 2, "J" => J, "p_J" => proba(J, 1)])
end
enquetes()
gamma3(y) = t -> ((k, m) = t; ([(y .- m) (y .^ 2 .- m^2 * (1 + 1 / k)) (log.(y) .- digamma(k) .+ log(k / m))], [0 -1; m^2/k^2 (-2 * m * (1 + 1 / k)); (-trigamma(k) + 1 / k) (-1 / m)]))      # trois conditions pour deux paramètres : moyenne, carré, logarithme
function wilayas()
    pop, cre = lire("../donnees/wilayas.csv", ("population", "creations")); y = 1000 * cre ./ pop
    for (nom, v) in (("gamma", y), ("gamma_sans", y[y .< maximum(y)])); q = gmm(gamma3(v), [4.0, mean(v)], Matrix(1.0I, 3, 3), 30)[end]; sortir(nom, ["forme" => q.t[1], "ecart_forme" => q.e[1], "moyenne" => q.t[2], "ecart_moyenne" => q.e[2], "J" => q.J, "p_J" => proba(q.J, 1)]); end      # la seconde ligne retire Tipaza
end
wilayas()
euler(g, R, Z) = t -> (h = g .^ -t[2] .* R; (Z .* (t[1] * h .- 1), [vec(mean(Z .* h, dims = 1)) (-t[1] * vec(mean(Z .* (log.(g) .* h), dims = 1)))]))      # (5.8)
function consommation()                                              # croissance de la consommation par tête ; rendement réel d'un bon du Trésor
    con, pop, prix, taux = lire("../donnees/euler.csv", ("consommation", "population", "prix", "taux")); c = con ./ pop; g = c[2:end] ./ c[1:end-1]; R = (1 .+ taux[1:end-1] / 400) .* prix[1:end-1] ./ prix[2:end]; sortir("euler", ["croissance" => 100 * (mean(g) - 1), "rendement" => 100 * (mean(R) - 1)]); x = 100 * (g .- 1); r = 100 * (R .- 1); N = length(g)
    for (nom, L, V) in (("croissance", 1, [(x, 1)]), ("taux", 1, [(r, 1)]), ("deux", 1, [(x, 1), (r, 1)]), ("retard2", 2, [(x, 2), (r, 2)]), ("quatre", 2, [(x, 1), (r, 1), (x, 2), (r, 2)]))
        Z = hcat(ones(N - L), [v[L+1-k:N-k] for (v, k) in V]...); q = gmm(euler(g[L+1:N], R[L+1:N], Z), [1.0, 1.0], inv(Z' * Z / size(Z, 1)), 30)
        for (k, u) in (length(V) == 1 ? (("", q[end]),) : (("1_", q[1]), ("2_", q[2]), ("", q[end]))); sortir("euler_$nom", ["$(k)beta" => u.t[1], "$(k)ecart_beta" => u.e[1], "$(k)gamma" => u.t[2], "$(k)ecart_gamma" => u.e[2]]); length(V) > 1 && sortir("euler_$nom", ["$(k)J" => u.J, "$(k)p" => proba(u.J, length(V) - 1)]); end
    end
end
consommation()
normales(n) = (v = [u01() for _ in 1:2n]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])])
function simuler(L, n, S = 2000)                                     # y = x + u, avec L instruments ; la variance de u dépend du premier
    f = zeros(7); seuil = L == 2 ? 3.841458820694124 : 16.918977604620448
    for _ in 1:S
        N = reshape(normales(n * (L + 2) ÷ 2), n, L + 2); Z = N[:, 1:L]; e = N[:, L+1]; u = e .* (0.5 .+ Z[:, 1] .^ 2) / 1.5; x = sqrt(0.3 / L) * vec(sum(Z, dims = 2)) + 0.6 * e + 0.8 * N[:, L+2]; y = x + u; a = Z' * x / n; c = Z' * y / n; W = inv(Z' * Z / n); W1 = W; v = zeros(2, 2)
        for k in 1:2; q = W * a; b = dot(q, c) / dot(q, a); r = Z .* (y - b * x); Q = r' * r / n; v[k, :] = [b, sqrt(dot(q, Q * q) / n) / dot(q, a)]; W1 = W; W = inv(Q); end
        m = c - a * v[2, 1]; J = n * dot(m, W1 * m); f += [v[1, 1], abs(v[1, 1] - 1) < 1.96 * v[1, 2], v[2, 1], abs(v[2, 1] - 1) < 1.96 * v[2, 2], J > seuil, (v[1, 1] - 1)^2, (v[2, 1] - 1)^2]
    end
    f /= S; sortir("sim_$(L)_$n", ["dmc" => f[1], "couverture_dmc" => 100 * f[2], "gmm" => f[3], "couverture_gmm" => 100 * f[4], "rejet_J" => 100 * f[5], "erreur_dmc" => sqrt(f[6]), "erreur_gmm" => sqrt(f[7])])
end
for L in (2, 10), n in (100, 500); simuler(L, n); end
