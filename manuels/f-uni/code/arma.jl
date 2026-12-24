# Modèles ARMA, équations (3.1) à (3.12) : prix du poisson à Fulton et hausse des prix à Alger, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

function residus(y, b, p, q, m)                                      # chocs reconstruits date par date, nuls avant m
    e = zeros(length(y))
    for t in m+1:length(y)
        e[t] = y[t] - b[1] - sum(b[1+i] * y[t-i] for i in 1:p; init = 0.0) - sum(b[1+p+j] * e[t-j] for j in 1:q; init = 0.0)
    end
    e
end
function arma(y, p, q, m)                                            # moindres carrés conditionnels par Gauss-Newton (3.9), (3.10)
    n = length(y); X = reduce(hcat, [[ones(n - m)]; [y[m+1-i:n-i] for i in 1:p]]); b = [(X'X) \ (X'y[m+1:n]); zeros(q)]; e = residus(y, b, p, q, m); Z = zeros(n, 1 + p + q)
    for _ in 1:500
        Z = zeros(n, 1 + p + q)                                      # dérivées des résidus, filtrées par la partie MA
        for t in m+1:n
            Z[t, :] = [1.0; [y[t-i] for i in 1:p]; [e[t-j] for j in 1:q]]
            for j in 1:q; Z[t, :] -= b[1+p+j] * Z[t-j, :]; end
        end
        s = (Z'Z) \ (Z'e); pas = 1.0; f = residus(y, b + s, p, q, m)
        while f'f > e'e * (1 + 1e-12) && pas > 1e-6; pas /= 2; f = residus(y, b + pas * s, p, q, m); end
        b += pas * s; e = f
        maximum(abs.(s)) < 1e-12 && break
    end
    N = n - m; k = 1 + p + q; ssr = e'e
    (b = b, e = e[m+1:n], s2 = ssr / (N - k), se = sqrt.(ssr / (N - k) * diag(inv(Z'Z))), aic = N * log(ssr / N) + 2k, bic = N * log(ssr / N) + log(N) * k)
end
function psi(ar, ma, h)                                              # poids des chocs passés (3.5)
    w = [1.0]
    for j in 1:h-1; push!(w, (j <= length(ma) ? ma[j] : 0.0) + sum(ar[i] * w[j+1-i] for i in 1:min(j, length(ar)))); end
    w
end
acf(v, m) = (c = v .- mean(v); [c[l+1:end]'c[1:end-l] for l in 1:m] / c'c)
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
x = [4.0, 2, 2, 0]; f0 = x[1:3]'x[2:4] / x[1:3]'x[1:3]; w0 = psi([0.5], [0.4], 4)                      # calcul à la main
sortir("main", ["phi" => f0, "s2" => sum((x[2:4] - f0 * x[1:3]) .^ 2) / 2, "var3" => 1 + 0.5^2 + 0.5^4, "limite" => 1 / (1 - 0.5^2), "psi1" => w0[2], "psi2" => w0[3], "psi3" => w0[4]])
y = log.(readdlm("../donnees/poisson.csv", ',', Float64, header = true)[1][:, 2]); d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]
mois = Int.(d[2:end, 2]); a0 = 100 * diff(log.(d[:, 3])); a = a0 - [mean(a0[mois .== k]) for k in 1:12][mois]                    # sans la moyenne de chaque mois
for (nom, v) in ("poisson" => y, "alger" => a), (p, q) in ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 1))
    g = arma(v, p, q, 2); sortir(nom, ["aic$p$q" => g.aic, "bic$p$q" => g.bic])
end
function prevoir(b, p, z, h)                                         # prévision d'un AR(p) à 1, ..., h dates (3.7)
    z = copy(z)
    for _ in 1:h; push!(z, b[1] + sum(b[1+i] * z[end+1-i] for i in 1:p)); end
    z[end-h+1:end]
end
function ljung(e, m, k)                                              # test global des résidus, m - k degrés, m - k pair
    n = length(e); q = n * (n + 2) * sum(acf(e, m) .^ 2 ./ (n .- (1:m))); q, exp(-q / 2) * sum((q / 2)^i / factorial(i) for i in 0:(m-k)÷2-1)
end
M = ["ar1" => arma(y, 1, 0, 2), "ar2" => arma(y, 2, 0, 2), "mixte" => arma(y, 1, 1, 2)]
for (nom, g) in M
    sortir(nom, ["b1" => g.b[2], "se1" => g.se[2], "sigma" => sqrt(g.s2), "r1" => acf(g.e, 1)[1]])
    nom == "ar1" || (q = ljung(g.e, 10, 2); sortir(nom, ["b2" => g.b[3], "se2" => g.se[3], "q10" => q[1], "p10" => q[2]]))
end
b2 = M[2][2].b; mu = b2[1] / (1 - b2[2] - b2[3]); w2 = psi(b2[2:3], Float64[], 10); s2 = sqrt.(M[2][2].s2 * cumsum(w2 .^ 2)); g2 = prevoir(b2, 2, [mu, log(1.5)], 10)
sortir("prevision", ["habituel" => exp(mu), "psi1" => w2[2], "psi2" => w2[3], "psi5" => w2[6], "limite" => s2[10]])
for k in (1, 2, 5, 10); sortir("prevision", ["prix$k" => exp(g2[k]), "bas$k" => exp(g2[k] - 1.96 * s2[k]), "haut$k" => exp(g2[k] + 1.96 * s2[k])]); end
prevs(t) = (z = y[1:t]; [prevoir(arma(z, 1, 0, 2).b, 1, z, 5) prevoir(arma(z, 2, 0, 2).b, 2, z, 5) fill(z[end], 5) fill(mean(z), 5)])
for k in (1, 5)                                                      # hors échantillon : on réestime chaque jour, à partir du 61e
    E = reduce(vcat, [(y[t+k] .- prevs(t)[k, :])' for t in 60:length(y)-k])
    sortir("dehors$k", [(["ar1", "ar2", "hier", "moyenne"] .=> sqrt.(vec(mean(E .^ 2, dims = 1)))); "n" => size(E, 1)])
end
etat = Ref(20261230); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u()))
function choisir(nom, f, o)                                          # 2 000 séries de 97 dates : quel ordre p de 0 à 4 choisit-on ?
    A, B = zeros(5), zeros(5)
    for _ in 1:2000
        v = [normale() / sqrt(1 - f^2)]; for t in 2:97; push!(v, f * v[end] + normale()); end
        r = acf(v, 4); c = Float64[]; s = [1.0]
        for k in 1:4
            b = k == 1 ? r[1] : (r[k] - c'r[k-1:-1:1]) / (1 - c'r[1:k-1]); c = [c - b * reverse(c); b]; push!(s, s[end] * (1 - b^2))
        end
        L = 97 * log.(s); A[argmin(L + 2 * (0:4))] += 1; B[argmin(L + log(97) * (0:4))] += 1
    end
    sortir(nom, ["aic_juste" => A[o] / 2000, "bic_juste" => B[o] / 2000, "aic_trop" => sum(A[o+1:end]) / 2000, "bic_trop" => sum(B[o+1:end]) / 2000])
end
choisir("simbruit", 0.0, 1); choisir("simar1", 0.7, 2)
