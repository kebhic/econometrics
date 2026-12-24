# Tests d'exogénéité et de suridentification, équations (5.3) à (5.9), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

lire(f) = readdlm(f, ',', Float64, header = true)[1]
d, m = lire("../donnees/etudes.csv"), lire("../donnees/poisson.csv"); ex = d[:, 3] / 10; W = [ex ex .^ 2 d[:, 5:8] reduce(hcat, [Float64.(d[:, 9] .== r) for r in 2:9])]
q, p, J, M = log.(m[:, 3]), log.(m[:, 2]), m[:, 4:7], m[:, 8:11]
reste(v, W) = (B = [ones(size(v, 1)) W]; v - B * ((B'B) \ (B'v)))
function tests(nom, y, x, Z, W = zeros(length(y), 0))
    n, k = length(y), 2 + size(W, 2); y, x, Z = reste(y, W), reste(x, W), reste(reshape(Z, n, :), W)
    xh = Z * ((Z'Z) \ (Z'x)); v = x - xh; b, a = xh'y / xh'xh, x'y / x'x
    s2 = sum((y - a * x) .^ 2) / (n - k); H = (b - a)^2 / (s2 * (1 / xh'xh - 1 / x'x))                      # Hausman (5.4)
    X = [x v]; A = inv(X'X); g = A * (X'y); e = y - X * g                                                   # régression augmentée (5.5)
    t = g[2] / sqrt((A * ((X .* e)' * (X .* e)) * A)[2, 2] * n / (n - k - 1))
    s = ["mco" => a, "iv" => b, "H" => H, "t" => t, "ecart" => g[2] * v'v / x'x, "F" => xh'xh / size(Z, 2) / (v'v / (n - k + 1 - size(Z, 2)))]                            # ecart = mco - iv (5.6)
    if size(Z, 2) > 1
        u = y - b * x; push!(s, "S" => sum((Z * ((Z'Z) \ (Z'u))) .^ 2) / (u'u / n))                         # Sargan (5.7)
        R = Z[:, 2:end]; R = R - xh * (xh'R) / xh'xh; w = R'u; T = R .* u
        push!(s, "SR" => w' * ((T'T) \ w))                                                                  # version robuste (5.9)
    end
    for (c, val) in s
        @printf("%-13s %.10g\n", nom * "_" * c, val)
    end
end
y, x = log.(d[:, 1]), d[:, 2]
tests("etude1", y, x, d[:, 10], W); tests("etude2", y, x, d[:, 10:11], W); tests("vagues", q, p, M[:, 1]); tests("mer4", q, p, M)
tests("mer4j", q, p, M, J); tests("mixte", q, p, [M[:, 1] J]); tests("jours", q, p, J)
