# Maximum de vraisemblance, équations (2.1) à (2.10) : trois durées, quatre lois pour 48 wilayas, revenus tronqués et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270412); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
lgam(x) = (s = 0.0; while x < 12; s -= log(x); x += 1; end; z = 1 / x^2; s + (x - 0.5) * log(x) - x + 0.5 * log(2pi) + (1 / 12 - z * (1 / 360 - z * (1 / 1260 - z * (1 / 1680 - z / 1188)))) / x)      # ln Gamma : on monte jusqu'à 12, puis série
digamma(x) = (s = 0.0; while x < 12; s -= 1 / x; x += 1; end; z = 1 / x^2; s + log(x) - 0.5 / x - z * (1 / 12 - z * (1 / 120 - z * (1 / 252 - z * (1 / 240 - z / 132)))))
trigamma(x) = (s = 0.0; while x < 12; s += 1 / x^2; x += 1; end; z = 1 / x^2; s + 1 / x + z / 2 + z / x * (1 / 6 - z * (1 / 30 - z * (1 / 42 - z * (1 / 30 - z * 5 / 66)))))
phi(x) = exp(-x^2 / 2) / sqrt(2pi)
function Phi(x)                                                      # loi normale : série près de zéro, fraction continue au loin
    abs(x) > 4 && (f = 0.0; for k in 60:-1:1; f = k / (abs(x) + f); end; q = phi(x) / (abs(x) + f); return x > 0 ? 1 - q : q)
    s = t = x; for k in 1:200; t *= x^2 / (2k + 1); s += t; end; 0.5 + phi(x) * s
end
ecart(y) = sqrt(mean((y .- mean(y)) .^ 2))
function estimer(score, t; fisher = false)                           # Newton ; si fisher, la courbure A est remplacée par le bruit B
    for _ in 1:500; psi, A = score(t); B = psi' * psi / size(psi, 1); pas = (fisher ? B : A) \ vec(mean(psi, dims = 1)); t = t + pas; maximum(abs, pas) < 1e-13 * (1 + maximum(abs, t)) && break; end
    psi, A = score(t); n = size(psi, 1); B = psi' * psi / n; e(V) = sqrt.(diag(V) / n); fisher ? (t, e(inv(B))) : (t, e(inv(A)), e(inv(B)), e(inv(A) * B * inv(A)))      # (2.8)
end
normal(y) = t -> ((m, d) = t; u = y .- m; k = 2 * mean(u) / d^3; ([u / d^2 (-1 / d .+ u .^ 2 / d^3)], [1/d^2 k; k (-1 / d^2 + 3 * mean(u .^ 2) / d^4)]))
gamma(y) = t -> ((k, m) = t; c = 1 / m - mean(y) / m^2; ([(log(k / m) + 1 - digamma(k) .+ log.(y) - y / m) (-k / m .+ k * y / m^2)], [(trigamma(k) - 1 / k) -c; -c (-k / m^2 + 2 * k * mean(y) / m^3)]))      # forme k, moyenne m
ln_normal(y, m, d) = sum(-0.5 * log(2pi) - log(d) .- 0.5 * ((y .- m) / d) .^ 2); ln_gamma(y, k, m) = sum(k * log(k / m) - lgam(k) .+ (k - 1) * log.(y) - k * y / m)
forme(y) = (c = log(mean(y)) - mean(log.(y)); k = 0.5 / c; for _ in 1:50; k = 1 / (1 / k + (-c + log(k) - digamma(k)) / (k^2 * (1 / k - trigamma(k)))); end; k)      # gamma : la moyenne est m, il reste une équation pour k
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])

function durees()                                                    # trois durées, loi exponentielle
    y = [2.0, 3, 7]; l = 1 / mean(y); L(a) = 3 * log(a) - a * sum(y); sortir("main", ["taux" => l, "ecart_taux" => l / sqrt(3), "duree" => 1 / l, "ecart_duree" => 1 / l / sqrt(3), "l_010" => L(0.1), "l_025" => L(0.25), "l_050" => L(0.5)])
end
durees()
function wilayas()                                                   # entreprises créées pour 1 000 habitants
    pop, cre = lire("../donnees/wilayas.csv", ("population", "creations")); y = 1000 * cre ./ pop; n = length(y); z = log.(y); m = mean(y)
    for (k, v) in ("normale" => ln_normal(y, m, ecart(y)), "exponentielle" => ln_gamma(y, 1, m), "lognormale" => ln_normal(z, mean(z), ecart(z)) - sum(z), "gamma" => ln_gamma(y, forme(y), m)); sortir(k, ["vraisemblance" => v, "aic" => 2 * (k == "exponentielle" ? 1 : 2) - 2v]); end      # (2.10)
    for (nom, s, t0) in (("lognormale", normal(z), [mean(z), ecart(z)]), ("gamma", gamma(y), [forme(y), m])); t, A, B, S = estimer(s, t0); for j in 1:2; sortir("$(nom)_p$j", ["valeur" => t[j], "courbure" => A[j], "bruit" => B[j], "sandwich" => S[j]]); end; end
    u, s = mean(z), ecart(z); sortir("lognormale", ["mediane" => exp(u), "ecart_mediane" => exp(u) * s / sqrt(n), "moyenne" => exp(u + s^2 / 2), "plus_de_1" => 100 * (1 - Phi(-u / s))]); sortir("wilayas", ["plus_de_1" => 100 * mean(y .> 1), "normale_negatif" => 100 * Phi(-m / ecart(y))])      # (2.7)
end
wilayas()
function revenus()                                                   # 9 275 revenus, gardés seulement entre 10 000 et 200 000 dollars
    z = log.(lire("../donnees/epargne.csv", ("revenu",))[1]); a, b = log(10), log(200); part(t) = Phi((b - t[1]) / t[2]) - Phi((a - t[1]) / t[2])
    function tronquee(t)
        c, d = t; u = z .- c; p = (a - c) / d; q = (b - c) / d; D = Phi(q) - Phi(p); ([(u / d^2 .- (phi(p) - phi(q)) / (d * D)) (-1 / d - (p * phi(p) - q * phi(q)) / (d * D) .+ u .^ 2 / d^3)], nothing)
    end
    m, s = mean(z), ecart(z); t, e = estimer(tronquee, [m, s], fisher = true); v0 = ln_normal(z, m, s) - sum(z); v1 = ln_normal(z, t...) - sum(z) - length(z) * log(part(t))
    sortir("revenu_naif", ["p1" => m, "p2" => s, "mediane" => exp(m), "vraisemblance" => v0, "sous_10" => 100 * Phi((a - m) / s)]); sortir("revenu_tronque", ["p1" => t[1], "ecart_p1" => e[1], "p2" => t[2], "ecart_p2" => e[2], "mediane" => exp(t[1]), "vraisemblance" => v1, "sous_10" => 100 * Phi((a - t[1]) / t[2])])
end
revenus()
deux() = (v = log(u01()); -(v + log(u01())) / 2)                     # loi gamma de forme 2 et de moyenne 1
function simuler(n, S = 2000)
    f = zeros(6)
    for _ in 1:S; x = [-log(u01()) for _ in 1:n]; l = 1 / mean(x); y = [deux() for _ in 1:n]; m = mean(y); w = [u01() for _ in 1:n]; f += [l, abs(l - 1) < 1.96 * l / sqrt(n), abs(m - 1) < 1.96 * m / sqrt(n), abs(m - 1) < 1.96 * ecart(y) / sqrt(n), (maximum(w) - 1)^2, (2 * mean(w) - 1)^2]; end
    f /= S; sortir("sim_$n", ["taux" => f[1], "couverture" => 100 * f[2], "fausse_loi" => 100 * f[3], "fausse_sandwich" => 100 * f[4], "maximum" => sqrt(f[5]), "double_moyenne" => sqrt(f[6])])
end
foreach(simuler, (10, 100))
function comparer(S = 2000)
    f = zeros(2); for _ in 1:S; y = [deux() for _ in 1:200]; f += [(forme(y) - 2)^2, (mean(y)^2 / ecart(y)^2 - 2)^2]; end
    sortir("forme", ["vraisemblance" => sqrt(200 * f[1] / S), "moments" => sqrt(200 * f[2] / S), "borne" => sqrt(1 / (trigamma(2) - 0.5))])      # (2.6)
end
comparer()
