# Analyse spectrale, équations (7.1) à (7.12) : cycles cachés, année solaire et année lunaire dans les prix à Alger, bibliothèque standard
using Dates, DelimitedFiles, LinearAlgebra, Printf, Statistics

base(P, n) = (w = 2 * pi * (0:n-1) * (1 ./ P)'; (cos.(w), sin.(w)))  # cosinus et sinus de périodes P, dates 0 à n - 1 (7.1)
periodogramme(y) = (n = length(y); (C, S) = base(n ./ (1:n÷2), n); e = y .- mean(y); ((C'e) .^ 2 + (S'e) .^ 2) / n)                     # (7.2) et (7.3), aux fréquences j / n
function fisher(I, n)                                                # (7.7) : la plus haute barre, et sa probabilité sous le bruit blanc
    m = (n - 1) ÷ 2; g = maximum(I[1:m]) / sum(I[1:m]); g, sum((-1.0)^k * Float64(binomial(big(m), k + 1)) * (1 - (k + 1) * g)^(m - 1) for k in 0:m-1 if (k + 1) * g < 1)
end
etat = Ref(20270103); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
y0 = [7.0, 2, 3, 4]; I0 = periodogramme(y0); C0, S0 = base([4], 4); sortir("main", ["I1" => I0[1], "I2" => I0[2], "a" => sum(C0 .* y0) / 2, "b" => sum(S0 .* y0) / 2])     # calcul à la main
d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; mois = Int.(d[:, 2]); const n = 275; an = 354.367 / (365.2425 / 12)
Z = [ones(n) [(m == j) * 1.0 for m in mois[2:end], j in 2:12]]; hors(X) = X - Z * ((Z'Z) \ (Z'X))                                       # retirer les mois du calendrier
harmoniques(q, J) = hcat(base(q ./ J, n)...)                         # cycles de l'année de q mois : périodes q / j (7.8)
test(e, X) = (A = hors(X); v = A'e; g = v' * ((A'A) \ v); k = size(X, 2); r = e'e - g; (g / k / (r / (n - 12 - k)), r))                  # F des colonnes X, une fois les mois du calendrier retirés (7.9)
Q = [1060:2:1180; 1220:2:1340] / 100; O = vcat([(A = hors(harmoniques(q, 2:5)); cholesky(Symmetric(A'A)).L \ A') for q in Q]...)
balai(e) = (g = vec(sum(reshape((O * e) .^ 2, 8, :), dims = 1)); g / 8 ./ ((e'e .- g) / (n - 20)))                                       # le même F, pour 122 longueurs d'année
sup = [maximum(balai(hors(normales(n)))) for _ in 1:2000]; q0 = sort(sup); sortir("loi", ["annee" => an, "s5" => q0[1900], "s1" => q0[1980]])
lune(a, m) = 1 + (59 * (m - 1) + 1) ÷ 2 + 354 * (a - 1) + (3 + 11 * a) ÷ 30 + 1948439                                                  # calendrier musulman arithmétique (4.10)
debut = [Dates.value(Date(2002) + Month(t)) + 1721425 for t in 0:276]
ram = diff([sum(max(0, min(debut[t+1], lune(a, 10)) - max(debut[t], lune(a, 9))) / (lune(a, 10) - lune(a, 9)) for a in 1420:1449) for t in 1:276])                       # effet du Ramadan sur la hausse, comme au chapitre 4
function etudier(nom, c)
    x = 100 * diff(log.(d[:, c])); I = periodogramme(x); T = sum((x .- mean(x)) .^ 2); P = n ./ (1:137); o = sortperm(-I)[1:3]; g, p = fisher(I, n); part(f) = 200 * sum(I[f.(P)]) / T
    sortir(nom, ["parseval" => 2 * sum(I) / T, "g" => g, "p" => p, "P1" => P[o[1]], "P2" => P[o[2]], "P3" => P[o[3]], "part1" => 200 * I[o[1]] / T, "long" => part(>(18)), "annuel" => part(v -> 7 < v <= 18), "semestre" => part(v -> 5 < v <= 7), "court" => part(<=(5))])
    e = hors(x); X = harmoniques(an, 1:5); F, r = test(e, X); A = [ones(n) X]; w = x - A * ((A'A) \ (A'x))                               # solaire, lunaire, les deux
    sortir(nom, ["F" => F, "R2_mois" => 1 - e'e / T, "R2_lune" => 1 - w'w / T, "R2_deux" => 1 - r / T, "reste1" => e[2:end]'e[1:end-1] / e'e]); sortir(nom, ["F$j" => test(e, harmoniques(an, [j]))[1] for j in 1:5])
    z = hors(ram); b = z'e / z'z; h = e - b * z; X1 = hors(X); X1 = X1 - z * (z'X1) / z'z; v = X1'h; g = v' * ((X1'X1) \ v)              # ce qui reste après le Ramadan
    B = balai(e); sortir(nom, ["ramadan" => b, "R2_ram" => 1 - h'h / T, "F_apres" => g / 10 / ((h'h - g) / (n - 23)), "annee" => Q[argmax(B)], "Fmax" => maximum(B), "pmax" => mean(sup .>= maximum(B))])
end
etudier("prix", 3); etudier("monnaie", 4)
function precision(m)                                                # une barre ne devient jamais précise, une moyenne de barres si : AR(1), phi = 0,7 (7.4) à (7.6)
    K = round(Int, sqrt(m) / 2); J = (m - 1) ÷ 10 .+ (-K:K); C, S = base(m ./ J, m); f = 1 ./ (1.49 .- 1.4 * cos.(2 * pi * J / m)); a = zeros(1000, 2)
    for i in 1:1000
        y = normales(m); y[1] /= sqrt(0.51); for t in 2:m; y[t] += 0.7 * y[t-1]; end
        I = ((C'y) .^ 2 + (S'y) .^ 2) / m; a[i, 1] = I[K+1] / f[K+1]; a[i, 2] = mean(I) / f[K+1]
    end
    sortir("n$m", ["moyenne" => mean(a[:, 1]), "sd" => std(a[:, 1]), "lisse" => mean(a[:, 2]), "sd_lisse" => std(a[:, 2]), "barres" => 2K + 1])
end
foreach(precision, (101, 401, 1601))
function hp(N = 276, lam = 129600)                                   # filtre HP, données mensuelles (7.10) à (7.12)
    D = zeros(N - 2, N); for i in 1:N-2; D[i, i:i+2] = [1, -2, 1]; end
    H = I(N) - inv(I(N) + lam * D'D); l = 100 * log.(d[:, 3]); cp = H * l; J = periodogramme(cp); P = N ./ (1:138); M = zeros(138); E = 0.0; et = std(diff(l)); pic(l) = pi / asin((3 / (16 * l))^0.25)
    for _ in 1:500; w = H * cumsum(et * normales(N)); M += periodogramme(w) / 500; E += std(w, corrected = false) / 500; end
    sortir("hp", ["theorie" => pic(lam), "trimestre" => pic(1600), "prix" => P[argmax(J)], "sd_prix" => std(cp, corrected = false), "hasard" => P[argmax(M)], "sd_hasard" => E, "part_prix" => sum(J[P.>=36]) / sum(J), "part_hasard" => sum(M[P.>=36]) / sum(M)])
end
hp()
