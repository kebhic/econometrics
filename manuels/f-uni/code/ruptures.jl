# Ruptures, équations (6.1) à (6.12) : dater un changement, puis refaire les tests ; M2 et prix à Alger, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

base(n, k) = (t = (0:n-1) .- (n - 1) / 2; [fill(1 / sqrt(n), n) t / norm(t)][:, 1:k])                                                  # termes déterministes orthonormés : constante, tendance
function balayage(y, h)                                              # F de Chow à chaque date possible (6.2) à (6.4), h observations au moins de chaque côté
    n = length(y); k = h:n-h; c = cumsum(y); T = c[n]; g = [j * (n - j) / n * (c[j] / j - (T - c[j]) / (n - j))^2 for j in k]; k, g ./ ((y'y - T^2 / n .- g) / (n - 2))
end
longue(e, L) = (e'e + 2 * sum((1 - l / (L + 1)) * (e[l+1:end]'e[1:end-l]) for l in 1:L)) / length(e)                                    # variance de long terme, poids de Bartlett
kpss(e, L) = sum(cumsum(e) .^ 2) / length(e)^2 / longue(e, L)        # e : résidus, moyenne ou deux moyennes retirées (6.11)
coupe(y, k) = [y[1:k] .- mean(y[1:k]); y[k+1:end] .- mean(y[k+1:end])]                                                                   # écarts aux deux moyennes
function preparer(n, h)                                              # saut et changement de pente à chaque date, orthogonalisés
    Q = base(n, 2); K = h:n-h-1; U = zeros(length(K), n); V = zeros(length(K), n); t = 0:n-1
    for (i, k) in enumerate(K)
        a = float.(t .>= k); a -= Q * (Q'a); a /= norm(a); b = max.(0.0, t .- k .+ 1); b -= Q * (Q'b); b -= a * (a'b); U[i, :] = a; V[i, :] = b / norm(b)
    end
    Q, K, U, V
end
function zivot(y, P)                                                 # plus petit t de Dickey et Fuller parmi toutes les dates (6.9), (6.10)
    Q, K, U, V = P; a = y[1:end-1]; a = a - Q * (Q'a); b = diff(y); b = b - Q * (Q'b); u, v, p, q = U * a, V * a, U * b, V * b
    aa = a'a .- u .^ 2 .- v .^ 2; ab = a'b .- u .* p .- v .* q; bb = b'b .- p .^ 2 .- q .^ 2; r = ab ./ aa; t = r ./ sqrt.((bb - r .* ab) / (length(b) - 5) ./ aa); i = argmin(t); t[i], K[i]
end
etat = Ref(20270102); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
k0, F0 = balayage([1.0, 3, 2, 6, 8, 7], 1); sortir("main", ["F$i" => f for (i, f) in zip(k0, F0)])                                       # calcul à la main
d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; an = Int.(d[:, 1]); mois = Int.(d[:, 2]); S = [(m == j) - 1 / 12 for m in mois, j in 2:12]
sans(y, S) = (A = [S base(length(y), 2)]; y - S * ((A'A) \ (A'y))[1:11])                                                                 # série sans ses saisons, tendance conservée
date(i) = 100 * an[i+1] + mois[i+1]                                  # 201204 : avril 2012
const n, h = 275, 41; sup = [maximum(balayage(normales(n), h)[2]) for _ in 1:5000]                                                       # loi du plus grand F sous l'hypothèse nulle (6.5)
s0 = sort(sup); sortir("loi", ["s10" => s0[4500], "s5" => s0[4750], "s1" => s0[4950], "naif" => mean(sup .> 3.84)])
function etudier(nom, c)
    x = sans(100 * diff(log.(d[:, c])), S[2:end, :]); k, F = balayage(x, h); i = argmax(F); m = k[i]; a, b = x[1:m], x[m+1:end]; s1, s2 = std(a), std(b)
    W = [(mean(x[j+1:end]) - mean(x[1:j]))^2 / (var(x[1:j]) / j + var(x[j+1:end]) / (n - j)) for j in k]                                 # version robuste (6.7)
    D = sort([(e = normales(n); k[argmax(balayage([mean(a) .+ s1 * e[1:m]; mean(b) .+ s2 * e[m+1:end]], h)[2])]) for _ in 1:2000])       # précision de la date (6.6)
    sortir(nom, ["F" => F[i], "p" => mean(sup .>= F[i]), "date" => date(m + 1), "avant" => mean(a), "apres" => mean(b), "sd1" => s1, "sd2" => s2, "W" => maximum(W), "dateW" => date(k[argmax(W)] + 1), "bas" => date(D[100] + 1), "haut" => date(D[1900] + 1), "kpss0" => kpss(x .- mean(x), 5), "kpss1" => kpss(coupe(x, m), 5)])
    x, m
end
M, kM = etudier("monnaie", 4); etudier("prix", 3)
v0 = [kpss(coupe(normales(n), kM), 5) for _ in 1:2000]; sortir("monnaie", ["seuil_kpss" => sort(v0)[1900], "p_kpss" => mean(v0 .>= kpss(coupe(M, kM), 5))])
function deux(M)                                                     # deux ruptures, toutes les paires de dates (6.12)
    c1 = [0; cumsum(M)]; c2 = M'M; best = (Inf, 0, 0)
    for a in h:n-2h, b in a+h:n-h
        s = c2 - c1[a+1]^2 / a - (c1[b+1] - c1[a+1])^2 / (b - a) - (c1[n+1] - c1[b+1])^2 / (n - b); s < best[1] && (best = (s, a, b))
    end
    s0 = c2 - c1[n+1]^2 / n; e = coupe(M, kM); s1 = e'e; s2, a, b = best; bic(s, m) = n * log(s / n) + (1 + 2m) * log(n)
    sortir("deux", ["date1" => date(a + 1), "date2" => date(b + 1), "m1" => mean(M[1:a]), "m2" => mean(M[a+1:b]), "m3" => mean(M[b+1:end]), "F" => (s1 - s2) / (s2 / (n - 3)), "bic0" => bic(s0, 0), "bic1" => bic(s1, 1), "bic2" => bic(s2, 2)])
end
deux(M); P = preparer(275, h); Z = [zivot(cumsum(normales(276)), P)[1] for _ in 1:2000]                                                  # Zivot et Andrews : niveau, tendance, saut et pente
z0 = sort(Z); sortir("zivot", ["s1" => z0[20], "s5" => z0[100], "s10" => z0[200]])
for (nom, c) in (("monnaie", 4), ("prix", 3))
    t, k = zivot(sans(100 * log.(d[:, c]), S), P); sortir("zivot", ["t_$nom" => t, "date_$nom" => date(k + 1), "p_$nom" => mean(Z .<= t)])
end
function saut(s, Q = base(199, 1), f = 0.5)                          # un saut trompe le test de Dickey et Fuller (6.8) : phi = 0,5, 200 dates
    r = 0; acc = 0.0
    for _ in 1:1000
        w = normales(200); w[1] /= sqrt(1 - f^2); for t in 2:200; w[t] += f * w[t-1]; end
        w[101:200] .+= s; c = w .- mean(w); acc += c[2:end]'c[1:end-1] / c'c; a = w[1:199]; a = a - Q * (Q'a); b = diff(w); b = b - Q * (Q'b); p = a'b / a'a; r += p / sqrt((b'b - p * a'b) / 197 / a'a) < -2.88
    end
    g = 1 / (1 - f^2); sortir("saut", ["adf$s" => r / 1000, "rho$s" => acc / 1000, "theorie$s" => (f * g + s^2 / 4) / (g + s^2 / 4)])
end
foreach(saut, (0, 3, 5, 6, 8))
