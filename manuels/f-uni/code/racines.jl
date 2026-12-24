# Racines unitaires, équations (5.1) à (5.12) : tests ADF, PP et KPSS, lois simulées, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

base(n, k) = (t = (0:n-1) .- (n - 1) / 2; [fill(1 / sqrt(n), n) t / norm(t)][:, 1:k])                                                  # termes déterministes orthonormés : rien, constante, constante et tendance
function df(y, k, X = zeros(length(y) - 1, 0))                       # régression de la variation sur le niveau passé (5.2), (5.5)
    n = size(X, 1); d = diff(y)[end-n+1:end]; A = [y[end-n:end-1] base(n, k) X]; V = inv(A'A); b = V * (A'd); e = d - A * b; m = size(A, 2); s2 = e'e / (n - m); se = sqrt(s2 * V[1, 1])
    (rho = b[1], se = se, t = b[1] / se, e = e, s2 = s2, bic = n * log(e'e / n) + m * log(n))
end
function adf(y, k, p, m, S = zeros(length(y), 0))                    # p variations passées, à partir de la date m, saisons S éventuelles
    d = diff(y); i = m+1:length(d); X = zeros(length(i), 0); for j in 1:p; X = [X d[i.-j]]; end; df(y, k, [X S[i.+1, :]])
end
longue(e, L) = (e'e + 2 * sum((1 - l / (L + 1)) * (e[l+1:end]'e[1:end-l]) for l in 1:L; init = 0.0)) / length(e)                        # variance de long terme, poids de Bartlett (5.7)
pp(y, k, L) = (r = df(y, k); n = length(r.e); g = r.e'r.e / n; l = longue(r.e, L); sqrt(g / l) * r.t - (l - g) * n * r.se / (2 * sqrt(l * r.s2)))                       # Phillips et Perron (5.8)
kpss(y, k, L) = (Q = base(length(y), k); e = y - Q * (Q'y); sum(cumsum(e) .^ 2) / length(y)^2 / longue(e, L))                           # KPSS (5.10)
function dfvite(y, Q)                                                # même t que df, par projection, pour les simulations
    n = length(y) - 1; a = y[1:n]; a = a - Q * (Q'a); d = diff(y); d = d - Q * (Q'd); r = a'd / a'a; r / sqrt((d'd - r * a'd) / (n - 1 - size(Q, 2)) / a'a)
end
etat = Ref(20261231); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u())); normales(n) = [normale() for _ in 1:n]
sortir(nom, t) = for (c, val) in t; @printf("%-20s %.10g\n", "$(nom)_$c", val); end
y0 = [4.0, 2, 2, 0]; r0 = df(y0, 0); sortir("main", ["rho" => r0.rho, "se" => r0.se, "t" => r0.t, "kpss" => kpss(y0, 1, 0)])            # calcul à la main
d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; mois = Int.(d[:, 2]); S = [(m == j) - 1 / 12 for m in mois, j in 2:12]
p = 100 * log.(d[:, 3]); m2 = 100 * log.(d[:, 4]); f = log.(readdlm("../donnees/poisson.csv", ',', Float64, header = true)[1][:, 2]); loi = Dict{Int,Matrix{Float64}}()
bande(n) = floor(Int, 4 * (n / 100)^0.25)
function simuler(n)                                                  # lois sous l'hypothèse nulle : 5 000 séries de 276 et de 97 dates
    Q = [base(n - 1, k) for k in 0:2]; T = zeros(5000, 5); L = bande(n)
    for i in 1:5000; e = normales(n); w = cumsum(e); T[i, :] = [dfvite(w, Q[1]), dfvite(w, Q[2]), dfvite(w, Q[3]), kpss(e, 1, L), kpss(e, 2, L)]; end
    loi[n] = T; sortir("loi$n", [["df$(k)_$a" => sort(T[:, k+1])[50a] for k in 0:2 for a in (1, 5, 10)]; ["kpss$(k)_$a" => sort(T[:, k+3])[5000-50a] for k in 1:2 for a in (10, 5, 1)]])
end
simuler(276); simuler(97); sortir("loi276", ["student5" => mean(loi[276][:, 2] .< -1.645)])
sans(y, S) = (A = [S base(length(y), 2)]; y - S * ((A'A) \ (A'y))[1:11])                                                                 # série sans ses saisons, tendance conservée
function decrire(nom, y, k, s, m)
    C = [adf(y, k, j, m, s) for j in 0:m]; j = argmin([c.bic for c in C]) - 1; a = adf(y, k, j, j, s); z = size(s, 2) == 0 ? y : sans(y, s); n = nom == "poisson" ? 97 : 276; T = loi[n]; v = pp(z, k, bande(n)); w = kpss(z, k, bande(n))
    sortir(nom, ["retards" => j, "rho" => a.rho, "adf" => a.t, "p_adf" => mean(T[:, k+1] .<= a.t), "adfmax" => C[m+1].t, "pp" => v, "p_pp" => mean(T[:, k+1] .<= v), "kpss" => w, "p_kpss" => mean(T[:, k+3] .>= w), "kpss12" => kpss(z, k, 12)])
end
decrire("prix", p, 2, S, 12); decrire("hausse", diff(p), 1, S[2:end, :], 12); decrire("monnaie", m2, 2, S, 12); decrire("croissance", diff(m2), 1, S[2:end, :], 12); decrire("poisson", f, 1, zeros(97, 0), 5)
function puissance(seuil)                                            # puissance et faux rejets : 2 000 séries de 97 dates
    Q = base(96, 1)
    for c in (1.0, 0.95, 0.9, 0.8, 0.6)
        r = 0
        for _ in 1:2000; e = normales(97); w = copy(e); c < 1 && (w[1] = e[1] / sqrt(1 - c^2)); for t in 2:97; w[t] = c * w[t-1] + e[t]; end; r += dfvite(w, Q) < seuil; end
        sortir("puissance", ["phi$(round(Int, 100c))" => r / 2000])
    end
    h0 = h6 = 0
    for _ in 1:2000; e = normales(98); w = cumsum(e[2:end] - 0.8 * e[1:end-1]); h0 += dfvite(w, Q) < seuil; h6 += adf(w, 1, 6, 6).t < seuil; end
    sortir("puissance", ["ma0" => h0 / 2000, "ma6" => h6 / 2000])
end
puissance(sort(loi[97][:, 2])[250])
for n in (50, 200, 800)                                              # régression fallacieuse (5.12) : 1 000 paires de marches sans lien
    T = [(x = cumsum(normales(n)); y = cumsum(normales(n)); x = x .- mean(x); y = y .- mean(y); b = x'y / x'x; abs(b) / sqrt((y'y - b * x'y) / (n - 2) / x'x)) for _ in 1:1000]
    sortir("fallacieuse$n", ["rejet" => mean(T .> 1.96), "t_moyen" => mean(T)])
end
