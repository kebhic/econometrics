# Cointégration, méthode d'Engle et Granger, équations (5.1) à (5.10) : deux séries à la main, Brent et WTI, puis monnaie, prix et pétrole en Algérie, et quatre simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270505); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
normales(n) = (v = [u01() for _ in 1:2cld(n, 2)]; a = sqrt.(-2 * log.(v[1:2:end])); [a .* cos.(2pi * v[2:2:end]); a .* sin.(2pi * v[2:2:end])][1:n])
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
carres(X, y) = (I = inv(X' * X); b = I * (X' * y); (b, y - X * b, I))
fixes(n, k) = [ones(n) (1:n) .- (n + 1) / 2][:, 1:k]                 # rien, constante, constante et tendance
passe(d, m, p) = [d[m+j-i] for j in 1:length(d)-m, i in 1:p]
function adf(y, k, p, m = p)                                         # (5.5) : p variations passées ; m : première date commune, pour comparer les p
    d = diff(y); n = length(d); X = [y[m+1:n] fixes(n - m, k) passe(d, m, p)]; b, e, I = carres(X, d[m+1:n]); N, q = size(X); (rho = b[1], t = b[1] / sqrt(e'e / (N - q) * I[1, 1]), bic = N * log(e'e / N) + q * log(N))
end
choisir(y, k, P) = argmin([adf(y, k, p, P).bic for p in 0:P]) - 1
function corde(y, X, k = 1)                                          # (5.3) : première étape, la relation de long terme
    b, z, I = carres([fixes(length(y), k) X], y); n = length(y); (b = b[k+1:end], z = z, r2 = 1 - z'z / sum(abs2, y .- mean(y)), t = b[k+1] / sqrt(z'z / (n - length(b)) * I[k+1, k+1]))
end
const SURFACE = Dict((1, 1) => (-2.86154, -2.8903, -4.234, -40.04), (1, 2) => (-3.41049, -4.3904, -9.036, -45.374), (2, 1) => (-3.33613, -6.1101, -6.823, 0), (2, 2) => (-3.78057, -9.5106, -12.074, 0), (3, 1) => (-3.74066, -8.5632, -10.852, 27.982), (3, 2) => (-4.1189, -11.8922, -19.031, 77.332))
seuil(N, k, n) = sum(c / (n - 1.0)^(i - 1) for (i, c) in enumerate(SURFACE[N, k]))      # (5.6) : seuil à 5 % de MacKinnon, N séries
function ecm(y, x, z, p = 1)                                         # (5.7) : que fait chaque série quand la corde est tendue ?
    dy = diff(y); dx = diff(x); n = length(dy); X = [z[p+1:n] ones(n - p) passe(dy, p, p) passe(dx, p, p)]; f(d) = ((b, e, I) = carres(X, d[p+1:n]); (b[1], b[1] / sqrt(e'e / (n - p - size(X, 2)) * I[1, 1]))); (y = f(dy), x = f(dx))
end
function dols(y, x, q = 2)                                           # (5.10) : variations passées, présentes et futures de x ; écart-type de Newey et West
    d = diff(x); n = length(y); t = q+2:n-q; X = [x[t] ones(length(t)) [d[i-1+j] for i in t, j in -q:q]]; b, e, I = carres(X, y[t]); s = (X * I[:, 1]) .* e; N = length(t); L = floor(Int, N^(1 / 3) + 1e-9)
    b[1], sqrt((s's + 2sum((1 - l / (L + 1)) * (s[l+1:N]' * s[1:N-l]) for l in 1:L)) * N / (N - size(X, 2)))
end
demi(r, b) = log(0.5) / log(1 + r.y[1] - b * r.x[1])                 # (5.8) : temps pour perdre la moitié de l'écart

function exemple()                                                   # huit dates, à la main
    x = [1.0, 2, 4, 3, 5, 7, 6, 8]; y = [3.0, 4, 7, 5, 10, 14, 13, 16]; c = corde(y, x); a = adf(c.z, 0, 0); sortir("main", ["beta" => c.b[1], "rho" => a.rho, "t" => a.t, "r2" => c.r2])
    A = [0.6 0.5; 0.4 0.5]; l = sort(real.(eigvals(A))); sortir("matrice", ["petite" => l[1], "grande" => l[2], "a1" => A[1, 1] - 1, "a2" => A[2, 1], "b2" => A[1, 2] / (A[1, 1] - 1)])      # (5.9)
end
function etude(nom, y, X, k, P = 6)                                  # la méthode en deux étapes, avec p choisi par le BIC, puis 1 et 4, et le résultat le plus net
    c = corde(y, X, k); p = choisir(c.z, 0, P); sortir(nom, ["beta" => c.b[1], "r2" => c.r2, "t_naif" => c.t, "retards" => p, "t" => adf(c.z, 0, p).t, "t1" => adf(c.z, 0, 1).t, "t4" => adf(c.z, 0, 4).t, "seuil" => seuil(1 + size(X, 2), k, length(y)), "plus_net" => minimum(adf(c.z, 0, i).t for i in 0:P)]); c
end
seule(nom, y, k) = sortir("seule_" * nom, ["niveau" => adf(y, k, choisir(y, k, 6)).t, "seuil" => seuil(1, k, length(y)), "hausse" => adf(diff(y), 1, choisir(diff(y), 1, 6)).t])
function petroles()                                                  # Brent et WTI, par mois
    d = readdlm("../donnees/petroles.csv", ',', header = true)[1]; an = d[:, 1]; B = log.(d[:, 3]); W = log.(d[:, 4]); seule("brent", B, 1); seule("wti", W, 1)
    for (a, g) in (("tout", an .> 0), ("avant_2011", an .< 2011), ("depuis_2011", an .>= 2011)); c = etude("petroles_" * a, B[g], W[g], 1); r = ecm(B[g], W[g], c.z); b, s = dols(B[g], W[g]); sortir("petroles_" * a, ["n" => sum(g), "brent" => r.y[1], "t_brent" => r.y[2], "wti" => r.x[1], "t_wti" => r.x[2], "demi_vie" => demi(r, c.b[1]), "dols" => b, "ecart" => s]); end
    etude("petroles_inverse", W, B, 1); z = 100corde(B, W).z; j = argmax(z); sortir("ecart", ["type" => std(z, corrected = false), "max" => z[j], "max_annee" => an[j], "max_mois" => d[j, 2], "dernier" => z[end], "douze" => adf(z, 0, 12).t])
end
function algerie()                                                   # par trimestre
    d = readdlm("../donnees/algerie_petrole.csv", ',', header = true)[1]; q(j) = reshape(Float64.(d[:, j]), 3, :); P = log.(vec(mean(q(3), dims = 1))); M = log.(q(4)[3, :]); C = log.(vec(mean(q(5), dims = 1)))
    seule("petrole", P, 1); seule("monnaie", M, 2); seule("prix", C, 2)
    for (k, a) in ((1, "constante"), (2, "tendance")), (nom, y, X) in (("monnaie_prix", M, C), ("prix_monnaie", C, M), ("monnaie_petrole", M, P), ("prix_petrole", C, P), ("les_trois", M, [C P])); etude("$(nom)_$a", y, X, k); end
end
exemple(); petroles(); algerie()
deux(n) = Matrix(reshape(normales(2n), 2, :)')
function memoire(z, l); for t in 2:length(z); z[t] += l * z[t-1]; end; z; end
for (n, m) in ((92, 5000), (475, 2000))                              # deux marches sans aucun lien : lois et faux liens
    S = reduce(hcat, [begin w = cumsum(deux(n), dims = 1); c = corde(w[:, 1], w[:, 2]); [adf(c.z, 0, 0).t, c.r2, abs(c.t)] end for _ in 1:m]); T = S[1, :]
    sortir("sans_lien_$n", ["seuil" => sort(T)[m÷20], "mackinnon" => seuil(2, 1, n), "faux_student" => 100mean(S[3, :] .> 1.96), "r2" => mean(S[2, :]), "faux_df" => 100mean(T .< seuil(1, 1, n)), "faux_eg" => 100mean(T .< seuil(2, 1, n))])
end
for n in (92, 475), l in (0.95, 0.9, 0.8, 0.6)                       # une vraie corde, plus ou moins molle : la voit-on ?
    sortir("puissance_$(n)_$l", ["trouve" => 100mean((v = deux(n); w = cumsum(v[:, 1]); adf(corde(w + memoire(v[:, 2], l), w).z, 0, 0).t < seuil(2, 1, n)) for _ in 1:500)])
end
for n in (50, 100, 200, 400)                                         # la pente de long terme : vitesse, et intervalles
    S = reduce(hcat, [begin v = deux(n); w = cumsum(v[:, 1]); y = w + memoire(0.5v[:, 1] + sqrt(0.75) * v[:, 2], 0.5); c = corde(y, w); b, s = dols(y, w); e = c.b[1] - 1; [e, abs(e / (c.b[1] / c.t)) < 1.96, b - 1, abs(b - 1) < 1.96s] end for _ in 1:1000])
    sortir("pente_$n", ["erreur" => sqrt(mean(S[1, :] .^ 2)), "moyenne" => mean(S[1, :]), "couverture" => 100mean(S[2, :]), "dols_erreur" => sqrt(mean(S[3, :] .^ 2)), "dols_moyenne" => mean(S[3, :]), "dols_couverture" => 100mean(S[4, :])])
end
