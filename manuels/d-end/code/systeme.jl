# Équations simultanées : marché de Fulton et modèle de consommation, équations (6.3) à (6.12), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf, Statistics

lire(f) = readdlm(f, ',', Float64, header = true)[1]
m, k = lire("../donnees/poisson.csv"), lire("../donnees/klein.csv"); q, p, J, M = log.(m[:, 3]), log.(m[:, 2]), m[:, 4:7], m[:, 8:11]
reste(v, W) = (B = [ones(size(v, 1)) W]; v - B * ((B'B) \ (B'v)))
proj(Z, v) = Z * ((Z'Z) \ (Z'v))
function reduite(y, z, W)                                            # effet de z sur y dans la forme réduite (6.3), t robuste
    n = length(y); y, z = reste(y, W), reste(z, W); b = z'y / z'z; e = y - b * z
    [b, b / sqrt(sum((z .* e) .^ 2) * n / (n - size(W, 2) - 2)) * z'z]
end
function groupe(y, Z, W)                                             # F classique de plusieurs variables
    n = length(y); y, Z = reste(y, W), reste(Z, W); h = proj(Z, y); h'h / size(Z, 2) / (sum((y - h) .^ 2) / (n - size(W, 2) - size(Z, 2) - 1))
end
function dmc(y, x, W, Z)                                             # doubles moindres carrés d'une équation du système
    n = length(y); y, x, Z = reste(y, W), reste(x, W), reste(Z, W); h = proj(Z, x); b = h'y / h'h; u = y - b * x
    r = ["pente" => b, "se" => sqrt(sum((h .* u) .^ 2) * n / (n - size(W, 2) - 2)) / h'h]; size(Z, 2) > 1 ? [r; "S" => sum(proj(Z, u) .^ 2) / (u'u / n)] : r
end
function robuste(y, x, W, Z, lim)                                    # Anderson et Rubin : racines de A b^2 + B b + C
    n, l = length(y), size(Z, 2); y, x, Z = reste(y, W), reste(x, W), reste(Z, W); f = lim / (n - size(W, 2) - 1 - l); g(a, b) = (1 + f) * a'proj(Z, b) - f * a'b
    A, B, C = g(x, x), -2 * g(x, y), g(y, y); D = sqrt(B^2 - 4 * A * C); ["bas" => (-B - D) / (2 * A), "haut" => (-B + D) / (2 * A)]
end
pente(y, x, z) = (w = z .- mean(z); w'y / w'x)                       # pente de y sur x avec l'instrument z
sortir(nom, s) = for (c, val) in s; @printf("%-18s %.10g\n", nom * "_" * c, val); end
f, z = [0, 0, 1, 1.0], [0, 1, 0, 1.0]; pm, qm = 6 .+ 2 * f + z, 14 .+ 4 * f - z                                           # calcul à la main
sortir("main", ["mco" => pente(qm, pm, pm), "demande" => pente(qm, pm, z), "offre" => pente(qm, pm, f)])
v = M[:, 1:1]
sortir("reduite", ["vagues_q", "t_q", "vagues_p", "t_p", "F_jours_q", "F_jours_p"] .=> [reduite(q, v[:, 1], J); reduite(p, v[:, 1], J); groupe(q, J, v); groupe(p, J, v)])
d = dmc(q, p, J, v); a = -d[1][2]; sortir("demande", [d; robuste(q, p, J, v, 3.841458820694124)]); sortir("offre", dmc(q, p, v, J)); sortir("inverse", dmc(p, q, v, J))
for (nom, W) in (("vagues", v), ("mer4", M))                         # pente inverse de l'offre, puis part de la taxe payée par l'acheteur (6.8)
    h = robuste(p, q, W, J, 9.487729036781154); sortir("ens_" * nom, [h; "part" => 1 / (1 + a * h[2][2])])
end
C, Y, D = k[:, 2], k[:, 8], k[:, 6] + k[:, 11]
conso(C, Y, D) = (b = pente(C, Y, D); r = pente(C, Y, Y); ["mco" => r, "iv" => b, "k_mco" => 1 / (1 - r), "k_iv" => 1 / (1 - b)])
s = conso(C, Y, D); mD = pente(C, D, D); u = C .- mean(C) - s[2][2] * (Y .- mean(Y))
sortir("conso", [s; ["identite" => round(maximum(abs.(Y - C - D)), digits = 6), "m" => mD, "mci" => mD / (1 + mD), "k_direct" => pente(Y, D, D), "DW" => sum(diff(u) .^ 2) / u'u]])
sortir("avant41", conso(C[1:end-1], Y[1:end-1], D[1:end-1])); sortir("variations", conso(diff(C), diff(Y), diff(D)))
