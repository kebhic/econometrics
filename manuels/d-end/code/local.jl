# Effet local moyen du traitement, équations (8.3) à (8.9) : troisième enfant et travail des mères, bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

f = readdlm("../donnees/familles.csv", ',', Float64, header = true)[1]; g1, g2, d, age, y, n = eachcol(f)      # une ligne = n mères identiques
z = Float64.(g1 .== g2); moy(v, s = ones(length(v))) = sum(n .* s .* v) / sum(n .* s)
function dmc(y, d, Z; W = zeros(length(y), 0), s = ones(length(y)))  # doubles moindres carrés pondérés par le nombre de mères, écart-type robuste
    p = n .* s; W = [ones(length(y)) W]; q(A, B) = (A .* p)' * B; r(V) = V - W * (q(W, W) \ q(W, V)); y, d, Z = r(y), r(d), r(reshape(collect(Z), length(y), :))
    a = q(Z, Z) \ q(Z, d); h = Z * a; b = q(h, y) / q(h, d); u = y - b * d
    (b, sqrt(sum(p .* (h .* u) .^ 2)) / q(h, h), a[1], sum(p) * (q(Z, u)' * (q(Z, Z) \ q(Z, u))) / q(u, u))
end
sortir(nom; k...) = for (c, val) in pairs(k); @printf("%-18s %.10g\n", "$(nom)_$c", val); end
C = 0.7 - 0.3; sortir("main", itt = 7.8 - 6.2, conformes = C, effet = (7.8 - 6.2) / C, y1 = (6.6 - 3) / C, y0 = (3.2 - 1.2) / C, naif = 9.6 - 4.4)      # calcul à la main
A, N = moy(d, 1 .- z), 1 - moy(d, z); C = 1 - A - N
sortir("types", toujours = A, jamais = N, conformes = C, part_d1 = C * moy(z) / moy(d), y_toujours = moy(y, d .* (1 .- z)), y_jamais = moy(y, (1 .- d) .* z),
       y1_conf = (moy(y .* d, z) - moy(y .* d, 1 .- z)) / C, y0_conf = (moy(y .* (1 .- d), 1 .- z) - moy(y .* (1 .- d), z)) / C)       # (8.6), (8.7)
b, s = dmc(y, d, d); sortir("mco", b = b, se = s); b, s = dmc(y, z, z); p, sp = dmc(d, z, z); sortir("reduite", y = b, se_y = s, d = p, se_d = sp, F = (p / sp)^2)
b, s = dmc(y, d, z); sortir("effet", b = b, se = s); b, s = dmc(y, d, z, W = [g1 g2]); sortir("controles", b = b, se = s)
G, F = g1 .* g2, (1 .- g1) .* (1 .- g2)                              # deux garçons, deux filles
bg, s, a = dmc(y, d, G, s = 1 .- F); sortir("garcons", b = bg, se = s, conformes = a); bf, s, a = dmc(y, d, F, s = 1 .- G); sortir("filles", b = bf, se = s, conformes = a)
b, s, a, S = dmc(y, d, [G F]); sortir("deux", b = b, se = s, S = S, poids = (b - bf) / (bg - bf))
for l in (21, 26, 31)
    t = Float64.(l .<= age .<= l + 4); be, se, pc = dmc(y, d, z, s = t); sortir("age$l", b = be, se = se, part = moy(t), part_conf = moy(t) * pc / C)       # (8.8)
end
