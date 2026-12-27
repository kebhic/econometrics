# Instruments de type shift-share, équations (9.1) à (9.9) : deux régions, choc chinois, équation par secteur, poids de Rotemberg, microcrédit en Algérie, faux chocs, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270409); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
groupes(v, g) = (D = Dict{Float64,Float64}(); for (a, b) in zip(v, g); D[b] = get(D, b, 0.0) + a; end; sum(abs2, values(D)))
residu(v, C, w) = v - C * ((C' * (w .* C)) \ (C' * (w .* v)))
function iv(y, x, z, C, w, g)                                        # (9.4) : effet, écart-type groupé par g, première étape
    y, x, z = residu(y, C, w), residu(x, C, w), residu(z, C, w); d = sum(w .* z .* x); b = sum(w .* z .* y) / d; ["effet" => b, "ecart_type" => sqrt(groupes(w .* z .* (y - b * x), g)) / abs(d), "premiere" => d / sum(w .* z .^ 2)]
end
function par_secteur(g, s, y, x, T, c)                               # (9.5) et (9.7) : même effet, calculé avec les secteurs ; écart-type groupé par famille de secteurs c
    m(v) = v - sum((T .== t) .* (dot(s[T.==t], v[T.==t]) / sum(s[T.==t])) for t in unique(T)); h = m(g); d = sum(s .* h .* x); b = sum(s .* h .* y) / d; ["effet" => b, "ecart_type" => sqrt(groupes(s .* h .* m(y - b * x), c)) / abs(d)]
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f) = (M = readdlm(f, ',', header = true); (M[1], Dict(c => j for (j, c) in enumerate(vec(M[2])))))

function exemple()                                                   # deux régions, deux secteurs
    P = [0.6 0.1; 0.2 0.3]; G = [10.0, 2]; z = P * G; y = [-4.0, -1]; x = [5.0, 2]; a = y .- mean(y); b = x .- mean(x); s = vec(mean(P, dims = 1)); ya = P' * a / 2 ./ s; xa = P' * b / 2 ./ s
    sortir("main", ["z_a" => z[1], "z_b" => z[2], "effet" => dot(z, a) / dot(z, b), "poids_textile" => s[1], "y_textile" => ya[1], "x_textile" => xa[1], "y_machines" => ya[2], "x_machines" => xa[2], "par_secteur" => sum(s .* G .* ya) / sum(s .* G .* xa)])
end
exemple()
function chine()                                                     # importations chinoises et emploi industriel, 722 zones, deux périodes
    M, J = lire("../donnees/chine_regions.csv"); c(n) = Float64.(M[:, J[n]]); t = 1.0 * (c("periode") .== 2); w = c("poids"); S = c("part_secteurs"); y, x, z, e = c("emploi"), c("imports"), c("instrument"), c("etat"); un = [ones(length(t)) t]
    C = hcat(un, (c(n) for n in ("part_industrie", "etudes", "etrangers", "femmes", "routine", "delocalisable"))..., (1.0 * (c("division") .== k) for k in 2:9)...); sortir("chine_mco", iv(y, x, x, C, w, e)[1:2])
    for (n, K) in (("simple", un), ("etude", C), ("parts", [C S]), ("parts_periode", [C S S .* t])); r = iv(y, x, z, K, w, e); sortir("chine_$n", [r; "fisher" => (r[3][2] / iv(x, z, z, K, w, e)[2][2])^2]); end
end
chine()
function secteurs()
    M, J = lire("../donnees/chine_secteurs.csv"); c(n) = Float64.(M[:, J[n]]); g, s, T, k = c("choc"), c("poids"), c("periode"), c("secteur"); fam = floor.(k / 10); sortir("secteurs", ["nombre" => length(g), "familles" => length(unique(fam)), "utiles" => sum(s)^2 / sum(s .^ 2)])
    for n in ("a", "b"); u, v = c("emploi_$n"), c("imports_$n"); sortir("secteurs_$n", ["brut" => sum(s .* g .* u) / sum(s .* g .* v); par_secteur(g, s, u, v, T, fam)]); end
    u, v = c("emploi_b"), c("imports_b"); A = s .* g .* v; A ./= sum(A); sortir("rotemberg", ["somme" => sum(A), "negatifs" => sum(A[A.<0])])                                                                                                     # (9.6)
    for n in (3571, 3944, 3651, 3661, 3577); i = k .== n; sortir("rotemberg_$n", ["poids" => sum(A[i]), "effet" => sum((s.*g.*u)[i]) / sum((s.*g.*v)[i])]); end
    i = .!in.(k, Ref((3571, 3944, 3651))); sortir("secteurs_sans_trois", par_secteur(g[i], s[i], u[i], v[i], T[i], fam[i]))
end
secteurs()
function angem()                                                     # microcrédits de l'ANGEM, 48 wilayas, 7 secteurs, 2013 et 2014
    D = Float64.(readdlm("../donnees/angem.csv", ',', header = true)[1][:, 2:15]); V0, V1 = D[:, 1:7], D[:, 8:14]; a0, a1 = sum(V0, dims = 1), sum(V1, dims = 1); P = V0 ./ sum(V0, dims = 2); N = sum(V1) / sum(V0) - 1; G = vec(a1 ./ a0) .- 1; y = vec(sum(V1, dims = 2) ./ sum(V0, dims = 2)) .- 1
    z = P * G; L = vec(sum(P .* ((a1 .- V1) ./ (a0 .- V0) .- 1), dims = 2)); c = vec(a0) / sum(V0)
    sortir("angem", ["national" => 100N, "agriculture" => 100G[1], "petite_industrie" => 100G[2], "services" => 100G[4], "commerce" => 100G[6], "min" => 100minimum(y), "max" => 100maximum(y), "prevu_min" => 100minimum(z), "prevu_max" => 100maximum(z), "utiles" => 1 / sum(abs2, c)])
    for (i, n) in ((6, "bejaia"), (16, "alger"), (2, "chlef"), (33, "illizi")); sortir("angem_$n", ["croissance" => 100y[i], "structure" => 100(z[i] - N), "local" => 100(y[i] - z[i])]); end
    for (n, v) in (("prevu", z), ("sans_soi", L)); X = [ones(48) v]; Q = inv(X' * X); h = Q * X' * y; r = y - X * h; sortir("angem_$n", ["pente" => h[2], "ecart_type" => sqrt((Q * (X' * (r .^ 2 .* X)) * Q)[2, 2] * 48 / 46), "r2" => 100 * (1 - sum(abs2, r) / sum(abs2, y .- mean(y)))]); end
end
angem()
function faux(R = 200, B = 1000)                                     # faux chocs : aucun effet, mais les régions aux mêmes secteurs ont les mêmes erreurs
    for K in (10, 50, 200)
        P = Matrix(reshape([(a = -log(u01()); a * (u01() < 0.5)) for _ in 1:R*K], K, R)') .+ 1e-9; P ./= sum(P, dims = 2); s = vec(mean(P, dims = 1)); k = sqrt(K); F = zeros(2)
        for _ in 1:B
            nu = [normale() for _ in 1:K]; g = [normale() for _ in 1:K]; e = [normale() for _ in 1:R]; y = k * P * nu + 0.5 * e; z = k * P * g; y .-= mean(y); z .-= mean(z); q = dot(z, z); h = dot(z, y) / q; r = y - h * z
            F += [abs(h) > 1.96 * sqrt(sum(abs2, z .* r) * R / (R - 2)) / q, abs(h) > 1.96 * sqrt(sum(abs2, (g .- dot(s, g) / sum(s)) .* k .* (P' * r))) / q]
        end
        sortir("faux_$K", ["habituel" => 100 * F[1] / B, "par_secteur" => 100 * F[2] / B])
    end
end
faux()
