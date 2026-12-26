# Endogénéité et réponses multivariées, équations (8.1) à (8.9) : fonction de contrôle, probit bivarié, probit bivarié récursif, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

PHI(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2)); phi(z) = exp(-z * z / 2) / sqrt(2 * pi)
function legendre(n)                                                 # points et poids de Gauss et Legendre sur (0, 1)
    map(1:n) do i
        z = cos(pi * (i - 0.25) / (n + 0.5)); d = 0.0
        for _ in 1:50; a, b = 1.0, 0.0; for j in 1:n; a, b = ((2j - 1) * z * a - (j - 1) * b) / j, a; end; d = n * (z * a - b) / (z * z - 1); z -= a / d; end
        ((1 - z) / 2, 1 / ((1 - z * z) * d * d))
    end
end
const G = legendre(24)
phi2(a, b, r) = exp(-(a^2 + b^2 - 2 * r * a * b) / (2 * (1 - r^2))) / (2 * pi * sqrt(1 - r^2))
function PHI2(a, b, r)                                               # probabilité (8.5) : loi normale à deux dimensions, intégrale de la proposition 2
    t = asin(r); s = PHI(a) * PHI(b); for (x, w) in G; k, c = sincos(x * t); s += w * t / (2 * pi) * exp(-(a^2 + b^2 - 2 * a * b * k) / (2 * c^2)); end; s
end
function sommet(fonction, t, h = 1e-4)                               # maximum par la méthode de Newton ; dérivée seconde par différences du score
    k = length(t); pointe(j) = [i == j ? h : 0.0 for i in 1:k]; courbure(t) = reduce(hcat, [(fonction(t + pointe(j))[2] - fonction(t - pointe(j))[2]) / (2 * h) for j in 1:k]); l, g = fonction(t)
    for _ in 1:100
        H = courbure(t); pas = (H + H') \ (-2 * g); a = 1.0; dot(pas, g) < 0 && (pas = g / maximum(abs, g) / 5)                       # le sommet n'est pas dans cette direction : on suit la pente
        local u, m, q
        while true; u = t + a * pas; m, q = fonction(u); (m >= l - 1e-9 * (1 + abs(l) * 1e-4) || a < 1e-8) && break; a /= 2; end
        t, l, g = u, m, q; maximum(abs, a * pas) < 1e-9 && break
    end
    H = courbure(t); (t = t, V = inv(-(H + H') / 2), l = l)
end
function probit(y, X, p = ones(length(y)))                           # p : nombre de personnes par ligne
    s = 2 * y .- 1; sommet(t -> (v = s .* (X * t); F = max.(PHI.(v), 1e-300); (sum(p .* log.(F)), X' * (p .* s .* phi.(v) ./ F))), zeros(size(X, 2)))
end
function deux(y, d, X, Z, p = ones(length(y)), r0 = 0.0)             # probit bivarié (8.5) ; X contient d si le modèle est récursif (8.7) ; dernier paramètre : corrélation
    k = size(X, 2); s = 2 * y .- 1; q = 2 * d .- 1
    function f(t)
        r = t[end]; abs(r) > 0.995 && return (-Inf, zeros(length(t)))
        a = s .* (X * t[1:k]); b = q .* (Z * t[k+1:end-1]); c = s .* q * r; P = max.(PHI2.(a, b, c), 1e-300); e = sqrt(1 - r^2)
        sum(p .* log.(P)), [X' * (p .* s .* phi.(a) .* PHI.((b - c .* a) / e) ./ P); Z' * (p .* q .* phi.(b) .* PHI.((a - c .* b) / e) ./ P); sum(p .* s .* q .* phi2.(a, b, c) ./ P)]
    end
    sommet(f, [probit(y, X, p).t; probit(d, Z, p).t; r0])
end
function mc(y, X, Z, p = ones(length(y)))                            # doubles moindres carrés, écarts-types robustes ; Z = X : moindres carrés
    W = Z * ((Z' * (p .* Z)) \ (Z' * (p .* X))); A = inv(W' * (p .* W)); b = A * (W' * (p .* y)); e = y - X * b; (b = b, s = sqrt.(diag(A * (W' * (p .* e .^ 2 .* W)) * A)))
end
moyenne(v, p) = sum(v .* p) / sum(p); met(M, j, v) = (N = float(copy(M)); N[:, j] .= v; N); ec(m, i) = sqrt(m.V[i, i])
function effet(t, V, X, j, p = ones(size(X, 1)))                     # effet moyen (8.8) de la colonne j, de 0 à 1, en points, et son écart-type
    X1, X0 = met(X, j, 1), met(X, j, 0); k = size(X, 2); a, b = X1 * t[1:k], X0 * t[1:k]; h = zeros(length(t)); for i in 1:k; h[i] = moyenne(phi.(a) .* X1[:, i] - phi.(b) .* X0[:, i], p); end
    100 * moyenne(PHI.(a) - PHI.(b), p), 100 * sqrt(dot(h, V * h))
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end; lire(f) = (r = readdlm(f, ',', Float64, header = true)[1]; [r[:, j] for j in axes(r, 2)])

sortir("main", ["demi" => PHI2(0, 0, 0.5), "moins" => PHI2(0, 0, -0.5), "fort" => PHI2(0, 0, 0.9), "exact" => 0.25 + asin(0.5) / (2 * pi), "si_oui" => 2 * PHI2(0, 0, 0.5), "echelle" => 1 / sqrt(1 - 0.6^2)])
function couples()                                                   # 753 couples : le revenu du reste du ménage est-il une cause choisie ?
    y, jeunes, grands, age, etudes, exper, r, mari = lire("../donnees/couples.csv"); W = hcat(ones(length(y)), jeunes, grands, age, etudes, exper, exper .^ 2 / 100); Z = hcat(W, mari); g = mc(r, Z, Z); v = r - Z * g.b; X = hcat(W, r); m = probit(y, X); C = hcat(X, v); o = probit(y, C); k = o.t[9] * sqrt(mean(v .^ 2)); b2 = mc(y, X, Z); b1 = mc(y, X, X)
    sortir("mari", ["premiere" => g.b[8], "ecart_premiere" => g.s[8], "F" => (g.b[8] / g.s[8])^2])
    sortir("revenu", ["probit" => m.t[8], "ecart" => ec(m, 8), "controle" => o.t[8], "ecart_controle" => ec(o, 8), "residu" => o.t[9], "ecart_residu" => ec(o, 9), "z" => o.t[9] / ec(o, 9), "rho" => k / sqrt(1 + k^2), "echelle" => o.t[8] / sqrt(1 + k^2),
        "points" => 100 * mean(phi.(X * m.t)) * m.t[8], "points_controle" => 100 * mean(phi.(C * o.t)) * o.t[8], "droite" => 100 * b1.b[8], "ecart_droite" => 100 * b1.s[8], "dmc" => 100 * b2.b[8], "ecart_dmc" => 100 * b2.s[8]])
end
couples()
function deux_reponses()                                             # une visite au moins, une assurance ; 4 406 personnes
    d = lire("../donnees/visites.csv"); y = float(d[1] .> 0); q = d[7]; noms = ["constante", "sante_mauvaise", "sante_excellente", "maladies", "homme", "etudes"]; X = hcat(ones(length(y)), d[2:6]...); un = ones(length(y))
    la = probit(y, X).l + probit(q, X).l; m = deux(y, q, X, X); e = sqrt.(diag(m.V)); sortir("visite", noms .=> m.t[1:6]); sortir("ecart_visite", noms .=> e[1:6]); sortir("assurance", noms .=> m.t[7:12]); sortir("ecart_assurance", noms .=> e[7:12])
    a, b = X * m.t[1:6], X * m.t[7:12]; P = PHI2.(a, b, m.t[13]); A, B = PHI.(a), PHI.(b)
    sortir("ensemble", ["rho" => m.t[13], "ecart" => e[13], "vrais" => m.l, "vrais_separes" => la, "LR" => 2 * (m.l - la), "les_deux" => 100 * mean(y .* q), "prevu" => 100 * mean(P), "independant" => 100 * mean(A .* B), "visite_si_assure" => 100 * mean(P) / mean(B), "visite_sinon" => 100 * mean(A - P) / (1 - mean(B))])
    Xq = hcat(X, q); a = probit(y, Xq); m = deux(y, q, Xq, X, un, 0.3); sortir("sans_instrument", ["probit", "ecart_probit", "bivarie", "ecart_bivarie", "rho", "ecart_rho"] .=> [effet(a.t, a.V, Xq, 7)..., effet(m.t, m.V, Xq, 7)..., m.t[14], ec(m, 14)])
end
deux_reponses()
function meres()                                                     # 254 654 mères : un troisième enfant et le travail
    g1, g2, q, age, y, p = lire("../donnees/meres.csv"); z = float(g1 .== g2); a = (age .- 30) / 10; W = hcat(ones(length(y)), a, a .^ 2, g1, g2); X = hcat(W, q); Z = hcat(W, z)
    w = 100 * [moyenne(y, p), moyenne(q, p), moyenne(y, p .* (1 .- q)), moyenne(y, p .* q), moyenne(y, p .* z), moyenne(y, p .* (1 .- z)), moyenne(q, p .* z), moyenne(q, p .* (1 .- z))]
    sortir("meres", ["travail", "troisieme", "travail_deux", "travail_trois", "travail_meme", "travail_mixte", "troisieme_meme", "troisieme_mixte", "wald"] .=> [w; 100 * (w[5] - w[6]) / (w[7] - w[8])])
    b1 = mc(y, X, X, p); b2 = mc(y, X, Z, p); a = probit(y, X, p); la = a.l + probit(q, Z, p).l; m = deux(y, q, X, Z, p); s = deux(y, q, X, W, p, 0.1); X1, X0 = met(X, 6, 1) * m.t[1:6], met(X, 6, 0) * m.t[1:6]; Z1, Z0 = met(Z, 6, 1) * m.t[7:12], met(Z, 6, 0) * m.t[7:12]; c = Z * m.t[7:12]; r = m.t[13]
    sortir("enfant", ["droite", "ecart_droite", "dmc", "ecart_dmc", "probit", "ecart_probit", "bivarie", "ecart_bivarie", "coefficient", "rho", "ecart_rho", "LR", "instrument", "ecart_instrument", "conformes", "traites", "sans", "ecart_sans", "rho_sans", "ecart_rho_sans"] .=>
        [100 * b1.b[6], 100 * b1.s[6], 100 * b2.b[6], 100 * b2.s[6], effet(a.t, a.V, X, 6, p)..., effet(m.t, m.V, X, 6, p)..., m.t[6], r, ec(m, 13), 2 * (m.l - la), m.t[12], ec(m, 12),
         100 * moyenne(PHI2.(X1, Z1, r) - PHI2.(X1, Z0, r) - PHI2.(X0, Z1, r) + PHI2.(X0, Z0, r), p) / moyenne(PHI.(Z1) - PHI.(Z0), p), 100 * moyenne(PHI2.(X1, c, r) - PHI2.(X0, c, r), p) / moyenne(PHI.(c), p), effet(s.t, s.V, X, 6, p)..., s.t[12], ec(s, 12)])
end
meres()

const etat = Ref(20270308); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function essai(cas)                                                  # 1 000 personnes ; effet choisi, corrélation 0,5 ; erreurs normales, puis de forme tordue
    N = permutedims(reshape([normale() for _ in 1:4000], 4, 1000)); c = cas == "normale" ? N[:, 1] : (N[:, 1] .^ 2 .- 1) / sqrt(2); u = sqrt(0.5) * (c + N[:, 2]); v = sqrt(0.5) * (c + N[:, 3]); z = repeat([0.0, 1.0], 500); x = N[:, 4]; un = ones(1000)
    q = float(-0.5 .+ z + 0.5 * x + v .> 0); m1 = float(-0.5 .+ 0.5 * x + u .> 0); m0 = float(0.5 * x + u .> 0); y = ifelse.(q .== 1, m1, m0); i = (-0.5 .+ 0.5 * x + v .<= 0) .& (0.5 .+ 0.5 * x + v .> 0); X, Z, W = hcat(un, x, q), hcat(un, x, z), hcat(un, x)
    t = deux(y, q, X, Z).t; w = deux(y, q, X, W).t; e = [effet(k, zeros(length(k), length(k)), X, 3)[1] for k in (probit(y, X).t, t, w)]; [100 * mean(m1 - m0), 100 * mean((m1-m0)[i]), e[1], 100 * mc(y, X, Z).b[3], e[2], e[3], e[2]^2, e[3]^2, t[7], w[6], e[3] > 0]
end
for cas in ("normale", "tordue")                                     # 100 échantillons
    F = mean([essai(cas) for _ in 1:100]); sortir("sim_" * cas, ["vrai", "conformes", "probit", "dmc", "bivarie", "sans", "dispersion", "dispersion_sans", "rho", "rho_sans", "sans_positif"] .=> [F[1:6]; sqrt(F[7] - F[5]^2); sqrt(F[8] - F[6]^2); F[9:11]])
end
