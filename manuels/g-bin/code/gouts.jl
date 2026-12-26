# Probit multinomial et logit mixte, équations (6.1) à (6.9) : simulateur GHK, suites de Halton, vraisemblance simulée, goûts de chaque personne, simulations, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

PHI(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2))
function INV(p)                                                      # inverse de la loi normale : formule de Wichura (1988), algorithme AS 241
    q = p - 0.5
    if abs(q) <= 0.425
        r = 0.180625 - q * q
        return q * evalpoly(r, (3.3871328727963666080e0, 1.3314166789178437745e2, 1.9715909503065514427e3, 1.3731693765509461125e4, 4.5921953931549871457e4, 6.7265770927008700853e4, 3.3430575583588128105e4, 2.5090809287301226727e3)) /
                   evalpoly(r, (1.0, 4.2313330701600911252e1, 6.8718700749205790830e2, 5.3941960214247511077e3, 2.1213794301586595867e4, 3.9307895800092710610e4, 2.8729085735721942674e4, 5.2264952788528545610e3))
    end
    r = sqrt(-log(q < 0 ? p : 1 - p))
    if r <= 5
        r -= 1.6
        x = evalpoly(r, (1.42343711074968357734e0, 4.63033784615654529590e0, 5.76949722146069140550e0, 3.64784832476320460504e0, 1.27045825245236838258e0, 2.41780725177450611770e-1, 2.27238449892691845833e-2, 7.74545014278341407640e-4)) /
            evalpoly(r, (1.0, 2.05319162663775882187e0, 1.67638483018380384940e0, 6.89767334985100004550e-1, 1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4, 1.05075007164441684324e-9))
    else
        r -= 5
        x = evalpoly(r, (6.65790464350110377720e0, 5.46378491116411436990e0, 1.78482653991729133580e0, 2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3, 2.71155556874348757815e-5, 2.01033439929228813265e-7)) /
            evalpoly(r, (1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2, 7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7, 2.04426310338993978564e-15))
    end
    q < 0 ? -x : x
end
L(z) = 1 / (1 + exp(-z)); lnL(z) = z > 0 ? -log1p(exp(-z)) : z - log1p(exp(z))
halton(p, n) = [(f = 1.0; x = 0.0; while i > 0; f /= p; x += f * (i % p); i = div(i, p); end; x) for i in 51:n+50]                     # n termes de la suite de Halton de base p, après les 50 premiers
par_ligne(x, n, R) = permutedims(reshape(x, R, n)); tirages(n, R, k) = [par_ligne(INV.(halton(p, n * R)), n, R) for p in (2, 3, 5)[1:k]]
function sommet(fonction, t, h = 1e-4)                               # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
    k = length(t); pointe(j) = [i == j ? h : 0.0 for i in 1:k]; courbure(t) = reduce(hcat, [(fonction(t + pointe(j))[2] - fonction(t - pointe(j))[2]) / (2 * h) for j in 1:k]); l, g = fonction(t)
    for _ in 1:100
        H = courbure(t); pas = (H + H') \ (-2 * g); a = 1.0; dot(pas, g) < 0 && (pas = g / maximum(abs, g) / 5)                       # le sommet n'est pas dans cette direction : on suit la pente
        local u, m, q
        while true; u = t + a * pas; m, q = fonction(u); (m >= l - 1e-9 || a < 1e-8) && break; a /= 2; end
        t, l, g = u, m, q; maximum(abs, a * pas) < 1e-9 && break
    end
    H = courbure(t); t, inv(-(H + H') / 2), l
end
function ghk(v, S, u)                                                # probabilité (6.6) que le premier choix gagne ; v : utilités, le choix étudié en premier ; S : covariances ; u : un vecteur de tirages, un tableau par étape
    J = size(v, 2); D = hcat(-ones(J - 1), Matrix(1.0I, J - 1, J - 1)); C = cholesky(Symmetric(D * S * D')).L; a = -v * D'; P = ones(size(u[1])); e = Matrix{Float64}[]
    for m in 1:J-1; s = a[:, m] .* ones(1, size(P, 2)); for q in 1:m-1; s -= C[m, q] * e[q]; end; F = PHI.(s / C[m, m]); P = P .* F; m < J - 1 && push!(e, INV.(F .* u[m])); end
    vec(mean(P, dims = 2))
end
function panel(y, X, g, Z)                                           # vraisemblance simulée (6.7) ; X : écarts entre A et B ; g : personne ; Z : un vecteur de tirages, un tableau par variable ; le premier coefficient est fixe
    k = size(X, 2); s = 2 * y .- 1; Zg = [z[g, :] for z in Z]; n = maximum(g); somme(M) = (r = zeros(n, size(M, 2)); for c in axes(M, 2), i in axes(M, 1); r[g[i], c] += M[i, c]; end; r)
    function fonction(t, tout = false)
        v = X * t[1:k] .* ones(1, size(Zg[1], 2)); for j in eachindex(Zg); v .+= t[k+j] .* X[:, j+1] .* Zg[j]; end
        v = s .* v; A = somme(lnL.(v)); m = maximum(A, dims = 2); w = exp.(A .- m); q = mean(w, dims = 2); w = w ./ sum(w, dims = 2); e = s .* L.(-v) .* w[g, :]
        G = hcat(somme(sum(e, dims = 2) .* X), [somme(sum(e .* Zg[j], dims = 2) .* X[:, j+1]) for j in eachindex(Zg)]...); l = sum(log.(q) + m); tout ? (l, G, w) : (l, vec(sum(G, dims = 1)))
    end
end
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end

S = [1.0 0 0; 0 1 0.5; 0 0.5 1]; un(u) = ghk(zeros(1, 3), S, [reshape(u, 1, :)])[1]                                                    # calcul à la main : une voiture, deux bus de corrélation 0,5
sortir("main", ["tirage_1" => un([0.4]), "tirage_2" => un([0.8]), "moyenne" => un([0.4, 0.8]), "exact" => 0.25 + asin(0.75) / (2 * pi), "mille" => un(halton(2, 1000)), "une_fois" => (0.8 + 0.3) / 2, "deux_fois" => (0.8^2 + 0.3^2) / 2, "carre" => ((0.8 + 0.3) / 2)^2])
d = readdlm("../donnees/transport.csv", ',', Float64, header = true)[1]; y = Int.(d[:, 1]); n = length(y); X = [hcat(fill(j == 1, n), fill(j == 2, n), fill(j == 3, n), d[:, 3+j] / 60, d[:, 7+j] / 10, d[:, 11+j] / 60, j == 1 ? d[:, 2] / 10 : zeros(n)) for j in 1:4]     # probit multinomial : 210 voyages du chapitre 5
u = [par_ligne(halton(p, n * 100), n, 100) for p in (2, 3)]
function probit(libre)                                               # erreurs de variance 1 ; corrélation rho entre train, bus et voiture ; score par différences
    function ln(t)
        S = Matrix(1.0I, 4, 4); libre && (S[2:4, 2:4] += t[8] * (ones(3, 3) - I)); v = reduce(hcat, [x * t[1:7] for x in X]); P = zeros(n)
        for j in 1:4; i = y .== j; o = [j; setdiff(1:4, j)]; P[i] = ghk(v[i, o], S[o, o], [a[i, :] for a in u]); end; log.(P)
    end
    t = [2.0, 2, 2, -3, -0.1, -0.1, 0.1]; libre && push!(t, 0.3); l = sum(ln(t)); k = length(t); pointe(j) = [i == j ? 1e-4 : 0.0 for i in 1:k]; local W
    for _ in 1:300                                                   # pas de Berndt, Hall, Hall et Hausman : les scores des personnes remplacent la dérivée seconde
        G = reduce(hcat, [(ln(t + pointe(j)) - ln(t - pointe(j))) / 2e-4 for j in 1:k]); W = inv(G' * G); pas = W * vec(sum(G, dims = 1)); a = 1.0
        while (libre && !(-0.4 < (t+a*pas)[8] < 0.99)) || (sum(ln(t + a * pas)) < l - 1e-9 && a > 1e-8); a /= 2; end
        t += a * pas; l = sum(ln(t)); maximum(abs, a * pas) < 1e-10 && break
    end
    t, sqrt.(diag(W)), l
end
noms = ["c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion", "rho"]; l0 = probit(false)[3]; t, e, l = probit(true); sortir("probit", [noms .=> t; "vrais" => l; "vrais_sans" => l0; "LR" => 2 * (l - l0); "valeur" => 10 * t[6] / t[5]]); sortir("ecart_probit", noms .=> e)

d = readdlm("../donnees/rail.csv", ',', Float64, header = true)[1]; g = Int.(d[:, 1]); y = d[:, 2]; N = maximum(g); X = (d[:, 3:6] - d[:, 7:10]) ./ [10 60 1 1]; noms = ["prix", "duree", "changement", "confort"]           # 235 voyageurs, 2 929 choix, Pays-Bas, 1987 ; prix en dizaines de florins
simple(f, k) = t -> ((l, q) = f([t; zeros(k - 1)]); (l, q[1:k])); f = panel(y, X, g, [zeros(N, 1) for _ in 1:3]); b, W, l0 = sommet(simple(f, 4), zeros(4)); G = f([b; zeros(3)], true)[2][:, 1:4]; B = W * G' * G * W
sortir("logit", [noms .=> b; "vrais" => l0; "valeur" => 10 * b[2] / b[1]]); sortir("ecart_logit", noms .=> sqrt.(diag(W))); sortir("groupe", noms .=> sqrt.(diag(B)))                                                      # écarts-types simples, puis groupés par personne
valeur(t, W, a, c) = (h = zeros(length(t)); h[a] = 1 / t[c]; h[c] = -t[a] / t[c]^2; (10 * t[a] / t[c], 10 * sqrt(h' * W * h))); sortir("valeur_logit", ["moyenne", "ecart"] .=> collect(valeur(b, B, 2, 1)))
function trois(t)
    local Z, f, W, l
    for r in (50, 200, 500); Z = tirages(N, r, 3); f = panel(y, X, g, Z); t, W, l = sommet(f, t); sortir("tirages_$r", ["vrais" => l, "prix" => t[1], "duree" => t[2], "s_duree" => t[5]]); end
    t, W, l, f, Z
end
t, W, l, f, Z = trois([2 * b; 1; 1; 1]); noms = [noms; "s_duree"; "s_changement"; "s_confort"]; sortir("mixte", [noms .=> t; "LR" => 2 * (l - l0)]); sortir("ecart_mixte", noms .=> sqrt.(diag(W)))
m = 10 * t[2] / t[1]; s = 10 * abs(t[5] / t[1]); sortir("valeur", ["moyenne" => m, "ecart_moyenne" => valeur(t, W, 2, 1)[2], "dispersion" => s, "negatif" => PHI(-m / s), "plus_de_30" => PHI((m - 30) / s)])                 # loi de la valeur d'une heure (6.8), en florins
q = 10 * (t[2] .+ t[5] * vec(sum(f(t, true)[3] .* Z[1], dims = 2))) / t[1]; sortir("personne", ["moyenne" => mean(q), "dispersion" => std(q, corrected = false), "minimum" => minimum(q), "maximum" => maximum(q), "negatif" => mean(q .< 0)])      # valeur attendue de chaque personne (6.9)
c = tirages(1, 20000, 1)[1]; for p in (5, 10, 20, 30); sortir("rapide_$p", ["logit" => L(b[1] * p / 10 - b[2] / 2), "mixte" => mean(L.(t[1] * p / 10 .- (t[2] .+ t[5] * c) / 2))]); end                                     # un train plus rapide de trente minutes, plus cher de p florins

etat = Ref(20270306); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
Z = tirages(200, 100, 1); g = repeat(1:200, inner = 8); Q = [zeros(200, 1)]
function essai()                                                     # 200 personnes et 8 choix ; prix : -1 pour tous ; durée : moyenne -1, dispersion 1
    a = repeat([normale() for _ in 1:200], inner = 8); X = permutedims(reshape([normale() for _ in 1:3200], 2, 1600)); v = -X[:, 1] + (a .- 1) .* X[:, 2]; y = Float64.([u01() for _ in 1:1600] .< L.(v))
    b, W, _ = sommet(simple(panel(y, X, g, Q), 2), zeros(2)); t, C, _ = sommet(panel(y, X, g, Z), [1.2 * b; 0.8]); [b; abs(b[2] / b[1] - 1) < 1.96 * valeur(b, W, 2, 1)[2] / 10; t[1]; abs(t[3]); abs(t[2] / t[1] - 1) < 1.96 * valeur(t, C, 2, 1)[2] / 10]
end
F = reduce(hcat, [essai() for _ in 1:100]); sortir("sim", ["logit_prix", "logit_duree", "logit_couverture", "mixte_prix", "mixte_dispersion", "mixte_couverture"] .=> vec(mean(F, dims = 2)))
