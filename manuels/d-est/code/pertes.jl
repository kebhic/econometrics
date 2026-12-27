# M-estimation, équations (1.1) à (1.10) : cinq nombres, Newton, 48 wilayas, plan d'épargne, influence et simulation, bibliothèque standard
using DelimitedFiles, LinearAlgebra, Printf, Statistics

const etat = Ref(20270411); u01() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296); normale() = (a = u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()))
function m_estimer(score, t)                                         # score(t) donne psi, une ligne par observation, et la courbure A
    for _ in 1:200                                                   # (1.9) : méthode de Newton
        psi, A = score(t); pas = A \ vec(mean(psi, dims = 1)); t = t + pas; maximum(abs, pas) < 1e-12 * (1 + maximum(abs, t)) && break
    end
    psi, A = score(t); I = inv(A); n = size(psi, 1); V = I * (psi' * psi / n) * I' / n; (t, sqrt.(diag(V)))                          # (1.8) : écart-type sandwich
end
lineaire(y, X) = t -> (X .* (y - X * t), X' * X / length(y))         # moindres carrés
huber(y, X, c) = t -> (u = y - X * t; (X .* clamp.(u, -c, c), X' * (X .* (abs.(u) .< c)) / length(y)))                               # (1.4)
logit(y, X) = t -> (p = 1 ./ (1 .+ exp.(-X * t)); (X .* (y - p), X' * (X .* (p .* (1 .- p))) / length(y)))
rapport(y, x) = t -> (reshape(y - t[1] * x, :, 1), fill(mean(x), 1, 1))
disperse(y) = t -> ([y .- t[1] (y .- t[1]) .^ 2 .- t[2]^2], [1 0; 2*mean(y .- t[1]) 2*t[2]])                                         # moyenne et écart-type ensemble
ecart(y) = sqrt(mean((y .- mean(y)) .^ 2)); largeur(u) = median(abs.(u .- median(u))) / 0.6745                                      # écart-type résistant aux valeurs extrêmes
mediane(y) = (m = median(y); h = 0.9 * min(ecart(y), largeur(y)) * length(y)^-0.2; f = mean(exp.(-0.5 * ((y .- m) / h) .^ 2)) / (h * sqrt(2 * pi)); (m, 1 / (2 * f * sqrt(length(y)))))
sortir(nom, t) = for (c, val) in t; @printf("%-34s %.10g\n", "$(nom)_$c", val); end
lire(f, c) = (M = readdlm(f, ',', header = true); n = vec(M[2]); [Float64.(M[1][:, findfirst(==(k), n)]) for k in c])

function exemples()                                                  # cinq nombres, puis Newton sur la perte log cosh : le départ compte
    y = [1.0, 2, 3, 4, 20]; un = ones(5, 1); a, sa = m_estimer(lineaire(y, un), zeros(1)); h, sh = m_estimer(huber(y, un, 3), [3.0]); sortir("main", ["moyenne" => a[1], "ecart_moyenne" => sa[1], "mediane" => median(y), "huber" => h[1], "ecart_huber" => sh[1]])
    for d in (1.0, 1.2); t = d; for k in 1:3; t -= sinh(2 * t) / 2; sortir(@sprintf("newton_%g", d), ["etape_$k" => t]); end; end
end
exemples()
function wilayas()                                                   # entreprises créées en 2021 pour 1 000 habitants
    pop, cre = lire("../donnees/wilayas.csv", ("population", "creations")); y = 1000 * cre ./ pop; n = length(y); un = ones(n, 1); c = 1.345 * largeur(y)
    a, sa = m_estimer(lineaire(y, un), zeros(1)); h, sh = m_estimer(huber(y, un, c), [median(y)]); r, sr = m_estimer(rapport(1000 * cre, pop), zeros(1)); q, sq = mediane(y); e, se = m_estimer(disperse(y), [0.7, 0.4])
    sortir("wilayas", ["moyenne" => a[1], "ecart_moyenne" => sa[1], "mediane" => q, "ecart_mediane" => sq, "c" => c, "huber" => h[1], "ecart_huber" => sh[1], "coupees" => sum(abs.(y .- h[1]) .>= c), "pays" => r[1], "ecart_pays" => sr[1], "dispersion" => e[2], "ecart_dispersion" => se[2]])
    i = argmax(y); z = y[setdiff(1:n, i)]; psi, A = huber(y, un, c)(h)                                                               # (1.10) : retirer la wilaya la plus haute
    sortir("sans_max", ["valeur" => y[i], "moyenne" => mean(z), "mediane" => median(z), "huber" => m_estimer(huber(z, un[2:end, :], c), [median(z)])[1][1], "influence_moyenne" => -(y[i] - a[1]) / (n - 1), "influence_huber" => -psi[i, 1] / A[1, 1] / (n - 1)])
end
wilayas()
function epargne()
    y, e, q, g, m, s = lire("../donnees/epargne.csv", ("patrimoine", "eligible", "revenu", "age", "marie", "taille")); n = length(y); un = ones(n, 1); a, sa = m_estimer(lineaire(y, un), zeros(1)); d, sd = mediane(y)
    sortir("epargne", ["moyenne" => a[1], "ecart_moyenne" => sa[1], "mediane" => d, "ecart_mediane" => sd, "nuls" => 100 * mean(y .== 0)])
    for c in (1, 10, 100, 1000); h, sh = m_estimer(huber(y, un, c), [d]); sortir("epargne_huber_$c", ["valeur" => h[1], "ecart_type" => sh[1]]); end
    X = [un e q / 10 q .^ 2 / 1000 g / 10 g .^ 2 / 100 m s]; a, sa = m_estimer(lineaire(y, X), zeros(8)); c = 1.345 * largeur(y - X * a); h, sh = m_estimer(huber(y, X, c), a); l, sl = m_estimer(logit(1.0 * (y .> 0), X), zeros(8))      # à revenu, âge et famille donnés
    sortir("eligible", ["moindres_carres" => a[2], "ecart_carres" => sa[2], "c" => c, "huber" => h[2], "ecart_huber" => sh[2], "logit" => l[2], "ecart_logit" => sl[2]])
end
epargne()
function simuler(nom, part, S = 2000)                                # loi normale, puis une observation sur dix cinq fois plus dispersée
    for n in (25, 100, 400)
        T = zeros(3); C = zeros(2); un = ones(n, 1)
        for _ in 1:S
            y = [(u01() < part ? 5 : 1) * normale() for _ in 1:n]; h, sh = m_estimer(huber(y, un, 1.345), [median(y)]); m = mean(y); T += [m, median(y), h[1]] .^ 2; C += [abs(m) < 1.96 * ecart(y) / sqrt(n), abs(h[1]) < 1.96 * sh[1]]
        end
        t = sqrt.(n * T / S); sortir("sim_$(nom)_$n", ["moyenne" => t[1], "mediane" => t[2], "huber" => t[3], "couverture_moyenne" => 100 * C[1] / S, "couverture_huber" => 100 * C[2] / S])
    end
end
simuler("normale", 0); simuler("melange", 0.1)
