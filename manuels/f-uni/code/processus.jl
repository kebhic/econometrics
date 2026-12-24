# Processus et stationnarité, équations (1.3) à (1.12) : prix à Alger et marches au hasard simulées, bibliothèque standard
using DelimitedFiles, Printf, Statistics

d = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]; p = log.(d[:, 3]); mois = d[2:end, 2]
rho(v, l = 1) = (c = v .- mean(v); c[l+1:end]'c[1:end-l] / c'c)      # autocorrélation au retard l
function droite(y, x)                                                # pente, t classique et résidus
    cx, cy = x .- mean(x), y .- mean(y); b = cx'cy / cx'cx; e = cy - b * cx; (b, b / sqrt(e'e / (length(y) - 2) / cx'cx), e)
end
sortir(nom; k...) = for (c, val) in pairs(k); @printf("%-20s %.10g\n", "$(nom)_$c", val); end
g0 = 3 / (1 - 0.5^2); ne = 100 * (1 - 0.5) / (1 + 0.5)               # calcul à la main : AR(1), phi = 0,5, variance des chocs 3, n = 100
sortir("main", g0 = g0, n_utile = ne, se_naif = sqrt(g0 / 100), se_juste = sqrt(g0 / ne), se_exact = sqrt(g0 / 100 * (1 + 2 * sum((1 - l / 100) * 0.5^l for l in 1:99))))
S = ["indice" => d[:, 3], "mensuelle" => 100 * diff(p), "annuelle" => 100 * (p[13:end] - p[1:end-12])]
for (nom, v) in S                                                    # les deux moitiés racontent-elles la même histoire ?
    h = length(v) ÷ 2; sortir(nom, moy1 = mean(v[1:h]), moy2 = mean(v[h+1:end]), sd1 = std(v[1:h]), sd2 = std(v[h+1:end]), rho1 = rho(v), rho12 = rho(v, 12))
end
v = S[3][2]; n = length(v); f = rho(v); ne = n * (1 - f) / (1 + f)    # observations utiles (1.9), puis somme de douze mois (1.11)
sortir("utile", n = n, n_utile = ne, moyenne = mean(v), se_naif = std(v) / sqrt(n), se_juste = std(v) / sqrt(ne), n_somme = n / 12, se_somme = std(v) / sqrt(n / 12))
v = S[2][2]; m = [mean(v[mois .== k]) for k in 1:12]; sortir("saison", mars = m[3], juillet = m[7], aout = m[8], decembre = m[12])
b, _, e = droite(100 * p, collect(0:length(p)-1) / 12)               # tendance fixe ou marche avec dérive
sortir("tendance", pente = b, rho1 = rho(e), derive = 12 * mean(v), sd_choc = std(v), sd_ecart = std(e))
etat = Ref(20261224); u() = (etat[] = mod(etat[] * 1664525 + 1013904223, 4294967296); (etat[] + 0.5) / 4294967296)
z() = (a = u(); sqrt(-2 * log(a)) * cos(2 * pi * u()))
function marches()                                                   # 2 000 paires de marches au hasard sans aucun lien, 100 dates
    niv = var = 0; c, y10, y100 = Float64[], Float64[], Float64[]
    for _ in 1:2000
        a = [z() for _ in 1:100]; b = [z() for _ in 1:100]; x, y = cumsum(a), cumsum(b)
        niv += abs(droite(y, x)[2]) > 1.96; var += abs(droite(b, a)[2]) > 1.96; push!(c, abs(cor(x, y))); push!(y10, x[10]); push!(y100, x[100])
    end
    sortir("hasard", var10 = mean(y10 .^ 2), var100 = mean(y100 .^ 2), rejet_niveaux = niv / 2000, rejet_chocs = var / 2000, corr_moy = mean(c))
end
marches()
