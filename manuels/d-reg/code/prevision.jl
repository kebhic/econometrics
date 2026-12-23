# Forme fonctionnelle et prévision, équations (8.3) à (8.10), bibliothèque standard
using LinearAlgebra, Statistics, DelimitedFiles, Printf

p, _ = readdlm("../donnees/pays_2019.csv", ',', header = true)
iso, x, y = String.(p[:, 1]), Float64.(p[:, 3]), Float64.(p[:, 4])
n, un = length(y), ones(length(y))

function mco(X, y)                                # décomposition QR
    F = qr(X); Q = Matrix(F.Q); b = F.R \ (Q'y); e = y - X * b; Ri = inv(F.R)
    (b = b, e = e, h = vec(sum(abs2, Q, dims = 2)), SCR = e'e, A = Ri * Ri',
     nu = size(X, 1) - size(X, 2), a = y - e)
end
function reset(X, y)                              # (8.4)
    m = mco(X, y); a = m.a / std(m.a); g = mco([X a.^2 a.^3], y)
    ((m.SCR - g.SCR) / 2) / (g.SCR / g.nu)
end
function queue(f, q, nu; N = 4000)                # P(F > f), chapitre 6
    function aire(a)
        t = range(a, pi / 2, length = N + 1)
        g = sin.(t).^(q - 1) .* abs.(cos.(t)).^(nu - 1)
        step(t) / 3 * (g[1] + g[end] + 4sum(g[2:2:end-1]) + 2sum(g[3:2:end-2]))
    end
    aire(atan(sqrt(q * f / nu))) / aire(0.0)
end
function critique(alpha, nu)
    a, b = 0.0, 1000.0
    for _ in 1:80
        c = (a + b) / 2
        queue(c^2, 1, nu) > alpha ? (a = c) : (b = c)
    end
    (a + b) / 2
end
function bande(m, x0)                             # (8.6)
    d = critique(0.05, m.nu) * sqrt(m.SCR / m.nu * (1 + x0' * m.A * x0))
    x0'm.b - d, x0'm.b + d
end

Xl, Xq, Xg = [un x], [un x x.^2], [un log.(x)]
lin, qua, lg = mco(Xl, y), mco(Xq, y), mco(Xg, log.(y))
r = x .<= 60                                      # sans les 12 pays les plus riches

# Prévision de chaque pays par les 174 autres : (8.7) et (8.8)
P = [y - lin.e ./ (1 .- lin.h)  y - qua.e ./ (1 .- qua.h)  exp.(log.(y) - lg.e ./ (1 .- lg.h))]
eqm = [sqrt(mean(abs2, y - c)) for c in eachcol(P)]            # en milliers de dollars
rel = [100median(abs.(y - c) ./ y) for c in eachcol(P)]        # en % de la vraie valeur

dz = x[findfirst(==("DZA"), iso)]
a, b = bande(lin, [1, dz]), exp.(bande(lg, [1, log(dz)]))
c, d = bande(lin, [1, 1]), exp.(bande(lg, [1, 0]))
res = ["pente" => lin.b[2], "pente_163" => mco(Xl[r, :], y[r]).b[2],
       "elasticite" => lg.b[2], "elasticite_163" => mco(Xg[r, :], log.(y[r])).b[2],
       "sommet" => -qua.b[2] / 2qua.b[3],         # (8.3)
       "reset_lin" => reset(Xl, y), "reset_log" => reset(Xg, log.(y)),
       "eqm_lin" => eqm[1], "eqm_qua" => eqm[2], "eqm_log" => eqm[3],
       "rel_lin" => rel[1], "rel_qua" => rel[2], "rel_log" => rel[3],
       "correction" => mean(exp.(lg.e)),          # (8.10)
       "dz_lin1" => a[1], "dz_lin2" => a[2], "dz_log1" => b[1], "dz_log2" => b[2],
       "pauvre_lin1" => c[1], "pauvre_lin2" => c[2], "pauvre_log1" => d[1], "pauvre_log2" => d[2]]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
