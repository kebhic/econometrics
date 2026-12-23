# Moindres carrés généralisés, équations (4.5) à (4.10), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

function mcp(X, y, v)                                          # (4.5) : variances proportionnelles à v
    w = 1 ./ v; A = inv(X' * (w .* X)); b = A * (X' * (w .* y))
    e = y - X * b; h = w .* vec(sum((X * A) .* X, dims = 2))
    z = X .* (w .* e ./ (1 .- h))
    (b = b[2], tous = b, e = e, et = sqrt(sum(w .* e.^2) / (length(y) - size(X, 2)) * A[2, 2]),
     hc3 = sqrt((A * (z'z) * A)[2, 2]))                        # (4.9)
end
cste(x) = [ones(length(x)) x]

# Ménages d'Engel : dispersion liée au revenu
d = readdlm("../donnees/engel.csv", ',', Float64, header = true)[1]
x, y = d[:, 1], d[:, 2]
X, un, k = cste(x), ones(length(y)), x .< maximum(x)           # k : sans le revenu le plus élevé
m0, m1 = mcp(X, y, un), mcp(X, y, x.^2)
g = (cste(log.(x)) \ log.(m0.e.^2))[2]                         # (4.7)
m2 = mcp(X, y, x.^g)
haus = (m0.b - m1.b) / sqrt(m0.hc3^2 - m1.hc3^2)               # (4.10)

# 48 wilayas : faut-il pondérer par la population ?
w = readdlm("../donnees/wilayas_2008.csv", ',', header = true)[1]
pop, U, analph = Float64.(w[:, 4]), cste(Float64.(w[:, 5])), Float64.(w[:, 6])
w0, w1 = mcp(U, analph, ones(48)), mcp(U, analph, 1 ./ pop)

# Algérie, prix et monnaie : erreur autorégressive
a = readdlm("../donnees/algerie_mensuel.csv", ',', Float64, header = true)[1]
an(v) = 100 * (log.(v[13:end]) - log.(v[1:end-12]))
quasi(z, f) = [sqrt(1 - f^2) * z[1:1, :]; z[2:end, :] - f * z[1:end-1, :]]   # (4.6)
function prais(p, M)
    f, s = 0.0, nothing
    for _ in 1:100
        s = mcp(quasi(M, f), vec(quasi(p, f)), ones(length(p)))
        u = p - M * s.tous; f = u[2:end]'u[1:end-1] / sum(abs2, u[1:end-1])  # (4.8)
    end
    f, s
end
f, s = prais(an(a[:, 3]), cste(an(a[:, 4])))

res = ["mco" => m0.b, "mco_hc3" => m0.hc3, "mcp" => m1.b, "mcp_et" => m1.et, "mcp_hc3" => m1.hc3,
       "puissance" => g, "mcgf" => m2.b, "mcgf_hc3" => m2.hc3, "hausman" => haus,
       "mco_sans" => mcp(X[k, :], y[k], un[k]).b, "mcp_sans" => mcp(X[k, :], y[k], x[k].^2).b,
       "wil_mco" => w0.b, "wil_mco_hc3" => w0.hc3, "wil_mcp" => w1.b, "wil_mcp_hc3" => w1.hc3,
       "phi" => f, "dz_pente" => s.b, "dz_et" => s.et, "dz_t" => s.b / s.et,
       "rho_residus" => s.e[2:end]'s.e[1:end-1] / sum(abs2, s.e)]
for (nom, val) in res
    @printf("%-16s %.10g\n", nom, val)
end
