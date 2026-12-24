# Doubles moindres carrés, équations (3.2) à (3.9), bibliothèque standard
using LinearAlgebra, DelimitedFiles, Printf

d = readdlm("../donnees/etudes.csv", ',', Float64, header = true)[1]
y, x, ex, age, z4, z2 = log.(d[:, 1]), d[:, 2], d[:, 3] / 10, d[:, 4] / 10, d[:, 10], d[:, 11]
G = [d[:, 5:8] reduce(hcat, [Float64.(d[:, 9] .== r) for r in 2:9])]; W = [ex ex .^ 2 G]
function dmc(y, X, Z)                                          # une constante est ajoutée ; sortie : coefficient et écart-type de la première variable
    n = length(y); X, Z = [ones(n) X], [ones(n) Z]
    Xh = Z * ((Z'Z) \ (Z'X))                                   # première étape (3.2)
    A = inv(Xh'Xh); b = A * (Xh'y)                             # seconde étape (3.3)
    e, f = y - X * b, y - Xh * b; S = Xh .* e                  # bons résidus, avec X ; mauvais résidus, avec X chapeau
    V = A * (S'S) * A * n / (n - size(X, 2))                   # (3.6)
    s(r) = sqrt(r'r / (n - size(X, 2)) * A[2, 2])
    (b = b[2], et = sqrt(V[2, 2]), juste = s(e), faux = s(f), Xh = Xh, bb = b)
end
moindres(y, X) = dmc(y, X, X)
mco, un, deux = moindres(y, [x W]), dmc(y, [x W], [z4 W]), dmc(y, [x W], [z4 z2 W])
p, r = moindres(x, [z4 W]), moindres(y, [z4 W])                                             # première étape et forme réduite
main = moindres(y, [deux.Xh[:, 2] W])                                                       # deux régressions à la suite
v = x - deux.Xh[:, 2]; fc = moindres(y, [x W v])                                            # fonction de contrôle (3.9)
x0 = moindres(x, z4).bb; oubli = moindres(y, [(x0[1] .+ x0[2] * z4) W])                     # contrôles oubliés à la première étape
ages = dmc(y, [x W], [z4 z2 age age .^ 2 G])                                                # l'expérience aussi est endogène
m = readdlm("../donnees/poisson.csv", ',', Float64, header = true)[1]; q, pr = log.(m[:, 3]), log.(m[:, 2])
mer = [dmc(q, pr, m[:, c]) for c in ([8], [9], [8, 9], [8, 9, 10, 11])]
res = Any["n" => length(y), "mco" => mco.b, "mco_et" => mco.et, "etape" => p.b, "etape_et" => p.et, "reduite" => r.b, "reduite_et" => r.et, "un" => un.b, "un_et" => un.et,
       "deux" => deux.b, "deux_et" => deux.et, "deux_juste" => deux.juste, "deux_faux" => main.faux, "a_la_main" => main.b, "controle" => fc.b, "controle_v" => fc.bb[end],
       "oubli" => oubli.b, "ages" => ages.b, "ages_et" => ages.et]
for (nom, t) in zip(("vagues", "vent", "mer2", "mer4"), mer)
    push!(res, nom => t.b, nom * "_et" => t.et)
end
for (nom, val) in res
    @printf("%-11s %.10g\n", nom, val)
end
