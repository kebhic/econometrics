# Régression simple, équations (3.3) à (3.12), R de base
p <- read.csv("../donnees/pays_2019.csv")
x <- p$pib_hab
y <- p$conso_hab
n <- length(y)

Sxx <- sum((x - mean(x))^2)
Syy <- sum((y - mean(y))^2)
Sxy <- sum((x - mean(x)) * (y - mean(y)))

b1 <- Sxy / Sxx                                   # (3.3)
b0 <- mean(y) - b1 * mean(x)
e  <- y - b0 - b1 * x                             # résidus
s2 <- sum(e^2) / (n - 2)                          # (3.8)

reste <- x <= 60                                  # sans les 12 pays les plus riches
xr <- x[reste]; yr <- y[reste]

res <- c(constante = b0, pente = b1,
         et_constante = sqrt(s2 * (1 / n + mean(x)^2 / Sxx)),
         et_pente = sqrt(s2 / Sxx),               # (3.9)
         hc1_pente = sqrt(n / (n - 2) * sum((x - mean(x))^2 * e^2) / Sxx^2),
         s = sqrt(s2), R2 = 1 - sum(e^2) / Syy,
         r_carre = Sxy^2 / (Sxx * Syy),           # (3.10)
         pente_inverse = Sxy / Syy,               # (3.11)
         elasticite = b1 * mean(x) / mean(y),     # (3.12)
         pente_163 = sum((xr - mean(xr)) * (yr - mean(yr))) / sum((xr - mean(xr))^2),
         ajuste_algerie = b0 + b1 * x[p$iso == "DZA"],
         residu_algerie = e[p$iso == "DZA"])
cat(sprintf("%-15s %.10g\n", names(res), res), sep = "")
