# Moyennes conditionnelles et droite, équations (1.13) à (1.16), R de base
w <- read.csv("../donnees/wilayas_2008.csv")
y <- w$analphabetisme
x <- w$urbanisation
zones <- c("Nord", "Hauts-Plateaux", "Sud")

D <- sapply(zones, function(z) as.numeric(w$zone == z))   # indicatrices, 48 x 3
m <- solve(crossprod(D), crossprod(D, y))                 # (D'D)^{-1} D'y
ajuste <- D %*% m                                         # moyenne de sa zone
u <- y - ajuste                                           # écart à cette moyenne

SCT <- sum((y - mean(y))^2)                               # dispersion totale
SCI <- sum(u^2)                                           # dispersion dans les zones
pente <- sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)

pente_zone <- function(z) {
  a <- x[w$zone == z]; b <- y[w$zone == z]
  sum((a - mean(a)) * (b - mean(b))) / sum((a - mean(a))^2)
}
res <- c(moyenne = mean(y), moyenne_pop = sum(w$population * y) / sum(w$population),
         m_nord = m[1], m_plateaux = m[2], m_sud = m[3],
         SCT = SCT, SCI = SCI, part_zones = 1 - SCI / SCT,
         orthogonalite = max(abs(crossprod(D, u))) / sum(abs(y)),
         pente = pente, constante = mean(y) - pente * mean(x),
         pente_nord = pente_zone("Nord"),
         pente_plateaux = pente_zone("Hauts-Plateaux"),
         pente_sud = pente_zone("Sud"))
cat(sprintf("%-15s %.10g\n", names(res), res), sep = "")
