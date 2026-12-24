# Effet local moyen du traitement, équations (8.3) à (8.9) : troisième enfant et travail des mères, R de base
f <- read.csv("../donnees/familles.csv"); g1 <- f$garcon1; g2 <- f$garcon2; d <- f$troisieme; y <- f$semaines; n <- f$meres      # une ligne = n mères identiques
z <- as.numeric(g1 == g2); moy <- function(v, s = 1) sum(n * s * v) / sum(n * s)
dmc <- function(y, d, Z, W = NULL, s = 1) {                          # doubles moindres carrés pondérés par le nombre de mères, écart-type robuste
  p <- n * s; W <- cbind(rep(1, length(y)), W); q <- function(A, B) crossprod(A * p, B); r <- function(V) V - W %*% solve(q(W, W), q(W, V))
  y <- r(cbind(y)); d <- r(cbind(d)); Z <- r(as.matrix(Z)); a <- solve(q(Z, Z), q(Z, d)); h <- Z %*% a; b <- drop(q(h, y) / q(h, d)); u <- y - b * d
  list(b = b, se = sqrt(sum(p * (h * u)^2)) / drop(q(h, h)), a = drop(a)[[1]], S = sum(p) * drop(t(q(Z, u)) %*% solve(q(Z, Z), q(Z, u))) / drop(q(u, u)))
}
R <- list(); C <- 0.7 - 0.3; R$main <- c(itt = 7.8 - 6.2, conformes = C, effet = (7.8 - 6.2) / C, y1 = (6.6 - 3) / C, y0 = (3.2 - 1.2) / C, naif = 9.6 - 4.4)      # calcul à la main
A <- moy(d, 1 - z); N <- 1 - moy(d, z); C <- 1 - A - N
R$types <- c(toujours = A, jamais = N, conformes = C, part_d1 = C * moy(z) / moy(d), y_toujours = moy(y, d * (1 - z)), y_jamais = moy(y, (1 - d) * z),
             y1_conf = (moy(y * d, z) - moy(y * d, 1 - z)) / C, y0_conf = (moy(y * (1 - d), 1 - z) - moy(y * (1 - d), z)) / C)                      # (8.6), (8.7)
m <- dmc(y, d, d); R$mco <- c(b = m$b, se = m$se); r <- dmc(y, z, z); p <- dmc(d, z, z); R$reduite <- c(y = r$b, se_y = r$se, d = p$b, se_d = p$se, F = (p$b / p$se)^2)
e <- dmc(y, d, z); R$effet <- c(b = e$b, se = e$se); e <- dmc(y, d, z, cbind(g1, g2)); R$controles <- c(b = e$b, se = e$se)
G <- g1 * g2; F <- (1 - g1) * (1 - g2)                               # deux garçons, deux filles
e <- dmc(y, d, G, s = 1 - F); R$garcons <- c(b = e$b, se = e$se, conformes = e$a); e <- dmc(y, d, F, s = 1 - G); R$filles <- c(b = e$b, se = e$se, conformes = e$a)
e <- dmc(y, d, cbind(G, F)); R$deux <- c(b = e$b, se = e$se, S = e$S, poids = (e$b - R$filles[["b"]]) / (R$garcons[["b"]] - R$filles[["b"]]))
for (l in c(21, 26, 31)) {
  s <- as.numeric(f$age >= l & f$age <= l + 4); e <- dmc(y, d, z, s = s); R[[paste0("age", l)]] <- c(b = e$b, se = e$se, part = moy(s), part_conf = moy(s) * e$a / C)      # (8.8)
}
for (k in names(R)) cat(sprintf("%-18s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
