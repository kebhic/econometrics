# Quasi-vraisemblance et mauvaise spécification, équations (4.1) à (4.9) : quatre comptages, 48 wilayas, revenu de 9 275 ménages et simulation, R de base

g0 <- 20270414; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
V <- list(normale = function(m) 1 + 0 * m, poisson = function(m) m, exponentielle = function(m) m^2)      # la variance que chaque loi suppose
mco <- function(y, X) drop(solve(crossprod(X), crossprod(X, y)))
estimer <- function(y, X, loi) {                                     # moyenne exp(x'b) ; pas de Newton sur le score (4.4), limités à 0,5
  v <- V[[loi]]; b <- mco(log(pmax(y, 1e-9)), X)
  for (i in 1:200) { m <- exp(drop(X %*% b)); w <- m / v(m); pas <- drop(solve(crossprod(X, X * (w * m)), crossprod(X, w * (y - m)))); pas <- pas / max(1, 2 * max(abs(pas))); b <- b + pas; if (max(abs(pas)) < 1e-13) break }
  m <- exp(drop(X %*% b)); w <- m / v(m); I <- solve(crossprod(X, X * (w * m))); f <- mean((y - m)^2 / v(m)); s <- X * (w * (y - m)); e <- function(M) unname(sqrt(diag(M)))
  list(b = unname(b), loi = e(I * (if (loi == "normale") f else 1)), quasi = e(I * f), sandwich = e(I %*% crossprod(s) %*% I), f = f, m = m)      # écarts-types : loi, dispersion (4.5), sandwich (4.2)
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-38s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(0, 1, 2, 9); n <- 4; m <- mean(y); A <- 1 / m; B <- mean((y / m - 1)^2); LR <- 2 * (sum(y) * log(m) - n * (m - 1)); s2 <- B / A^2 / n      # quatre comptages, loi de Poisson ; H0 : moyenne 1
sortir("main", c(moyenne = m, courbure = A, bruit = B, ecart_poisson = sqrt(1 / A / n), ecart_sandwich = sqrt(s2), wald_poisson = (m - 1)^2 * A * n, wald_sandwich = (m - 1)^2 / s2, rapport = LR, rapport_corrige = LR * A / B))      # (4.6), (4.7)
sortir("fausse", c(moyenne_lognormale = exp(digamma(1) + trigamma(1) / 2)))      # vraie loi : exponentielle de moyenne 1 ; loi estimée : lognormale

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population; n <- length(y); m <- mean(y); r <- mean(y^2) / m^2; T <- n * (r - 2)^2 / 4      # loi exponentielle pour 48 wilayas
sortir("wilayas", c(moyenne = m, ecart_loi = m / sqrt(n), ecart_sandwich = sqrt(mean((y - m)^2) / n), plus_de_1 = 100 * mean(y > 1), loi_plus_de_1 = 100 * exp(-1 / m), moins_de_03 = 100 * mean(y < 0.3), loi_moins_de_03 = 100 * (1 - exp(-0.3 / m)), rapport_carres = r, test = T, p_test = pchisq(T, 1, lower.tail = FALSE)))      # (4.8), (4.9)

d <- read.csv("../donnees/epargne.csv"); y <- d$revenu; a <- (d$age - 40) / 10; X <- cbind(1, a, a^2, d$marie, d$taille, d$eligible)      # revenu, en milliers de dollars
for (loi in names(V)) { r <- estimer(y, X, loi); sortir(paste0("revenu_", loi), c(dispersion = r$f)); for (j in 4:6) sortir(paste0("revenu_", loi), setNames(c(r$b[j], r$loi[j], r$quasi[j], r$sandwich[j]), paste0(c("couple", "taille", "plan")[j - 3], c("", "_loi", "_quasi", "_sandwich")))) }
r <- estimer(1000 * y, X, "poisson"); sortir("dollars", c(couple = r$b[4], couple_loi = r$loi[4], couple_sandwich = r$sandwich[4])); b <- unname(mco(log(y), X)); sortir("logarithme", c(couple = b[4], taille = b[5], plan = b[6]))      # la même chose en dollars ; puis les moindres carrés du logarithme

ln_poisson <- function(y, m) sum(y * log(m) - m)
S <- 2000                                                            # simulation : moyenne exp(0,5 + x + 0 z), jamais une vraie loi de Poisson
for (monde in 1:2) for (n in c(100, 400)) {
  F <- replicate(S, {
    U <- matrix(replicate(4 * n, u01()), n, 4, byrow = TRUE); x <- U[, 1]; X <- cbind(1, x, U[, 2])
    e <- if (monde == 1) -(log(U[, 3]) + log(U[, 4])) / 2 else exp(sqrt(x) * sqrt(-2 * log(U[, 3])) * cos(2 * pi * U[, 4]) - x / 2); y <- exp(0.5 + x) * e; L <- NULL
    for (loi in names(V)) { r <- estimer(y, X, loi); L <- c(L, r$b[2], abs(r$b[2] - 1) < 1.96 * r$loi[2], abs(r$b[2] - 1) < 1.96 * r$sandwich[2]) }
    r <- estimer(y, X, "poisson"); LR <- 2 * (ln_poisson(y, r$m) - ln_poisson(y, estimer(y, X[, 1:2], "poisson")$m)); c(L, mco(log(y), X)[[2]], LR > 1.96^2, LR * (r$loi[3] / r$sandwich[3])^2 > 1.96^2, abs(r$b[3]) > 1.96 * r$sandwich[3])
  })
  f <- rowMeans(F); nom <- paste0("monde", monde, "_", n)
  for (j in 0:2) sortir(nom, setNames(c(f[3 * j + 1], 100 * f[3 * j + 2:3]), paste0(names(V)[j + 1], c("", "_loi", "_sandwich"))))
  sortir(nom, c(logarithme = f[[10]], rapport = 100 * f[[11]], rapport_corrige = 100 * f[[12]], wald_sandwich = 100 * f[[13]]))
}
