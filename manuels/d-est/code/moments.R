# Méthode des moments généralisés, équations (5.1) à (5.8) : deux enquêtes, loi gamma pour 48 wilayas, consommation américaine et simulation, R de base

g0 <- 20270415; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
proba <- function(x, q) pchisq(x, q, lower.tail = FALSE)             # loi du khi-deux
gmm <- function(f, t, W, etapes) {                                   # f(t) rend les conditions F, ligne par ligne, et leurs dérivées moyennes G
  R <- list()
  for (e in 1:etapes) {
    for (i in 1:300) { a <- f(t); G <- a$G; pas <- drop(solve(t(G) %*% W %*% G, t(G) %*% W %*% colMeans(a$F))); pas <- pas / max(1, 2 * max(abs(pas))); t <- t - pas; if (max(abs(pas)) < 1e-13) break }      # minimum de (5.3)
    a <- f(t); G <- a$G; n <- nrow(a$F); S <- crossprod(a$F) / n; C <- solve(t(G) %*% W %*% G) %*% t(G) %*% W; m <- colMeans(a$F); R[[e]] <- list(t = t, e = sqrt(diag(C %*% S %*% t(C)) / n), J = n * sum(m * solve(S, m))); W <- solve(S)      # (5.4), (5.6), puis W = 1/S (5.5)
  }
  R
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

a <- 10; b <- 13; s <- 1; r <- 2; w <- r^2 / (s^2 + r^2); J <- (a - b)^2 / (s^2 + r^2)      # deux enquêtes : 10 % (1) et 13 % (2)
sortir("main", c(poids = w, optimal = w * a + (1 - w) * b, ecart_optimal = sqrt(1 / (1 / s^2 + 1 / r^2)), egal = (a + b) / 2, ecart_egal = sqrt(s^2 + r^2) / 2, J = J, p_J = proba(J, 1)))

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population
gamma3 <- function(y) function(t) {                                  # trois conditions pour deux paramètres : moyenne, carré, logarithme
  k <- t[1]; m <- t[2]; list(F = cbind(y - m, y^2 - m^2 * (1 + 1 / k), log(y) - digamma(k) + log(k / m)), G = rbind(c(0, -1), c(m^2 / k^2, -2 * m * (1 + 1 / k)), c(-trigamma(k) + 1 / k, -1 / m)))
}
for (nom in c("gamma", "gamma_sans")) {                              # la seconde ligne retire Tipaza
  v <- if (nom == "gamma") y else y[y < max(y)]; q <- gmm(gamma3(v), c(4, mean(v)), diag(3), 30)[[30]]; sortir(nom, c(forme = q$t[1], ecart_forme = q$e[1], moyenne = q$t[2], ecart_moyenne = q$e[2], J = q$J, p_J = proba(q$J, 1)))
}

d <- read.csv("../donnees/euler.csv"); T <- nrow(d); co <- d$consommation / d$population; g <- co[-1] / co[-T]; R <- (1 + d$taux[-T] / 400) * d$prix[-T] / d$prix[-1]      # croissance de la consommation par tête ; rendement réel d'un bon du Trésor
euler <- function(g, R, Z) function(t) { h <- g^-t[2] * R; list(F = Z * (t[1] * h - 1), G = cbind(colMeans(Z * h), -t[1] * colMeans(Z * (log(g) * h)))) }      # (5.8)
sortir("euler", c(croissance = 100 * (mean(g) - 1), rendement = 100 * (mean(R) - 1))); x <- 100 * (g - 1); r <- 100 * (R - 1); N <- length(g); av <- function(v, k, L) v[(L + 1 - k):(N - k)]      # la valeur k trimestres plus tôt
for (nom in c("croissance", "taux", "deux", "retard2", "quatre")) {
  L <- if (nom %in% c("retard2", "quatre")) 2 else 1; Z <- cbind(1, switch(nom, croissance = av(x, 1, L), taux = av(r, 1, L), deux = cbind(av(x, 1, L), av(r, 1, L)), retard2 = cbind(av(x, 2, L), av(r, 2, L)), quatre = cbind(av(x, 1, L), av(r, 1, L), av(x, 2, L), av(r, 2, L)))); q <- gmm(euler(g[(L + 1):N], R[(L + 1):N], Z), c(1, 1), solve(crossprod(Z) / nrow(Z)), 30)
  for (k in if (ncol(Z) == 2) 30 else c(1, 2, 30)) { p <- if (k == 30) "" else paste0(k, "_"); u <- q[[k]]; v <- c(u$t[1], u$e[1], u$t[2], u$e[2]); names(v) <- paste0(p, c("beta", "ecart_beta", "gamma", "ecart_gamma")); if (ncol(Z) > 2) v <- c(v, setNames(c(u$J, proba(u$J, ncol(Z) - 2)), paste0(p, c("J", "p")))); sortir(paste0("euler_", nom), v) }
}

normales <- function(n) { v <- matrix(replicate(2 * n, u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ])) }
for (L in c(2, 10)) for (n in c(100, 500)) {                         # simulation : y = x + u, avec L instruments ; la variance de u dépend du premier
  F <- replicate(2000, {
    N <- matrix(normales(n * (L + 2) / 2), n); Z <- N[, 1:L]; e <- N[, L + 1]; u <- e * (0.5 + Z[, 1]^2) / 1.5; x <- sqrt(0.3 / L) * rowSums(Z) + 0.6 * e + 0.8 * N[, L + 2]; y <- x + u
    a <- drop(crossprod(Z, x)) / n; c0 <- drop(crossprod(Z, y)) / n; W <- solve(crossprod(Z) / n); v <- matrix(0, 2, 2)
    for (k in 1:2) { q <- drop(W %*% a); b <- sum(q * c0) / sum(q * a); Q <- crossprod(Z * (y - b * x)) / n; v[k, ] <- c(b, sqrt(sum(q * (Q %*% q)) / n) / sum(q * a)); W1 <- W; W <- solve(Q) }
    m <- c0 - a * v[2, 1]; J <- n * sum(m * (W1 %*% m)); c(v[1, 1], abs(v[1, 1] - 1) < 1.96 * v[1, 2], v[2, 1], abs(v[2, 1] - 1) < 1.96 * v[2, 2], J > qchisq(0.95, L - 1), (v[1, 1] - 1)^2, (v[2, 1] - 1)^2)
  })
  f <- rowMeans(F); sortir(paste0("sim_", L, "_", n), c(dmc = f[1], couverture_dmc = 100 * f[2], gmm = f[3], couverture_gmm = 100 * f[4], rejet_J = 100 * f[5], erreur_dmc = sqrt(f[6]), erreur_gmm = sqrt(f[7])))
}
