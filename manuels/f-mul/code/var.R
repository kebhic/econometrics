# Modèles VAR, équations (1.1) à (1.13) : deux séries fabriquées, puis pétrole, monnaie et prix en Algérie par trimestre, et deux simulations, R de base

g0 <- 20270501; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(2 * ceiling(n / 2), u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
empiler <- function(Y, D, p, P) { n <- nrow(Y); Z <- D[(P + 1):n, , drop = FALSE]; for (i in seq_len(p)) Z <- cbind(Z, Y[(P + 1 - i):(n - i), , drop = FALSE]); unname(Z) }      # (1.7) : une ligne par date, à partir de P + 1
var_ <- function(Y, D, p, P = p) {                                   # moindres carrés, toutes les équations d'un coup (1.8)
  Z <- empiler(Y, D, p, P); y <- unname(Y[(P + 1):nrow(Y), , drop = FALSE]); I <- solve(crossprod(Z)); B <- I %*% crossprod(Z, y); U <- y - Z %*% B; T <- nrow(y); k <- ncol(y); d <- ncol(D); V <- crossprod(U) / (T - ncol(Z))
  list(B = B, U = U, S = crossprod(U) / T, V = V, se = sqrt(outer(diag(I), diag(V))), A = lapply(seq_len(p), function(i) t(B[d + k * (i - 1) + 1:k, , drop = FALSE])), T = T, k = k, p = p, Z = Z)
}
compagne <- function(A) { k <- nrow(A[[1]]); p <- length(A); F <- matrix(0, k * p, k * p); F[1:k, ] <- do.call(cbind, A); if (p > 1) F[(k + 1):(k * p), 1:(k * (p - 1))] <- diag(k * (p - 1)); F }      # (1.3)
rayon <- function(A) max(Mod(eigen(compagne(A), only.values = TRUE)$values))
reponses <- function(A, H) {                                         # (1.6)
  k <- nrow(A[[1]]); R <- list(diag(k)); for (h in 1:H) { M <- matrix(0, k, k); for (i in 1:min(h, length(A))) M <- M + A[[i]] %*% R[[h + 1 - i]]; R[[h + 1]] <- M }; R
}
criteres <- function(Y, D, P) t(sapply(0:P, function(p) { m <- var_(Y, D, p, P); q <- m$k * ncol(m$Z); l <- log(det(m$S)); c(l + 2 * q / m$T, l + log(m$T) * q / m$T) }))      # (1.10) : même échantillon pour tous les ordres
hosking <- function(m, H) { U <- m$U; T <- m$T; C0 <- solve(crossprod(U) / T); T^2 * sum(sapply(1:H, function(h) { C <- crossprod(U[(h + 1):T, ], U[1:(T - h), ]) / T; sum(diag(t(C) %*% C0 %*% C %*% C0)) / (T - h) })) }      # (1.11) : reste-t-il de la mémoire ?
prevoir <- function(m, Y, D, H) {                                    # (1.12) ; D contient les lignes futures
  for (h in 1:H) { z <- D[h, ]; for (i in seq_len(m$p)) z <- c(z, Y[nrow(Y) + 1 - i, ]); Y <- rbind(Y, drop(z %*% m$B)) }
  unname(Y[(nrow(Y) - H + 1):nrow(Y), , drop = FALSE])
}

A <- matrix(c(0.5, 0.1, 0.2, 0.4), 2); y <- c(1, 0); l <- sort(eigen(A)$values); G <- solve(diag(2) - A); sortir("main", c(valeur_1 = l[2], valeur_2 = l[1]))      # deux séries fabriquées
for (h in 1:3) { y <- drop(A %*% y); sortir(paste0("main_date", h), c(x = y[1], y = y[2])) }
sortir("main_total", c(xx = G[1, 1], xy = G[1, 2], yx = G[2, 1], yy = G[2, 2])); sortir("main", c(instable = rayon(list(matrix(c(0.9, 0.2, 0.2, 0.9), 2)))))

d <- read.csv("../donnees/algerie_petrole.csv"); q <- function(x) matrix(x, 3)
N <- 100 * log(cbind(colMeans(q(d$brent)), q(d$m2)[3, ], colMeans(q(d$ipc)))); Y <- diff(N); n <- nrow(Y); S <- t(sapply(1:(n + 8), function(t) (t %% 4 == 1:3) - 0.25)); D <- cbind(1, S); nom <- c("petrole", "monnaie", "prix")      # hausses trimestrielles en %, saisons centrées
for (j in 1:3) sortir(paste0("serie_", nom[j]), c(moyenne = mean(Y[, j]), ecart_type = sd(Y[, j])))
C <- criteres(Y, D[1:n, ], 4)
for (p in 0:4) sortir(paste0("ordre_", p), c(aic = C[p + 1, 1], bic = C[p + 1, 2]))
m <- var_(Y, D[1:n, ], 2); sortir("var", c(T = m$T, coefficients = length(m$B), rayon = rayon(m$A), hosking_8 = hosking(m, 8), hosking_4 = hosking(m, 4)))
for (i in 1:3) {
  for (r in 0:1) for (j in 1:3) sortir(paste("eq", nom[i], nom[j], r + 1, sep = "_"), c(b = m$B[4 + 3 * r + j, i], ecart = m$se[4 + 3 * r + j, i]))
  y <- Y[3:n, i]; sortir(paste0("eq_", nom[i]), c(r2 = 1 - sum(m$U[, i]^2) / sum((y - mean(y))^2), sigma = sqrt(m$V[i, i])))
}
c_ <- cov2cor(m$V); sortir("correlation", c(petrole_monnaie = c_[1, 2], petrole_prix = c_[1, 3], monnaie_prix = c_[2, 3]))
date <- 3:n; garde <- list(sans_crise = date < 27 | date > 30, avant_2014 = date < 50, depuis_2014 = date >= 50)      # le lien pétrole, monnaie tient-il si l'on retire la crise de 2008-2009, ou sur chaque moitié ?
for (v in names(garde)) { Z <- m$Z[garde[[v]], ]; y <- Y[3:n, 2][garde[[v]]]; I <- solve(crossprod(Z)); b <- drop(I %*% crossprod(Z, y)); u <- y - drop(Z %*% b); sortir(paste0("robuste_", v), c(n = length(u), b = b[5], ecart = sqrt(sum(u^2) / (length(u) - 10) * I[5, 5]))) }
R <- reponses(m$A, 40); K <- Reduce(`+`, R, accumulate = TRUE)
for (h in c(1, 2, 4, 8, 40)) sortir(paste0("surprise_", h), c(petrole = 10 * K[[h + 1]][1, 1], monnaie = 10 * K[[h + 1]][2, 1], prix = 10 * K[[h + 1]][3, 1]))      # 10 % de surprise sur le pétrole, effet cumulé
P <- prevoir(m, Y, D[-(1:n), ], 4); M <- 0
for (h in 1:4) { M <- M + R[[h]] %*% m$V %*% t(R[[h]]); sortir(paste0("prevision_", h), c(monnaie = P[h, 2], ecart_monnaie = sqrt(M[2, 2]), prix = P[h, 3], ecart_prix = sqrt(M[3, 3]))) }      # (1.13)

E <- list("1" = list(), "4" = list())                                # le VAR prévoit-il mieux ? on réestime à chaque date depuis 2014
for (t in 47:(n - 1)) {
  Yt <- Y[1:t, ]; Dt <- D[1:t, ]; Df <- D[(t + 1):(t + 4), ]; v <- prevoir(var_(Yt, Dt, 2), Yt, Df, 4); s <- sapply(1:3, function(j) prevoir(var_(Yt[, j, drop = FALSE], Dt, 2), Yt[, j, drop = FALSE], Df, 4)); c_ <- prevoir(var_(Yt, Dt, 0), Yt, Df, 4)
  for (h in c(1, 4)) if (t + h <= n) E[[as.character(h)]] <- c(E[[as.character(h)]], list((Y[t + h, ] - c(v[h, ], s[h, ], c_[h, ]))^2))
}
for (h in c("1", "4")) { e <- sqrt(rowMeans(do.call(cbind, E[[h]]))); sortir(paste0("dehors_", h), c(n = length(E[[h]]))); for (i in 1:3) sortir(paste("dehors", h, c("var", "seul", "moyenne")[i], sep = "_"), setNames(e[3 * i - 2:0], nom)) }

L <- t(chol(m$V)); b <- m$B                                          # si notre VAR(2) était vrai, le retrouverait-on ? 500 histoires fabriquées
for (T in c(91, 400)) {
  X <- cbind(1, t(sapply(0:(T + 49), function(t) (t %% 4 == 1:3) - 0.25))); F <- 0; ici <- 51:(T + 50)
  for (i in 1:500) {
    e <- matrix(normales(3 * (T + 50)), ncol = 3, byrow = TRUE) %*% t(L); W <- matrix(0, T + 50, 3); for (t in 3:(T + 50)) W[t, ] <- drop(c(X[t, ], W[t - 1, ], W[t - 2, ]) %*% b) + e[t, ]
    a <- apply(criteres(W[ici, ], X[ici, ], 4), 2, which.min) - 1; f <- var_(W[ici, ], X[ici, ], 2); F <- F + c(a[1] == 0:2, a[1] > 2, a[2] == 0:2, a[2] > 2, rayon(f$A), abs(f$B[5, 2] - b[5, 2]) < 1.96 * f$se[5, 2], abs(f$B[5, 2]) > 1.96 * f$se[5, 2], f$B[9, 2])
  }
  F <- F / 500; sortir(paste0("simulation_", T), c(aic_0 = 100 * F[1], aic_1 = 100 * F[2], aic_2 = 100 * F[3], aic_plus = 100 * F[4], bic_0 = 100 * F[5], bic_1 = 100 * F[6], bic_2 = 100 * F[7], bic_plus = 100 * F[8], rayon = F[9], couverture = 100 * F[10], detecte = 100 * F[11], monnaie_2 = F[12]))
}
