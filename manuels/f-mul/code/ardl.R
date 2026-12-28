# Modèles ARDL et test des bornes, équations (7.1) à (7.10) : huit dates à la main, demande de monnaie au Danemark, monnaie, pétrole et prix en Algérie, et trois simulations, R de base

g0 <- 20270507; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(vapply(seq_len(2 * ceiling(n / 2)), function(i) u01(), 0), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
fixes <- function(n, s) cbind(rep(1, n), if (s > 1) sapply(1:(s - 1), function(j) ((1:n - 1) %% s == j - 1) - 1 / s))      # constante et saison
colonnes <- function(Y, p, q, s, m) {                                # (7.2) : niveaux d'hier, variations passées de y, variations de x à partir d'aujourd'hui
  d <- diff(Y); t <- (m + 1):nrow(d); X <- Y[t, ]; for (i in seq_len(p - 1)) X <- cbind(X, d[t - i, 1]); for (j in seq_along(q)) for (i in seq_len(q[j])) X <- cbind(X, d[t - i + 1, j + 1])
  list(X = unname(cbind(X, fixes(length(t), s))), y = unname(d[t, 1]))
}
carres <- function(X, y) { I <- solve(crossprod(X)); b <- drop(I %*% crossprod(X, y)); list(b = b, e = drop(y - X %*% b), I = I) }
recul <- function(p, q) max(p - 1, q - 1, 0)                         # nombre de dates perdues au début
bornes <- function(X, y, k) {                                        # (7.5), (7.6), (7.8) : F, t, relation de long terme et ses écarts-types
  r <- carres(X, y); b <- unname(r$b); V <- sum(r$e^2) / (nrow(X) - ncol(X)) * r$I; h <- 1:(k + 1); o <- c(T = nrow(X), F = sum(b[h] * solve(V[h, h], b[h])) / (k + 1), t = b[1] / sqrt(V[1, 1]), rho = b[1])
  for (j in 1:k) { g <- -b[j + 1] / b[1]; o[paste0(c("b", "e"), j)] <- c(g, sqrt(V[j + 1, j + 1] + 2 * g * V[1, j + 1] + g^2 * V[1, 1]) / abs(b[1])) }
  o
}
ardl <- function(Y, p, q, s) { x <- colonnes(Y, p, q, s, recul(p, q)); bornes(x$X, x$y, ncol(Y) - 1) }
memoire <- function(X, y, h = 4) { e <- carres(X, y)$e; n <- length(e); u <- carres(cbind(X, sapply(1:h, function(i) c(rep(0, i), e[1:(n - i)]))), e)$e; n * (1 - sum(u^2) / sum(e^2)) }      # (7.10) : les erreurs ont-elles de la mémoire ? seuil à 5 % : 9,49
choisir <- function(Y, s, critere, M = 4) {                          # p de 1 à M, chaque q de 0 à M, sur les mêmes dates
  k <- ncol(Y) - 1; G <- as.matrix(expand.grid(c(rep(list(0:M), k), list(1:M))))[, (k + 1):1]
  note <- apply(G, 1, function(c) { x <- colonnes(Y, c[1], c[-1], s, M - 1); n <- length(x$y); n * log(sum(carres(x$X, x$y)$e^2) / n) + (if (critere == "aic") 2 else log(n)) * ncol(x$X) }); unname(G[which.min(note), ])
}
BORNES <- list(c(4.94, 5.73, -2.86, -3.22), c(3.79, 4.85, -2.86, -3.53), c(3.23, 4.35, -2.86, -3.78))                    # seuils à 5 % de Pesaran, Shin et Smith, constante libre : F, puis t
verdict <- function(v, bas, haut) if (abs(v) > abs(haut)) 1 else if (abs(v) < abs(bas)) 0 else 0.5                      # (7.7) : 1 lien, 0 pas de lien, 0,5 on ne sait pas
rejouer <- function(Y, p, q, s, r, N) {                              # histoires fabriquées sans lien entre les niveaux, avec les mêmes surprises
  d <- unname(diff(Y)); n <- nrow(d); h <- ncol(d); m <- max(recul(p, q), 1); x <- colonnes(Y, p, q, s, m); Z <- x$X[, -(1:h), drop = FALSE]; y0 <- carres(Z, x$y); g <- y0$b; f <- fixes(n - m, s); t <- (m + 1):n
  W <- cbind(do.call(cbind, lapply(1:m, function(i) d[t - i, ])), f); G <- solve(crossprod(W), crossprod(W, d[t, -1])); E <- cbind(y0$e, d[t, -1] - W %*% G); T <- n - m; a <- ncol(Z) - s; fy <- drop(f %*% g[a + 1:s]); fx <- f %*% G[h * m + 1:s, ]; A <- t(G[1:(h * m), ])
  L <- replicate(N, {
    u <- E[vapply(1:T, function(i) floor(u01() * T) + 1, 0), ]; D <- rbind(d[1:m, ], matrix(0, T, h))
    for (t in (m + 1):n) {
      D[t, -1] <- fx[t - m, ] + u[t - m, -1] + A %*% as.vector(t(D[t - 1:m, , drop = FALSE])); w <- D[t - seq_len(p - 1), 1]; for (j in seq_along(q)) w <- c(w, D[t + 1 - seq_len(q[j]), j + 1])
      D[t, 1] <- fy[t - m] + u[t - m, 1] + sum(g[seq_along(w)] * w)
    }
    ardl(sweep(rbind(0, apply(D, 2, cumsum)), 2, Y[1, ], "+"), p, q, s)[c("F", "t")]
  }); c(rejeu_F = (1 + sum(L[1, ] >= r["F"])) / (N + 1), rejeu_t = (1 + sum(L[2, ] <= r["t"])) / (N + 1))
}
ecrire <- function(nom, Y, p, q, s, N = 0) {
  r <- ardl(Y, p, q, s); B <- BORNES[[ncol(Y) - 1]]; r["p"] <- p; r[paste0("q", seq_along(q))] <- q; r[c("verdict_F", "verdict_t", "demi_vie")] <- c(verdict(r["F"], B[1], B[2]), verdict(r["t"], B[3], B[4]), log(0.5) / log(1 + r["rho"])); x <- colonnes(Y, p, q, s, recul(p, q)); r["memoire"] <- memoire(x$X, x$y); if (N) r <- c(r, rejouer(Y, p, q, s, r, N)); sortir(nom, r)
}
chemin <- function(Y, p, q, s, j, H) {                               # (7.9) : x_j monte de 1 pour toujours ; où est y, h dates plus tard ?
  x <- colonnes(Y, p, q, s, recul(p, q)); b <- carres(x$X, x$y)$b; h <- ncol(Y); w <- b[h + p - 1 + sum(q[seq_len(j - 1)]) + seq_len(q[j])]; y <- 0; d <- numeric(0)
  for (t in 0:H) { v <- b[1] * y[t + 1] + (if (t) b[j + 1] else 0) + (if (t < length(w)) w[t + 1] else 0); for (i in seq_len(min(p - 1, t))) v <- v + b[h + i] * d[t + 1 - i]; d <- c(d, v); y <- c(y, y[t + 1] + v) }
  y[-1]
}

a <- c(1, 1, 1, 1, -1, -1, -1, -1); x <- c(1, 1, -1, -1, 1, 1, -1, -1); sortir("main", bornes(cbind(a, x, 1), c(1, 0, -1, -2, 2, 1, 0, -1), 1))      # huit dates, à la main

d <- read.csv("../donnees/danemark.csv"); Y <- as.matrix(d[, c("monnaie", "revenu", "obligations", "depots")])      # Danemark, 1974 à 1987
for (c_ in c("bic", "aic")) { o <- choisir(Y, 4, c_, 3); ecrire(paste0("danemark_", c_), Y, o[1], o[-1], 4, 499) }
R <- Y[, c(2, 1, 3, 4)]; o <- choisir(R, 4, "bic", 3); ecrire("danemark_revenu", R, o[1], o[-1], 4)

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); Y <- log(cbind(q3(d$m2)[3, ], colMeans(q3(d$brent)), colMeans(q3(d$ipc))))      # Algérie, par trimestre
for (c_ in c("bic", "aic")) { o <- choisir(Y, 4, c_); ecrire(paste0("algerie_", c_), Y, o[1], o[-1], 4, 499) }
for (j in 1:4) ecrire(paste0("algerie_", j), Y, j, c(j, j), 4)
o <- choisir(Y, 4, "bic"); m <- chemin(Y, o[1], o[-1], 4, 1, 400); h <- c(0, 1, 4, 8, 20, 40); sortir("chemin", setNames(10 * m[h + 1], paste0("h", h)))
for (z in list(list("prix", c(3, 1, 2)), list("petrole", c(2, 1, 3)))) { o <- choisir(Y[, z[[2]]], 4, "bic"); ecrire(paste0("algerie_", z[[1]]), Y[, z[[2]]], o[1], o[-1], 4) }

for (k in 1:3) for (nom in c("bas", "haut")) {                       # les bornes, retrouvées avec des séries sans aucun lien
  L <- replicate(2000, { w <- matrix(normales(200 * (k + 1)), ncol = k + 1, byrow = TRUE); w[, 1] <- cumsum(w[, 1]); if (nom == "haut") for (j in 1:k + 1) w[, j] <- cumsum(w[, j]); ardl(w, 1, rep(0, k), 1)[c("F", "t")] }); sortir(paste("bornes", k, nom, sep = "_"), c(F = sort(L[1, ])[1900], t = sort(L[2, ])[100]))
}
for (n in c(92, 400)) for (lien in 0:1) for (phi in c(0.5, 0.9, 1)) {      # sait-on répondre sans savoir si x est stationnaire ?
  C <- rowSums(replicate(1000, {
    w <- matrix(normales(2 * n), ncol = 2, byrow = TRUE); for (t in 2:n) { w[t, 2] <- w[t, 2] + phi * w[t - 1, 2]; w[t, 1] <- w[t, 1] + w[t - 1, 1] - 0.2 * lien * (w[t - 1, 1] - w[t - 1, 2]) }
    r <- ardl(w, 1, 1, 1); f <- verdict(r["F"], 4.94, 5.73); g <- verdict(r["t"], -2.86, -3.22); c(lien = f == 1, doute = f == 0.5, non = f == 0, les_deux = f == 1 && g == 1)
  })) / 10; sortir(paste("monde", n, lien, phi, sep = "_"), C)
}
