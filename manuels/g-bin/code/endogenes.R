# Endogénéité et réponses multivariées, équations (8.1) à (8.9) : fonction de contrôle, probit bivarié, probit bivarié récursif, simulations, R de base

legendre <- function(n) {                                            # points et poids de Gauss et Legendre sur (0, 1)
  t(sapply(1:n, function(i) { z <- cos(pi * (i - 0.25) / (n + 0.5)); for (k in 1:50) { a <- 1; b <- 0; for (j in 1:n) { q <- ((2 * j - 1) * z * a - (j - 1) * b) / j; b <- a; a <- q }; d <- n * (z * a - b) / (z * z - 1); z <- z - a / d }; c((1 - z) / 2, 1 / ((1 - z * z) * d * d)) }))
}
G <- legendre(24)
phi2 <- function(a, b, r) exp(-(a^2 + b^2 - 2 * r * a * b) / (2 * (1 - r^2))) / (2 * pi * sqrt(1 - r^2))
PHI2 <- function(a, b, r) {                                          # probabilité (8.5) : loi normale à deux dimensions, intégrale de la proposition 2
  t <- asin(r); s <- pnorm(a) * pnorm(b); for (i in 1:24) s <- s + G[i, 2] * t / (2 * pi) * exp(-(a^2 + b^2 - 2 * a * b * sin(G[i, 1] * t)) / (2 * cos(G[i, 1] * t)^2)); s
}
sommet <- function(fonction, t, h = 1e-4) {                          # maximum par la méthode de Newton ; dérivée seconde par différences du score
  k <- length(t); courbure <- function(t) sapply(1:k, function(j) { e <- replace(rep(0, k), j, h); (fonction(t + e)$g - fonction(t - e)$g) / (2 * h) }); o <- fonction(t)
  for (i in 1:100) {
    H <- courbure(t); pas <- drop(solve(H + t(H), -2 * o$g)); a <- 1; if (sum(pas * o$g) < 0) pas <- o$g / max(abs(o$g)) / 5                             # le sommet n'est pas dans cette direction : on suit la pente
    repeat { u <- t + a * pas; m <- fonction(u); if (m$l >= o$l - 1e-9 * (1 + abs(o$l) * 1e-4) || a < 1e-8) break; a <- a / 2 }
    t <- u; o <- m; if (max(abs(a * pas)) < 1e-9) break
  }
  H <- courbure(t); list(t = t, V = solve(-(H + t(H)) / 2), l = o$l)
}
probit <- function(y, X, p = 1) {                                    # p : nombre de personnes par ligne
  s <- 2 * y - 1; sommet(function(t) { v <- s * drop(X %*% t); F <- pmax(pnorm(v), 1e-300); list(l = sum(p * log(F)), g = drop(crossprod(X, p * s * dnorm(v) / F))) }, rep(0, ncol(X)))
}
deux <- function(y, d, X, Z, p = 1, r0 = 0) {                        # probit bivarié (8.5) ; X contient d si le modèle est récursif (8.7) ; dernier paramètre : corrélation
  k <- ncol(X); n <- k + ncol(Z) + 1; s <- 2 * y - 1; q <- 2 * d - 1
  sommet(function(t) {
    r <- t[n]; if (abs(r) > 0.995) return(list(l = -Inf, g = rep(0, n)))
    a <- s * drop(X %*% t[1:k]); b <- q * drop(Z %*% t[(k + 1):(n - 1)]); c <- s * q * r; P <- pmax(PHI2(a, b, c), 1e-300); e <- sqrt(1 - r^2)
    list(l = sum(p * log(P)), g = c(crossprod(X, p * s * dnorm(a) * pnorm((b - c * a) / e) / P), crossprod(Z, p * q * dnorm(b) * pnorm((a - c * b) / e) / P), sum(p * s * q * phi2(a, b, c) / P)))
  }, c(probit(y, X, p)$t, probit(d, Z, p)$t, r0))
}
mc <- function(y, X, Z, p = rep(1, length(y))) {                     # doubles moindres carrés, écarts-types robustes ; Z = X : moindres carrés
  W <- Z %*% solve(crossprod(Z, p * Z), crossprod(Z, p * X)); A <- solve(crossprod(W, p * W)); b <- drop(A %*% crossprod(W, p * y)); e <- y - drop(X %*% b); list(b = unname(b), s = unname(sqrt(diag(A %*% crossprod(W, p * e^2 * W) %*% A))))
}
moyenne <- function(v, p) sum(v * p) / sum(p)
effet <- function(t, V, X, j, p = rep(1, nrow(X))) {                 # effet moyen (8.8) de la colonne j, de 0 à 1, en points, et son écart-type
  X1 <- X0 <- X; X1[, j] <- 1; X0[, j] <- 0; k <- ncol(X); a <- drop(X1 %*% t[1:k]); b <- drop(X0 %*% t[1:k]); h <- replace(rep(0, length(t)), 1:k, sapply(1:k, function(i) moyenne(dnorm(a) * X1[, i] - dnorm(b) * X0[, i], p))); c(100 * moyenne(pnorm(a) - pnorm(b), p), 100 * sqrt(sum(h * (V %*% h))))
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]])); ec <- function(m, i) unname(sqrt(m$V[i, i]))

sortir("main", c(demi = PHI2(0, 0, 0.5), moins = PHI2(0, 0, -0.5), fort = PHI2(0, 0, 0.9), exact = 0.25 + asin(0.5) / (2 * pi), si_oui = 2 * PHI2(0, 0, 0.5), echelle = 1 / sqrt(1 - 0.6^2)))
d <- read.csv("../donnees/couples.csv"); W <- cbind(1, d$jeunes_enfants, d$grands_enfants, d$age, d$etudes, d$experience, d$experience^2 / 100)                                                 # 753 couples : le revenu du reste du ménage est-il une cause choisie ?
y <- d$activite; r <- d$revenu; Z <- cbind(W, d$etudes_mari); g <- mc(r, Z, Z); v <- r - drop(Z %*% g$b); X <- cbind(W, r); m <- probit(y, X); C <- cbind(X, v); o <- probit(y, C); sv <- sqrt(mean(v^2)); k <- o$t[9] * sv; b2 <- mc(y, X, Z); b1 <- mc(y, X, X)
sortir("mari", c(premiere = g$b[8], ecart_premiere = g$s[8], F = (g$b[8] / g$s[8])^2))
sortir("revenu", c(probit = m$t[8], ecart = ec(m, 8), controle = o$t[8], ecart_controle = ec(o, 8), residu = o$t[9], ecart_residu = ec(o, 9), z = o$t[9] / ec(o, 9), rho = k / sqrt(1 + k^2), echelle = o$t[8] / sqrt(1 + k^2),
  points = 100 * mean(dnorm(X %*% m$t)) * m$t[8], points_controle = 100 * mean(dnorm(C %*% o$t)) * o$t[8], droite = 100 * b1$b[8], ecart_droite = 100 * b1$s[8], dmc = 100 * b2$b[8], ecart_dmc = 100 * b2$s[8]))

d <- read.csv("../donnees/visites.csv"); y <- 1 * (d$visites > 0); q <- d$assurance; noms <- c("constante", "sante_mauvaise", "sante_excellente", "maladies", "homme", "etudes"); X <- cbind(1, as.matrix(d[noms[-1]]))                      # deux réponses : une visite au moins, une assurance ; 4 406 personnes
la <- probit(y, X)$l + probit(q, X)$l; m <- deux(y, q, X, X); e <- sqrt(diag(m$V)); sortir("visite", setNames(m$t[1:6], noms)); sortir("ecart_visite", setNames(e[1:6], noms)); sortir("assurance", setNames(m$t[7:12], noms)); sortir("ecart_assurance", setNames(e[7:12], noms))
a <- drop(X %*% m$t[1:6]); b <- drop(X %*% m$t[7:12]); P <- PHI2(a, b, m$t[13]); A <- pnorm(a); B <- pnorm(b)
sortir("ensemble", c(rho = m$t[13], ecart = e[13], vrais = m$l, vrais_separes = la, LR = 2 * (m$l - la), les_deux = 100 * mean(y * q), prevu = 100 * mean(P), independant = 100 * mean(A * B), visite_si_assure = 100 * mean(P) / mean(B), visite_sinon = 100 * mean(A - P) / (1 - mean(B))))
Xq <- cbind(X, q); a <- probit(y, Xq); m <- deux(y, q, Xq, X, 1, 0.3); sortir("sans_instrument", setNames(c(effet(a$t, a$V, Xq, 7), effet(m$t, m$V, Xq, 7), m$t[14], ec(m, 14)), c("probit", "ecart_probit", "bivarie", "ecart_bivarie", "rho", "ecart_rho")))

d <- read.csv("../donnees/meres.csv"); p <- d$meres; y <- d$travail; q <- d$troisieme; z <- 1 * (d$garcon1 == d$garcon2); a <- (d$age - 30) / 10; W <- cbind(1, a, a^2, d$garcon1, d$garcon2); X <- cbind(W, q); Z <- cbind(W, z)                      # 254 654 mères : un troisième enfant et le travail
w <- 100 * c(moyenne(y, p), moyenne(q, p), moyenne(y, p * (1 - q)), moyenne(y, p * q), moyenne(y, p * z), moyenne(y, p * (1 - z)), moyenne(q, p * z), moyenne(q, p * (1 - z)))
sortir("meres", setNames(c(w, 100 * (w[5] - w[6]) / (w[7] - w[8])), c("travail", "troisieme", "travail_deux", "travail_trois", "travail_meme", "travail_mixte", "troisieme_meme", "troisieme_mixte", "wald")))
b1 <- mc(y, X, X, p); b2 <- mc(y, X, Z, p); a <- probit(y, X, p); la <- a$l + probit(q, Z, p)$l; m <- deux(y, q, X, Z, p); s <- deux(y, q, X, W, p, 0.1)
met <- function(M, v) { M[, 6] <- v; M }; X1 <- met(X, 1) %*% m$t[1:6]; X0 <- met(X, 0) %*% m$t[1:6]; Z1 <- met(Z, 1) %*% m$t[7:12]; Z0 <- met(Z, 0) %*% m$t[7:12]; c1 <- Z %*% m$t[7:12]; r <- m$t[13]
sortir("enfant", setNames(c(100 * b1$b[6], 100 * b1$s[6], 100 * b2$b[6], 100 * b2$s[6], effet(a$t, a$V, X, 6, p), effet(m$t, m$V, X, 6, p), m$t[6], r, ec(m, 13), 2 * (m$l - la), m$t[12], ec(m, 12),
  100 * moyenne(PHI2(X1, Z1, r) - PHI2(X1, Z0, r) - PHI2(X0, Z1, r) + PHI2(X0, Z0, r), p) / moyenne(pnorm(Z1) - pnorm(Z0), p), 100 * moyenne(PHI2(X1, c1, r) - PHI2(X0, c1, r), p) / moyenne(pnorm(c1), p), effet(s$t, s$V, X, 6, p), s$t[12], ec(s, 12)),
  c("droite", "ecart_droite", "dmc", "ecart_dmc", "probit", "ecart_probit", "bivarie", "ecart_bivarie", "coefficient", "rho", "ecart_rho", "LR", "instrument", "ecart_instrument", "conformes", "traites", "sans", "ecart_sans", "rho_sans", "ecart_rho_sans")))

g0 <- 20270308; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
for (cas in c("normale", "tordue")) {                                # 100 fois 1 000 personnes ; effet choisi, corrélation 0,5 ; erreurs normales, puis de forme tordue
  F <- rowMeans(sapply(1:100, function(i) {
    N <- matrix(replicate(4000, normale()), 1000, 4, byrow = TRUE); c <- if (cas == "normale") N[, 1] else (N[, 1]^2 - 1) / sqrt(2); u <- sqrt(0.5) * (c + N[, 2]); v <- sqrt(0.5) * (c + N[, 3]); z <- rep(0:1, 500); x <- N[, 4]
    q <- 1 * (-0.5 + z + 0.5 * x + v > 0); m1 <- 1 * (-0.5 + 0.5 * x + u > 0); m0 <- 1 * (0.5 * x + u > 0); y <- ifelse(q == 1, m1, m0); i <- -0.5 + 0.5 * x + v <= 0 & 0.5 + 0.5 * x + v > 0; X <- cbind(1, x, q); Z <- cbind(1, x, z); W <- cbind(1, x)
    t <- deux(y, q, X, Z)$t; w <- deux(y, q, X, W)$t; e <- sapply(list(probit(y, X)$t, t, w), function(k) effet(k, diag(length(k)), X, 3)[1]); c(100 * mean(m1 - m0), 100 * mean((m1 - m0)[i]), e[1], 100 * mc(y, X, Z)$b[3], e[2], e[3], e[2]^2, e[3]^2, t[7], w[6], e[3] > 0)
  }))
  sortir(paste0("sim_", cas), setNames(c(F[1:6], sqrt(F[7] - F[5]^2), sqrt(F[8] - F[6]^2), F[9:11]), c("vrai", "conformes", "probit", "dmc", "bivarie", "sans", "dispersion", "dispersion_sans", "rho", "rho_sans", "sans_positif")))
}
