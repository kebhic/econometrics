# Méthode de Johansen et modèles VECM, équations (6.1) à (6.11) : huit dates à la main, Brent et WTI, demande de monnaie au Danemark, puis pétrole, monnaie et prix en Algérie, et trois simulations, R de base

g0 <- 20270506; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(vapply(seq_len(2 * ceiling(n / 2)), function(i) u01(), 0), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
reste <- function(W, Z) W - Z %*% solve(crossprod(Z), crossprod(Z, W))
saison <- function(n, s) if (s > 1) sapply(1:(s - 1), function(j) ((1:n) %% s == j) - 1 / s) else matrix(0, n, 0)
nettoyer <- function(Y, p, cas, s = 1) {                             # (6.5) : on retire les variations passées et la saison ; cas 2 : constante dans la corde ; cas 3 : constante libre
  d <- unname(diff(Y)); n <- nrow(d); t <- (p + 1):n; R1 <- unname(Y[t, , drop = FALSE]); Z <- saison(n - p, s)
  for (i in rev(seq_len(p))) Z <- cbind(d[t - i, , drop = FALSE], Z)
  if (cas == 2) R1 <- cbind(R1, 1) else Z <- cbind(Z, 1)
  if (ncol(Z)) list(R0 = reste(d[t, , drop = FALSE], Z), R1 = reste(R1, Z), Z = Z) else list(R0 = d[t, , drop = FALSE], R1 = R1, Z = Z)
}
propres <- function(R0, R1) {                                        # (6.6) et (6.7) : valeurs propres et cordes, de la plus nette à la moins nette
  q <- qr(R1, tol = 0); A <- crossprod(qr.Q(q), R0); M <- A %*% solve(crossprod(R0), t(A)); e <- eigen((M + t(M)) / 2, symmetric = TRUE); k <- seq_len(min(ncol(R0), ncol(R1))); list(l = e$values[k], B = backsolve(qr.R(q), e$vectors)[, k, drop = FALSE])
}
trace_ <- function(l, n) -n * rev(cumsum(rev(log(1 - l))))           # (6.9)
plus <- function(l, n) -n * log(1 - l)                               # (6.10)
SEUIL <- list(NULL, c(9.1645, 20.2618, 35.1928, 54.0790), c(3.8415, 15.4943, 29.7961, 47.8545))      # seuils à 5 % de la trace, pour 1, 2, 3, 4 promenades restantes
rang <- function(l, n, cas) { k <- length(l); r <- which(trace_(l, n) < SEUIL[[cas]][k:1]); if (length(r)) r[1] - 1 else k }      # premier r que la trace ne rejette pas
corriger <- function(R0, R1, b, m) {                                 # (6.8) : réactions et statistiques t, pour une corde b ; m : nombre de coefficients par équation
  z <- drop(R1 %*% b); a <- drop(crossprod(R0, z)) / sum(z^2); E <- R0 - outer(z, a); list(a = a, t = a / sqrt(colSums(E^2) / (length(z) - m) / sum(z^2)))
}
restreint <- function(R0, R1, H, l) nrow(R0) * log((1 - propres(R0, R1 %*% H)$l[1]) / (1 - l[1]))                          # (6.11) : la corde a-t-elle la forme demandée ?
ecrire <- function(nom, Y, p, cas, s, N = 0) {                       # une étude complète ; la corde est écrite avec 1 pour la première série
  R <- nettoyer(Y, p, cas, s); e <- propres(R$R0, R$R1); l <- e$l; n <- nrow(R$R0); k <- ncol(Y); b <- e$B[, 1] / e$B[1, 1]; a <- corriger(R$R0, R$R1, b, ncol(R$Z) + 1); r <- c(T = n)
  for (i in 1:k) r[paste0(c("valeur", "trace", "max", "seuil"), c(i, i - 1, i - 1, i - 1))] <- c(l[i], trace_(l, n)[i], plus(l, n)[i], SEUIL[[cas]][k - i + 1])
  r["rang"] <- rang(l, n, cas); r[paste0("b", seq_along(b))] <- b; r[paste0("a", 1:k)] <- a$a; r[paste0("t", 1:k)] <- a$t; r["reste"] <- 1 + sum(a$a * b[1:k])
  if (N) r[c("rejeu", "rejeu_seuil")] <- rejouer(Y, p, cas, s, r["trace0"], N)
  sortir(nom, r); invisible(list(R0 = R$R0, R1 = R$R1, l = l))
}
rejouer <- function(Y, p, cas, s, t0, N) {                           # histoires fabriquées sans aucune corde, avec les mêmes surprises
  d <- unname(diff(Y)); Z <- nettoyer(Y, p, cas, s)$Z; k <- ncol(Y); D0 <- d[(p + 1):nrow(d), ]; G <- solve(crossprod(Z), crossprod(Z, D0)); E <- D0 - Z %*% G; E <- sweep(E, 2, colMeans(E)); f <- seq_len(ncol(Z)) > k * p; Fx <- Z[, f, drop = FALSE] %*% G[f, , drop = FALSE]; n <- nrow(E)
  L <- sort(replicate(N, {
    D <- rbind(d[seq_len(p), , drop = FALSE], Fx + E[vapply(1:n, function(i) floor(u01() * n) + 1, 0), ])
    if (p) for (t in (p + 1):(n + p)) for (i in 1:p) D[t, ] <- D[t, ] + D[t - i, ] %*% G[(i - 1) * k + 1:k, ]
    R <- nettoyer(sweep(rbind(0, apply(D, 2, cumsum)), 2, Y[1, ], "+"), p, cas, s); trace_(propres(R$R0, R$R1)$l, n)[1]
  })); c((1 + sum(L >= t0)) / (N + 1), L[ceiling(0.95 * N)])
}

R1 <- cbind(c(1, 1, 1, 1, -1, -1, -1, -1), c(1, 1, -1, -1, 1, 1, -1, -1)); R0 <- cbind(c(1, -1, -1, -3, 3, 1, 1, -1), c(3, -1, -2, 2, 2, -2, -3, 1))      # huit dates, à la main
e <- propres(R0, R1); l <- e$l; b <- e$B[, 1] / e$B[1, 1]; a <- corriger(R0, R1, b, 1); sortir("main", c(valeur1 = l[1], valeur2 = l[2], b2 = b[2], a1 = a$a[1], a2 = round(a$a[2], 9) + 0, trace0 = trace_(l, 8)[1], trace1 = trace_(l, 8)[2], max0 = plus(l, 8)[1], un = restreint(R0, R1, rbind(1, -0.5), l)))

d <- read.csv("../donnees/petroles.csv"); Y <- log(as.matrix(d[, c("brent", "wti")])); an <- d$annee; partie <- list(tout = an > 0, avant = an < 2011, depuis = an >= 2011)      # Brent et WTI, par mois
for (nom in names(partie)) for (p in c(1, 4)) { q <- paste("petroles", nom, p, sep = "_"); r <- ecrire(q, Y[partie[[nom]], ], p, 2, 1); sortir(q, c(pente_un = restreint(r$R0, r$R1, cbind(c(1, -1, 0), c(0, 0, 1)), r$l))) }

d <- read.csv("../donnees/danemark.csv"); Y <- as.matrix(d[, c("monnaie", "revenu", "obligations", "depots")])      # Danemark, 1974 à 1987
r <- ecrire("danemark", Y, 1, 2, 4, 499); I5 <- diag(5); sortir("danemark", c(revenu_un = restreint(r$R0, r$R1, cbind(I5[, 1] - I5[, 2], I5[, 3:5]), r$l), ecart_taux = restreint(r$R0, r$R1, cbind(I5[, 1] - I5[, 2], I5[, 3] - I5[, 4], I5[, 5]), r$l)))

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); Y <- log(cbind(q3(d$m2)[3, ], colMeans(q3(d$brent)), colMeans(q3(d$ipc))))      # Algérie, par trimestre
for (p in 0:4) ecrire(paste0("algerie_", p), Y, p, 3, 4, 499)
aic <- function(Y, p, cas, s) { R <- nettoyer(Y, p, cas, s); n <- nrow(R$R0); k <- ncol(Y); log(det(crossprod(reste(R$R0, R$R1)) / n)) + 2 * k * (k + ncol(R$Z)) / n }
sortir("algerie", c(aic = which.min(sapply(0:4, function(p) aic(Y[(5 - p):nrow(Y), ], p, 3, 4))) - 1))      # nombre de variations passées choisi par l'AIC, de 0 à 4, sur les mêmes dates
ecrire("algerie_sans_petrole", Y[, c(1, 3)], 1, 3, 4)

for (m in 1:3) {                                                     # les seuils, retrouvés avec des promenades sans aucune corde
  L <- replicate(2000, { Y <- rbind(0, apply(matrix(normales(200 * m), ncol = m, byrow = TRUE), 2, cumsum)); f <- function(Y, cas) { R <- nettoyer(Y, 0, cas); l <- propres(R$R0, R$R1)$l; c(trace_(l, 200)[1], plus(l, 200)[1]) }; a <- f(Y, 2); Y[, 1] <- Y[, 1] + 2 * 0:200; c(a, f(Y, 3)) })
  L <- apply(L, 1, function(v) sort(v)[1900]); sortir(paste0("seuils_", m), c(trace_2 = L[1], max_2 = L[2], trace_3 = L[3], max_3 = L[4]))
}
for (n in c(92, 400)) for (r in 0:2) {                               # trois séries, 0, 1 ou 2 vraies cordes : combien en trouve-t-on ?
  m <- c(if (r < 2) 1 else 0.7, if (r < 1) 1 else 0.7, 1); C <- matrix(0, 2, 4)
  for (h in 1:500) {
    z <- matrix(normales(3 * n), ncol = 3, byrow = TRUE); for (t in 2:n) z[t, ] <- z[t, ] + z[t - 1, ] * m
    Y <- z + outer(z[, 3], c(r > 1, r > 0, 0)); for (i in 1:2) { R <- nettoyer(Y, c(1, 4)[i], 2); g <- rang(propres(R$R0, R$R1)$l, nrow(R$R0), 2) + 1; C[i, g] <- C[i, g] + 0.2 }
  }
  for (i in 1:2) sortir(paste0("cordes_", n, "_", r, "_retards", c(1, 4)[i]), c(zero = C[i, 1], une = C[i, 2], deux = C[i, 3], trois = C[i, 4]))
}
