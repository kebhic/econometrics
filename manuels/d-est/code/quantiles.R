# Régression quantile, équations (7.1) à (7.10) : méthode exacte du simplexe, courbe d'Engel, plan d'épargne, wilayas et simulation, R de base

g0 <- 20270417; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(n, u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ])) }
mco <- function(X, y, w = rep(1, length(y))) drop(solve(crossprod(X, X * w), crossprod(X, w * y)))
depart <- function(X, y, w) {                                        # p points proches de la droite des moindres carrés, sans répétition
  r <- ifelse(w > 0, abs(y - drop(X %*% mco(X, y, w))), Inf); h <- NULL; Q <- list()
  for (i in order(r)) {
    z <- X[i, ]; for (q in Q) z <- z - sum(q * z) * q
    if (sqrt(sum(z^2)) > 1e-6 * sqrt(sum(X[i, ]^2))) { h <- c(h, i); Q <- c(Q, list(z / sqrt(sum(z^2)))) }
    if (length(h) == ncol(X)) return(h)
  }
}
quantile_reg <- function(X, y, tau, w = rep(1, length(y))) {         # minimum exact de (7.4) : la solution passe par p points ; on en change un à la fois
  X <- unname(X); h <- depart(X, y, w); petit <- 1e-10 * (1 + max(abs(y)))
  for (tour in 1:5000) {
    I <- solve(X[h, ]); b <- drop(I %*% y[h]); u <- y - drop(X %*% b); Z <- X %*% I; v <- abs(u) <= petit; v[h] <- FALSE; s <- w * (tau - (u < 0)); s[h] <- 0; s[v] <- 0; g <- drop(crossprod(Z, s))
    haut <- w[h] * (1 - tau) - g; bas <- w[h] * tau + g              # pente de la perte si la droite monte au point j, et si elle descend
    if (any(v)) { P <- pmax(Z[v, , drop = FALSE], 0); M <- pmax(-Z[v, , drop = FALSE], 0); haut <- haut + colSums(w[v] * ((1 - tau) * P + tau * M)); bas <- bas + colSums(w[v] * (tau * P + (1 - tau) * M)) }
    m <- pmin(haut, bas); j <- which.min(m); if (m[j] > -1e-9) return(b)
    z <- if (haut[j] <= bas[j]) Z[, j] else -Z[, j]; k <- u * z > 0 & w > 0 & !v; k[h] <- FALSE; k <- which(k); k <- k[order(u[k] / z[k])]
    h[j] <- k[which(m[j] + cumsum(w[k] * abs(z[k])) >= 0)[1]]        # on avance tant que la perte baisse
  }
}
z_ <- function(tau) c("0.1" = 1.2815515655446004, "0.25" = 0.6744897501960817, "0.5" = 0, "0.75" = 0.6744897501960817, "0.9" = 1.2815515655446004)[[as.character(tau)]]
bord <- function(X, y, tau, j, cote) quantile_reg(rbind(X, diag(ncol(X))[j, ]), c(y, cote * 10), tau, c(rep(1, length(y)), 1e-6))[j]      # s'il y a plusieurs solutions, la plus petite (cote = -1) ou la plus grande (cote = 1) pour le coefficient j
largeur <- function(n, tau) { z <- z_(tau); f <- exp(-z^2 / 2) / sqrt(2 * pi); min(n^(-1 / 3) * 1.959963985^(2 / 3) * (1.5 * f^2 / (2 * z^2 + 1))^(1 / 3), 0.75 * min(tau, 1 - tau)) }
estimer <- function(X, y, tau) {                                     # coefficients, écarts-types (7.6) et inverse de D
  h <- largeur(length(y), tau); g <- drop(X %*% (quantile_reg(X, y, tau + h) - quantile_reg(X, y, tau - h))); f <- ifelse(g > 0, 2 * h / g, 0); D <- solve(crossprod(X, X * f))
  list(b = quantile_reg(X, y, tau), s = unname(sqrt(tau * (1 - tau) * diag(D %*% crossprod(X) %*% D))), D = D)
}
perte <- function(u, tau) sum(u * (tau - (u < 0)))
comparer <- function(X, a, b, s, t, j) (b$b[j] - a$b[j]) / sqrt(a$s[j]^2 + b$s[j]^2 - 2 * (s - s * t) * (a$D %*% crossprod(X) %*% b$D)[j, j])      # (7.8), s < t
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
T_ <- c(0.1, 0.25, 0.5, 0.75, 0.9); nom_ <- function(t) sprintf("%.0f", 100 * t)

y <- c(1, 2, 3, 4, 20)                                               # cinq nombres : la perte (7.3) selon le prix d'une erreur
for (tau in c(0.5, 0.75)) for (q in c(2, 3, 4, 20)) sortir(paste0("nombres_", nom_(tau)), setNames(perte(y - q, tau), paste0("en_", q)))
x <- 1:4; y <- c(1, 2, 6, 4); X <- cbind(1, x); sortir("main", c(mco_pente = unname(mco(X, y)[2])))      # quatre points
for (i in 1:3) for (j in (i + 1):4) { b <- unname(solve(X[c(i, j), ], y[c(i, j)])); sortir(paste0("main_", i, j), c(pente = b[2], perte = perte(y - drop(X %*% b), 0.5))) }
for (tau in c(0.5, 0.75)) { b <- quantile_reg(X, y, tau); sortir(paste0("main_", nom_(tau), "_solution"), c(pente = b[2], en_4 = b[1] + 4 * b[2], perte = perte(y - drop(X %*% b), tau))) }

d <- read.csv("../donnees/engel.csv"); x <- d$revenu; y <- d$alimentation; n <- length(y); X <- cbind(1, x); sortir("engel", c(moyenne = unname(mco(X, y)[2]))); E <- list()      # 235 ménages
for (t in T_) { E[[nom_(t)]] <- e <- estimer(X, y, t); b <- e$b; sortir(paste0("engel_", nom_(t)), c(constante = b[1], pente = b[2], ecart = e$s[2], sous = 100 * mean(y < drop(X %*% b) - 1e-6), revenu_500 = b[1] + 500 * b[2], revenu_2000 = b[1] + 2000 * b[2], elasticite = quantile_reg(cbind(1, log(x)), log(y), t)[2])) }
sortir("engel", c(difference = E[["90"]]$b[2] - E[["10"]]$b[2], z = comparer(X, E[["10"]], E[["90"]], 0.1, 0.9, 2)))
B <- t(replicate(400, { w <- tabulate(floor(replicate(n, u01()) * n) + 1, n); sapply(c(0.1, 0.5, 0.9), function(t) quantile_reg(X, y, t, w)[2]) }))      # bootstrap : on retire des ménages au hasard, avec remise
e <- apply(B, 2, sd); sortir("engel_bootstrap", c(ecart_10 = e[1], ecart_50 = e[2], ecart_90 = e[3], ecart_difference = sd(B[, 3] - B[, 1])))

d <- read.csv("../donnees/epargne.csv"); y <- d$patrimoine; n <- length(y); X <- unname(cbind(1, d$eligible, d$revenu / 10, d$revenu^2 / 1000, d$age / 10, d$age^2 / 100, d$marie, d$taille)); sortir("plan", c(moyenne = mco(X, y)[2])); E <- list()      # 9 275 ménages
y <- y + 1e-4 * (replicate(n, u01()) - 0.5)                          # au plus 5 cents par ménage, pour séparer les montants égaux
for (t in T_) { E[[nom_(t)]] <- e <- estimer(X, y, t); sortir(paste0("plan_", nom_(t)), c(effet = e$b[2], ecart = e$s[2])) }
sortir("plan", c(z_10_90 = comparer(X, E[["10"]], E[["90"]], 0.1, 0.9, 2), z_50_90 = comparer(X, E[["50"]], E[["90"]], 0.5, 0.9, 2)))

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population; X <- unname(cbind(1, d$analphabetisme, d$littoral, d$sud)); m <- y < max(y); y2 <- y + 10 * (y == max(y)); e <- estimer(X, y, 0.5)      # 48 wilayas, avec et sans Tipaza
sortir("wilayas", c(moyenne = mco(X, y)[3], moyenne_sans = mco(X[m, ], y[m])[3], moyenne_erreur = mco(X, y2)[3], mediane_min = bord(X, y, 0.5, 3, -1), mediane_max = bord(X, y, 0.5, 3, 1), ecart = e$s[3], mediane_sans_min = bord(X[m, ], y[m], 0.5, 3, -1), mediane_sans_max = bord(X[m, ], y[m], 0.5, 3, 1), mediane_erreur_min = bord(X, y2, 0.5, 3, -1), mediane_erreur_max = bord(X, y2, 0.5, 3, 1), analphabetisme = e$b[2], ecart_analphabetisme = e$s[2]))

for (monde in c("eventail", "extremes")) for (n in c(50, 200)) {     # simulation : y = 1 + x + hasard ; pente moyenne et pente médiane égales à 1
  vrai <- if (monde == "eventail") 1 + 0.5 * z_(0.9) else 1
  F <- replicate(1000, {
    x <- 2 * replicate(n, u01()); e <- normales(n); y <- 1 + x + (if (monde == "eventail") 0.5 * (1 + x) * e else e * ifelse(replicate(n, u01()) < 0.1, 5, 1)); X <- unname(cbind(1, x)); b <- mco(X, y)[2]; q <- estimer(X, y, 0.5); q9 <- estimer(X, y, 0.9)
    c(b, (b - 1)^2, q$b[2], (q$b[2] - 1)^2, abs(q$b[2] - 1) < 1.96 * q$s[2], q9$b[2], (q9$b[2] - vrai)^2, abs(q9$b[2] - vrai) < 1.96 * q9$s[2])
  })
  f <- rowMeans(F); sortir(paste0(monde, "_", n), c(moyenne = f[1], erreur_moyenne = sqrt(f[2]), mediane = f[3], erreur_mediane = sqrt(f[4]), couverture_mediane = 100 * f[5], quantile_90 = f[6], erreur_90 = sqrt(f[7]), couverture_90 = 100 * f[8]))
}
