# Comparaison des principes, équations (8.1) à (8.9) : cinq estimations de la même élasticité, test de l'écart, ménages d'Engel, wilayas et simulations, R de base

g0 <- 20270418; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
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
largeur <- function(n) min(n^(-1 / 3) * 1.959963985^(2 / 3) * (1.5 / (2 * pi))^(1 / 3), 0.375)
mediane <- function(Z, y) {                                          # (8.4) : droite médiane du logarithme ; chaque méthode rend l'estimation et la part de chaque observation (8.5)
  l <- log(y); h <- largeur(length(y)); g <- drop(Z %*% (quantile_reg(Z, l, 0.5 + h) - quantile_reg(Z, l, 0.5 - h))); f <- ifelse(g > 0, 2 * h / g, 0); b <- quantile_reg(Z, l, 0.5); u <- l - drop(Z %*% b)
  list(b = b, p = (Z * ifelse(abs(u) < 1e-9, 0, 0.5 - (u < 0))) %*% solve(crossprod(Z, Z * f)))
}
logarithme <- function(Z, y) { l <- log(y); b <- mco(Z, l); list(b = b, p = (Z * (l - drop(Z %*% b))) %*% solve(crossprod(Z))) }
moments <- function(Z, y, lam) {                                     # (8.2) : 0 moindres carrés non linéaires, 1 Poisson, 2 gamma ; on part du logarithme, puis de Poisson
  b <- mco(Z, log(y)); mu <- function(b) exp(drop(Z %*% b))
  for (l in c(1, lam)) for (tour in 1:300) {
    m <- mu(b); d <- drop(solve(crossprod(Z, Z * m^(2 - l)), crossprod(Z, m^(1 - l) * (y - m)))); d <- d / max(1, 2 * max(abs(d)))
    if (l == 0) for (k in 1:40) { if (sum((y - mu(b + d))^2) <= sum((y - m)^2) * (1 + 1e-12)) break; d <- d / 2 }      # moindres carrés : le pas est coupé en deux tant que la somme des carrés monte
    b <- b + d; if (max(abs(d)) < 1e-13) break
  }
  m <- mu(b); list(b = b, p = (Z * (m^(1 - lam) * (y - m))) %*% solve(crossprod(Z, Z * (m^(2 - lam) + (lam - 1) * m^(1 - lam) * (y - m)))))
}
METHODES <- list(carres = function(Z, y) moments(Z, y, 0), poisson = function(Z, y) moments(Z, y, 1), gamma = function(Z, y) moments(Z, y, 2), logarithme = logarithme, mediane = mediane)
ecart <- function(p, j) sqrt(sum(p[, j]^2))
comparer <- function(a, b, j) (a$b[j] - b$b[j]) / ecart(a$p - b$p, j)              # (8.6) et (8.7)
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
tableau <- function(nom, Z, y, J) {
  E <- lapply(METHODES, function(f) f(Z, y))
  for (v in names(J)) { j <- J[[v]]
    for (k in names(E)) sortir(paste(nom, v, k, sep = "_"), c(b = E[[k]]$b[j], ecart = ecart(E[[k]]$p, j)))
    for (k in setdiff(names(E), "poisson")) sortir(paste(nom, v, "z", sep = "_"), setNames(comparer(E[[k]], E$poisson, j), k)) }
  invisible(E)
}

y <- c(1, 2, 3, 4, 20); a <- y - 6; b <- pmin(pmax(y - 3.25, -3), 3) / 0.8; d <- (a - b) / 5; sortir("main", c(ecart_moyenne = sqrt(sum(a^2)) / 5, ecart_huber = sqrt(sum(b^2)) / 5, difference = 6 - 3.25, ecart_difference = sqrt(sum(d^2)), z = 2.75 / sqrt(sum(d^2))))      # cinq nombres
A <- c(1, 2, 6); B <- c(2, 6, 10); Z <- cbind(1, c(0, 0, 0, 1, 1, 1)); y <- c(A, B)                                                   # deux groupes : trois méthodes donnent le même rapport
sortir("groupes", c(moyennes = mean(B) / mean(A), geometriques = exp(mean(log(B)) - mean(log(A))), medianes = median(B) / median(A), carres = exp(moments(Z, y, 0)$b[2]), poisson = exp(moments(Z, y, 1)$b[2]), gamma = exp(moments(Z, y, 2)$b[2])))

d <- read.csv("../donnees/engel.csv"); x <- d$revenu; y <- d$alimentation; l <- log(x / 1000); Z <- unname(cbind(1, l)); m <- x < max(x); E <- tableau("engel", Z, y, list(tous = 2)); sortir("engel_tous", c(z_gamma_logarithme = comparer(E$gamma, E$logarithme, 2))); tableau("engel", Z[m, ], y[m], list(sans = 2))      # 235 ménages, avec et sans le plus riche
gmm <- function(Z, W, y) {                                           # plus de conditions que de paramètres : poids optimaux, à partir de Poisson
  n <- length(y); b <- moments(Z, y, 1)$b; V <- solve(crossprod(W * (y - exp(drop(Z %*% b)))) / n)
  for (k in 1:100) { m <- exp(drop(Z %*% b)); D <- crossprod(W, Z * m) / n; g <- crossprod(W, y - m) / n; b <- b + drop(solve(t(D) %*% V %*% D, t(D) %*% V %*% g)) }
  g <- crossprod(W, y - exp(drop(Z %*% b))) / n; c(b = b[2], ecart = sqrt(solve(t(D) %*% V %*% D)[2, 2] / n), J = n * drop(t(g) %*% V %*% g))
}
sortir("engel_tous_gmm", gmm(Z, cbind(Z, l^2), y)); sortir("engel_sans_gmm", gmm(Z[m, ], cbind(Z, l^2)[m, ], y[m]))

d <- read.csv("../donnees/wilayas.csv"); tableau("wilayas", unname(cbind(1, log(d$population / 1e6), d$analphabetisme / 10)), d$creations, list(population = 2, analphabetisme = 3))      # 48 wilayas : nombre d'entreprises créées

n <- 200                                                             # quatre mondes, élasticité vraie 0,8
for (monde in c("multiplie", "ajoute", "change", "extremes")) {
  F <- replicate(1000, {
    l <- 2 * replicate(n, u01()); e <- normales(n); m <- exp(1 + 0.8 * l); s <- 0.2 + 0.3 * l
    y <- switch(monde, multiplie = m * exp(0.5 * e - 0.125), ajoute = pmax(m + 0.6 * e, 0.01), change = m * exp(s * e - s^2 / 2), extremes = m * exp(0.2 * e - 0.02) * ifelse(replicate(n, u01()) < 0.05, 10, 1))
    Z <- unname(cbind(1, l)); E <- lapply(METHODES, function(f) f(Z, y)); b <- unname(sapply(E, function(q) q$b[2])); c(b, (b - 0.8)^2, abs(comparer(E$logarithme, E$poisson, 2)) > 1.96)
  })
  f <- rowMeans(F); sortir(paste0(monde, "_moyenne"), setNames(f[1:5], names(METHODES))); sortir(paste0(monde, "_erreur"), setNames(sqrt(f[6:10]), names(METHODES))); sortir(monde, c(rejet_ecart = 100 * f[11]))
}

n <- 100                                                             # aucun effet : combien de fois trouve-t-on un effet « significatif » ?
F <- replicate(2000, {
  l <- 2 * replicate(n, u01()); y <- exp(1 + 0.8 * normales(n)); Z <- unname(cbind(1, l))
  cummax(sapply(c("poisson", "logarithme", "mediane", "gamma", "carres"), function(k) { q <- METHODES[[k]](Z, y); as.numeric(abs(q$b[2]) > 1.96 * ecart(q$p, 2)) }))
})
sortir("recherche", setNames(100 * rowMeans(F), paste0("essais_", 1:5)))
