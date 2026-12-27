# Analyse de sensibilité, équations (10.1) à (10.10) : exemples à la main, plan d'épargne, wilayas d'Algérie, rapport de risques, paires, cause cachée simulée, R de base

g0 <- 20270410; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
reste <- function(y, X) as.vector(y - X %*% solve(crossprod(X), crossprod(X, y))); scr <- function(y, X) sum(reste(y, X)^2)      # somme des carrés des résidus
pente <- function(y, d, X) {                                         # pente de d, écart-type classique, degrés de liberté, R² du modèle
  D <- reste(d, X); b <- sum(D * y) / sum(D^2); s <- scr(y, cbind(X, d)); v <- length(y) - ncol(X) - 1; c(b, sqrt(s / v / sum(D^2)), v, 1 - s / sum((y - mean(y))^2))
}
ajuster <- function(b, se, v, ry, rd) c(b - sign(b) * se * sqrt(v * ry * rd / (1 - rd)), se * sqrt((1 - ry) / (1 - rd) * v / (v - 1)))      # (10.3) et (10.4)
robustesse <- function(f) if (f > 0) 0.5 * (sqrt(f^4 + 4 * f^2) - f^2) else 0      # (10.5)
visible <- function(y, d, X, j) { R <- X[, -j, drop = FALSE]; c(1 - scr(y, cbind(X, d)) / scr(y, cbind(R, d)), 1 - scr(d, X) / scr(d, R)) }      # force d'une variable connue : colonnes j de X
cachee <- function(k, r) { ry <- r[1]; rd <- r[2]; z <- k * rd^2 / ((1 - k * rd) * (1 - rd)); c(((sqrt(k) + sqrt(z)) / sqrt(1 - z))^2 * ry / (1 - ry), k * rd / (1 - rd)) }      # (10.7) : k fois plus forte
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
bilan <- function(nom, y, d, X, T) {                                 # T : valeur critique au seuil de 5 %
  p <- pente(y, d, X); t <- p[1] / p[2]; v <- p[3]; f <- abs(t) / sqrt(v); sortir(nom, c(effet = p[1], ecart_type = p[2], t = t, libertes = v, r2 = p[4], r2_partiel = f^2 / (1 + f^2), robustesse = robustesse(f), robustesse_5 = robustesse(f - T / sqrt(v - 1)))); p
}

p <- ajuster(10, 2, 100, 0.2, 0.1); sortir("main", c(biais = 10 - p[1], effet = p[1], ecart_type = p[2], robustesse = robustesse(5 / 10), oster_1 = 8 - 2 * 0.15 / 0.3, oster_zero = 8 * 0.3 / (2 * 0.15), e_2 = 2 + sqrt(2), e_9 = 9 + sqrt(72)))
paires <- function(n, k, G) sum(dbinom(k:n, n, G / (1 + G)))         # (10.10)
limite <- function(n, k) { a <- 1; b <- 100; for (i in 1:80) { m <- (a + b) / 2; if (paires(n, k, m) < 0.05) a <- m else b <- m }; a }
sortir("paires", c(sans = paires(10, 9, 1), double = paires(10, 9, 2), limite = limite(10, 9), limite_100 = limite(100, 90)))

d <- read.csv("../donnees/epargne.csv"); y <- d$patrimoine; e <- d$eligible; un <- rep(1, nrow(d))                                                                      # 9 275 ménages, plan d'épargne de l'employeur
X <- cbind(un, d$revenu / 10, d$revenu^2 / 1000, d$age / 10, d$age^2 / 100, d$marie, d$taille); s <- pente(y, e, cbind(un)); sortir("epargne_brut", c(effet = s[1], ecart_type = s[2], r2 = s[4])); p <- bilan("epargne", y, e, X, 1.96); D <- reste(e, X); u <- reste(y, cbind(X, e)); sortir("epargne", c(ecart_robuste = sqrt(sum((D * u)^2) * length(y) / p[3]) / sum(D^2))); L <- list(revenu = 2:3, age = 4:5, marie = 6, taille = 7)
for (n in names(L)) {
  r <- visible(y, e, X, L[[n]]); sortir(paste0("epargne_", n), c(r2_y = r[1], r2_d = r[2]))
  for (k in 1:2) { z <- cachee(k, r); h <- ajuster(p[1], p[2], p[3], z[1], z[2]); sortir(paste0("epargne_", n, "_", k), c(r2_y = z[1], r2_d = z[2], effet = h[1], ecart_type = h[2])) }
}
r <- visible(y, e, X, 2:3); a <- 0; b <- 1; for (i in 1:80) { m <- (a + b) / 2; z <- cachee(m, r); if (ajuster(p[1], p[2], p[3], z[1], z[2])[1] > 0) a <- m else b <- m }; sortir("epargne_revenu", c(force_zero = a))
for (n in c("prudent", "maximum")) { M <- if (n == "prudent") 1.3 * p[4] else 1; sortir(paste0("oster_", n), c(r2_max = M, effet = p[1] - (s[1] - p[1]) * (M - p[4]) / (p[4] - s[4]), delta = p[1] * (p[4] - s[4]) / ((s[1] - p[1]) * (M - p[4])))) }      # (10.8)

d <- read.csv("../donnees/wilayas.csv"); y <- 100 * log(1000 * d$creations / d$population); e <- d$analphabetisme; un <- rep(1, 48)                                      # 48 wilayas : entreprises créées en 2021 pour 1 000 habitants, logarithme fois 100
X <- cbind(un, d$urbanisation); p <- bilan("wilayas", y, e, X, 2.0153675744); r <- visible(y, e, X, 2); sortir("wilayas_urbanisation", c(r2_y = r[1], r2_d = r[2]))
for (k in 1:2) { z <- cachee(k, r); h <- ajuster(p[1], p[2], p[3], z[1], z[2]); sortir(paste0("wilayas_urbanisation_", k), c(r2_y = z[1], r2_d = z[2], effet = h[1], ecart_type = h[2])) }
Z <- cbind(X, d$littoral); r <- visible(y, e, Z, 3); h <- ajuster(p[1], p[2], p[3], r[1], r[2]); sortir("littoral", c(r2_y = r[1], r2_d = r[2], prevu = h[1], prevu_ecart_type = h[2]))      # la formule (10.3) retrouve exactement la régression
W <- list(simple = cbind(un), littoral = Z, sud = cbind(X, d$sud), tout = cbind(Z, d$sud, log(d$population))); for (n in names(W)) { h <- pente(y, e, W[[n]]); sortir(paste0("wilayas_avec_", n), c(effet = h[1], ecart_type = h[2])) }

n <- 300                                                             # une cause visible x, une cause cachée u, k fois plus forte ; règle : on résiste à une cause aussi forte que x
for (g in list(c(0, 0), c(0.5, 0), c(1, 0), c(2, 0), c(0, 0.3), c(1, 0.3))) {
  F <- replicate(1000, {
    x <- replicate(n, normale()); u <- replicate(n, normale()); D <- 0.4 * x + 0.4 * sqrt(g[1]) * u + replicate(n, normale()); Y <- g[2] * D + 0.4 * x + 0.4 * sqrt(g[1]) * u + replicate(n, normale())
    X <- cbind(1, x); p <- pente(Y, D, X); z <- cachee(1, visible(Y, D, X, 2)); h <- ajuster(p[1], p[2], p[3], z[1], z[2]); c(p[1], abs(p[1]) > 1.968 * p[2], h[1] * p[1] > 0 && abs(h[1]) > 1.968 * h[2])
  })
  sortir(sprintf("sim_%g_%g", g[1], g[2]), c(effet = round(mean(F[1, ]), 8), habituel = 100 * mean(F[2, ]), resiste = 100 * mean(F[3, ])))
}
