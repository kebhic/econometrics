# Régression sur discontinuité, équations (7.1) à (7.9) : droites locales, fenêtre, courbure, programme PANES, élections serrées, tricheurs, R de base

g0 <- 20270407; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
plan <- function(x, T, h, p) {                                       # (7.4) : noyau triangulaire, un polynôme de degré p de chaque côté
  m <- abs(x) < h; z <- x[m]; t <- 1 * T[m]; P <- outer(z, 1:p, "^"); X <- cbind(t, 1, P, t * P); w <- 1 - abs(z) / h; list(m = m, X = X, w = w, A = solve(crossprod(X, w * X)))
}
saut <- function(y, x, T, h, p, g = NULL) {                          # saut au seuil, écart-type groupé par g, nombre d'observations
  q <- plan(x, T, h, p); v <- y[q$m]; X <- q$X; b <- q$A %*% crossprod(X, q$w * v); S <- X * as.vector(q$w * (v - X %*% b)); n <- nrow(X); k <- ncol(X); if (!is.null(g)) S <- rowsum(S, g[q$m])
  G <- nrow(S); c(saut = b[1], ecart_type = sqrt((q$A %*% crossprod(S) %*% q$A)[1, 1] * G / (G - 1) * (n - 1) / (n - k)), n = n)
}
fenetre <- function(y, x, T, h) {                                    # (7.6) : fenêtre qui équilibre biais et variance, avec un ajustement pilote de degré 2 sur la fenêtre h
  m <- abs(x) < h; r <- sapply(c(TRUE, FALSE), function(k) { i <- m & T == k; X <- cbind(1, x[i], x[i]^2); b <- solve(crossprod(X), crossprod(X, y[i])); c(2 * b[3], sum((y[i] - X %*% b)^2) / (sum(i) - 3)) })
  D <- r[1, 1] - r[1, 2]; c(courbure = D, fenetre = (480 * sum(r[2, ]) / (sum(m) / (2 * h) * D^2))^0.2)
}
densite <- function(c, x, pas, h) {                                  # (7.9) : saut du logarithme de la densité, droites locales sur l'histogramme
  f <- sapply(c(-1, 1), function(s) { i <- s * x > 0 & abs(x) < h; w <- 1 - abs(x[i]) / h; X <- cbind(1, x[i]); solve(crossprod(X, w * X), crossprod(X, w * c[i]))[1] / (sum(c) * pas) }); c(saut = log(f[1] / f[2]), ecart_type = sqrt(4.8 / (sum(c) * h) * sum(1 / f)))
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

x <- c(-4, -2, 2, 4); y <- c(14, 13, 8, 7); d <- solve(cbind(x < 0, 1, x, (x < 0) * x), y)[1]      # quatre ménages, seuil de 20 ; puis une aide mal suivie ; puis 60 et 40 ménages près du seuil
sortir("main", c(moyennes = mean(y[1:2]) - mean(y[3:4]), saut = d, flou = d / (0.8 - 0.2), z = (60 - 50) / sqrt(100 / 4)))

d <- read.csv("../donnees/panes.csv"); x <- d$score; T <- x < 0; y <- d$soutien                    # programme PANES, Uruguay
sortir("panes", c(aides = sum(T), autres = sum(!T), moyenne_aides = mean(y[T]), moyenne_autres = mean(y[!T])))
for (p in 1:2) for (h in c(0.005, 0.01, 0.015, 0.02)) { r <- saut(y, x, T, h, p, x); names(r)[3] <- "menages"; sortir(paste0("panes_d", p, "_h", 1000 * h), r) }
sortir("panes", fenetre(y, x, T, 0.02)); i <- abs(x) >= 0.001; sortir("panes_beignet", saut(y[i], x[i], T[i], 0.02, 1, x[i])[1:2])
for (c in c("age", "etudes")) { i <- !is.na(d[[c]]); sortir(paste0("panes_", c), saut(d[[c]][i], x[i], T[i], 0.02, 1, x[i])[1:2]) }
for (c in c(-0.01, 0.01)) { i <- T == (c < 0); sortir(paste0("panes_faux_", if (c < 0) "bas" else "haut"), saut(y[i], x[i] - c, x[i] < c, 0.01, 1, x[i])[1:2]) }
d <- read.csv("../donnees/panes_densite.csv"); z <- d$borne + 0.00025; c <- d$menages; sortir("densite", c(menages = sum(c), juste_avant = sum(c[z < 0 & z > -0.001]), juste_apres = sum(c[z > 0 & z < 0.001])))
for (h in c(0.01, 0.02)) sortir(paste0("densite_h", 1000 * h), densite(c, z, 0.0005, h))

d <- read.csv("../donnees/elections.csv"); x <- d$marge; T <- x > 0; g <- d$circonscription         # élections serrées, Chambre des représentants, 1948 à 1990
for (p in 1:2) for (h in c(2, 5, 10)) { r <- saut(d$note, x, T, h, p, g); names(r)[3] <- "votes"; sortir(paste0("elus_d", p, "_h", h), r) }
sortir("elus", fenetre(d$note, x, T, 10)); sortir("elus_avant", saut(d$marge_avant, x, T, 5, 1, g)[1:2])

N <- 500; x <- (1:N - 0.5) / 250 - 1; T <- x > 0; M <- ifelse(T, 3 * x^2, 0); Y <- matrix(replicate(1000 * N, normale()), 1000, byrow = TRUE) + rep(M, each = 1000)                          # aucun saut, mais une courbure à droite
for (r in list(list("h20", 0.2, 1), list("h50", 0.5, 1), list("h100", 1, 1), list("h100_d2", 1, 2), list("h100_d5", 1, 5))) {
  q <- plan(x, T, r[[2]], r[[3]]); V <- Y[, q$m]; H <- q$A %*% t(q$X * q$w); L <- H[1, ]; E <- as.vector(V %*% L); U <- V - V %*% t(H) %*% t(q$X); n <- length(L); S <- sqrt(as.vector(U^2 %*% L^2) * n / (n - ncol(q$X)))
  sortir(paste0("sim_", r[[1]]), c(biais = round(mean(E), 8), dispersion = sd(E), couverture = 100 * mean(abs(E) <= 1.96 * S)))
}
sortir("sim", c(fenetre = (480 * 2 / (N / 2 * 6^2))^0.2))

N <- 4000; V <- t(replicate(N, { a <- 2 * u01() - 1; b <- u01(); c(a, b, normale()) })); ruse <- V[, 2] < 0.3; y <- 1 + 0.5 * V[, 1] + ruse + V[, 3]                                       # tricheurs : 30 % de ménages rusés ; ceux qui dépassent le seuil de peu déclarent moins
x <- V[, 1]; i <- ruse & x > 0 & x < 0.2; x[i] <- -x[i] / 2; b <- saut(y, x, x < 0, 0.5, 1); q <- saut(y, V[, 1], V[, 1] < 0, 0.5, 1); c <- tabulate(floor((x + 1) * 20) + 1, 40); d <- densite(c, (1:40 - 0.5) / 20 - 1, 0.05, 0.5)
sortir("ruse", c(sans = q[[1]], sans_ecart_type = q[[2]], avec = b[[1]], avec_ecart_type = b[[2]], menages_deplaces = sum(i), densite = d[[1]], densite_ecart_type = d[[2]]))
