# Maximum de vraisemblance, équations (2.1) à (2.10) : trois durées, quatre lois pour 48 wilayas, revenus tronqués et simulation, R de base

g0 <- 20270412; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
ecart <- function(y) sqrt(mean((y - mean(y))^2))
estimer <- function(score, t, fisher = FALSE) {                      # Newton ; si fisher, la courbure A est remplacée par le bruit B
  for (i in 1:500) { s <- score(t); B <- crossprod(s$psi) / nrow(s$psi); pas <- solve(if (fisher) B else s$A, colMeans(s$psi)); t <- t + pas; if (max(abs(pas)) < 1e-13 * (1 + max(abs(t)))) break }
  s <- score(t); n <- nrow(s$psi); B <- crossprod(s$psi) / n; e <- function(V) sqrt(diag(V) / n); if (fisher) list(t = t, B = e(solve(B))) else { I <- solve(s$A); list(t = t, A = e(I), B = e(solve(B)), S = e(I %*% B %*% I)) }      # (2.8)
}
normal <- function(y) function(t) { d <- t[2]; u <- y - t[1]; k <- 2 * mean(u) / d^3; list(psi = cbind(u / d^2, -1 / d + u^2 / d^3), A = rbind(c(1 / d^2, k), c(k, -1 / d^2 + 3 * mean(u^2) / d^4))) }
gamma2 <- function(y) function(t) {                                  # forme k, moyenne m
  k <- t[1]; m <- t[2]; c0 <- 1 / m - mean(y) / m^2; list(psi = cbind(log(k / m) + 1 + log(y) - y / m - digamma(k), -k / m + k * y / m^2), A = rbind(c(trigamma(k) - 1 / k, -c0), c(-c0, -k / m^2 + 2 * k * mean(y) / m^3)))
}
ln_normal <- function(y, m, d) sum(dnorm(y, m, d, log = TRUE)); ln_gamma <- function(y, k, m) sum(dgamma(y, shape = k, scale = m / k, log = TRUE))
forme <- function(y) { c0 <- log(mean(y)) - mean(log(y)); k <- 0.5 / c0; for (i in 1:50) k <- 1 / (1 / k + (-c0 + log(k) - digamma(k)) / (k^2 * (1 / k - trigamma(k)))); k }      # gamma : la moyenne est m, il reste une équation pour k
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(2, 3, 7); l <- 1 / mean(y); L <- function(a) 3 * log(a) - a * sum(y); sortir("main", c(taux = l, ecart_taux = l / sqrt(3), duree = 1 / l, ecart_duree = 1 / l / sqrt(3), l_010 = L(0.1), l_025 = L(0.25), l_050 = L(0.5)))      # trois durées, loi exponentielle

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population; n <- length(y); z <- log(y); m <- mean(y)                  # entreprises créées pour 1 000 habitants
a <- c(normale = ln_normal(y, m, ecart(y)), exponentielle = ln_gamma(y, 1, m), lognormale = ln_normal(z, mean(z), ecart(z)) - sum(z), gamma = ln_gamma(y, forme(y), m))
for (k in names(a)) sortir(k, c(vraisemblance = a[[k]], aic = 2 * (if (k == "exponentielle") 1 else 2) - 2 * a[[k]]))      # (2.10)
for (nom in c("lognormale", "gamma")) { r <- if (nom == "gamma") estimer(gamma2(y), c(forme(y), m)) else estimer(normal(z), c(mean(z), ecart(z))); for (j in 1:2) sortir(paste0(nom, "_p", j), c(valeur = r$t[j], courbure = r$A[j], bruit = r$B[j], sandwich = r$S[j])) }
u <- mean(z); s <- ecart(z); sortir("lognormale", c(mediane = exp(u), ecart_mediane = exp(u) * s / sqrt(n), moyenne = exp(u + s^2 / 2), plus_de_1 = 100 * (1 - pnorm(-u / s)))); sortir("wilayas", c(plus_de_1 = 100 * mean(y > 1), normale_negatif = 100 * pnorm(-m / ecart(y))))      # (2.7)

z <- log(read.csv("../donnees/epargne.csv")$revenu); a <- log(10); b <- log(200)      # 9 275 revenus, gardés seulement entre 10 000 et 200 000 dollars
tronquee <- function(t) { d <- t[2]; u <- z - t[1]; p <- (a - t[1]) / d; q <- (b - t[1]) / d; D <- pnorm(q) - pnorm(p); list(psi = cbind(u / d^2 - (dnorm(p) - dnorm(q)) / (d * D), -1 / d + u^2 / d^3 - (p * dnorm(p) - q * dnorm(q)) / (d * D))) }
r <- estimer(tronquee, c(mean(z), ecart(z)), TRUE); t <- r$t; D <- pnorm((b - t[1]) / t[2]) - pnorm((a - t[1]) / t[2]); v0 <- ln_normal(z, mean(z), ecart(z)) - sum(z); v1 <- ln_normal(z, t[1], t[2]) - sum(z) - length(z) * log(D)
sortir("revenu_naif", c(p1 = mean(z), p2 = ecart(z), mediane = exp(mean(z)), vraisemblance = v0, sous_10 = 100 * pnorm((a - mean(z)) / ecart(z)))); sortir("revenu_tronque", c(p1 = t[1], ecart_p1 = r$B[1], p2 = t[2], ecart_p2 = r$B[2], mediane = exp(t[1]), vraisemblance = v1, sous_10 = 100 * pnorm((a - t[1]) / t[2])))

deux <- function() { v <- log(u01()); -(v + log(u01())) / 2 }        # loi gamma de forme 2 et de moyenne 1
for (n in c(10, 100)) {                                              # simulation
  F <- replicate(2000, { x <- replicate(n, -log(u01())); l <- 1 / mean(x); y <- replicate(n, deux()); m <- mean(y); w <- replicate(n, u01()); c(l, abs(l - 1) < 1.96 * l / sqrt(n), abs(m - 1) < 1.96 * m / sqrt(n), abs(m - 1) < 1.96 * ecart(y) / sqrt(n), (max(w) - 1)^2, (2 * mean(w) - 1)^2) })
  f <- rowMeans(F); sortir(paste0("sim_", n), c(taux = f[1], couverture = 100 * f[2], fausse_loi = 100 * f[3], fausse_sandwich = 100 * f[4], maximum = sqrt(f[5]), double_moyenne = sqrt(f[6])))
}
F <- replicate(2000, { y <- replicate(200, deux()); c(forme(y), mean(y)^2 / ecart(y)^2) })
sortir("forme", c(vraisemblance = sqrt(200 * mean((F[1, ] - 2)^2)), moments = sqrt(200 * mean((F[2, ] - 2)^2)), borne = sqrt(1 / (trigamma(2) - 0.5))))      # (2.6)
