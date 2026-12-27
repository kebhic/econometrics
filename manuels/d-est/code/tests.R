# Tests de Wald, du score et du rapport de vraisemblance, équations (3.1) à (3.7) : un crédit sur vingt, trois durées, loi gamma pour 48 wilayas, logit et simulation, R de base

g0 <- 20270413; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
proba <- function(x, q = 1) pchisq(x, q, lower.tail = FALSE)         # loi du khi-deux
couper <- function(f, a, b) { for (i in 1:200) { c <- (a + b) / 2; if ((f(a) > 0) == (f(c) > 0)) a <- c else b <- c }; (a + b) / 2 }      # f change de signe entre a et b
forme <- function(c) {                                               # gamma : maximum de vraisemblance de la forme k, avec c = ln(moyenne) - moyenne des ln
  k <- 0.5 / c; for (i in 1:100) { v <- 1 / (1 / k + (-c + log(k) - digamma(k)) / (k^2 * (1 / k - trigamma(k)))); fin <- abs(v - k) < 1e-14 * k; k <- v; if (fin) break }; k
}
ecart_lr <- function(k, c, n) 2 * n * (k * log(k) - (k - 1) * (1 + c) - lgamma(k))      # 2 [l(k) - l(1)], la moyenne étant estimée
trois <- function(c, n) {                                            # H0 : k = 1, c'est-à-dire la loi exponentielle ; (3.2), (3.3), (3.1)
  k <- forme(c); V <- 1 / (n * (trigamma(k) - 1 / k)); c(k = k, V = V, W = (k - 1)^2 / V, Wl = log(k)^2 * k^2 / V, Wi = (1 / k - 1)^2 * k^4 / V, S = n * (-digamma(1) - c)^2 / (trigamma(1) - 1), R = ecart_lr(k, c, n))
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

n <- 20; x <- 6; q <- 0.5; p <- x / n; l <- function(v) x * log(v) + (n - x) * log(1 - v); r <- 1.96^2      # 6 crédits acceptés sur 20 ; H0 : une chance sur deux
W <- (p - q)^2 / (p * (1 - p) / n); S <- (p - q)^2 / (q * (1 - q) / n); R <- 2 * (l(p) - l(q)); e <- 1.96 * sqrt(p * (1 - p) / n); m <- (p + r / 2 / n) / (1 + r / n); h <- 1.96 * sqrt(p * (1 - p) / n + r / 4 / n^2) / (1 + r / n); g <- function(v) 2 * (l(p) - l(v)) - r
sortir("credit", c(wald = W, score = S, rapport = R, p_wald = proba(W), p_score = proba(S), p_rapport = proba(R), p_exacte = 2 * pbinom(x, n, 0.5), wald_bas = p - e, wald_haut = p + e, score_bas = m - h, score_haut = m + h, rapport_bas = couper(g, 1e-9, p), rapport_haut = couper(g, p, 1 - 1e-9)))      # (3.6)

y <- c(2, 3, 7); m <- mean(y); t <- 1 / m; l <- function(a) 3 * log(a) - a * sum(y); sortir("durees", c(wald_taux = (t - 1 / 8)^2 / (t^2 / 3), wald_duree = (m - 8)^2 / (m^2 / 3), score = (3 * 8 - sum(y))^2 / (3 * 8^2), rapport = 2 * (l(t) - l(1 / 8))))      # H0 : 8 mois en moyenne

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population; n <- length(y); c0 <- log(mean(y)) - mean(log(y))      # la loi exponentielle suffit-elle ?
u <- as.list(trois(c0, n)); s <- sqrt(u$V); g <- function(v) u$R - ecart_lr(v, c0, n) - r
sortir("forme", c(valeur = u$k, ecart_type = s, wald = u$W, wald_log = u$Wl, wald_inverse = u$Wi, score = u$S, rapport = u$R, p_wald = proba(u$W), p_score = proba(u$S), p_rapport = proba(u$R), wald_bas = u$k - 1.96 * s, wald_haut = u$k + 1.96 * s, rapport_bas = couper(g, 1, u$k), rapport_haut = couper(g, u$k, 50)))
vuong <- function(y) {                                               # lognormale contre gamma : deux lois non emboîtées, (3.7)
  z <- log(y); m <- mean(y); k <- forme(log(m) - mean(z)); D <- dlnorm(y, mean(z), sqrt(mean((z - mean(z))^2)), log = TRUE) - dgamma(y, k, k / m, log = TRUE); v <- sqrt(length(y)) * mean(D) / sqrt(mean((D - mean(D))^2)); c(ecart = sum(D), plus_grand = max(D), statistique = v, p = proba(v^2))
}
sortir("vuong", vuong(y)); sortir("vuong_sans", vuong(y[y < max(y)]))      # la seconde ligne retire Tipaza

d <- read.csv("../donnees/epargne.csv"); y <- d$eligible; X0 <- cbind(1, d$revenu / 10, (d$revenu / 10)^2, d$age / 10, (d$age / 10)^2)      # logit : l'employeur propose-t-il un plan d'épargne ?
logit <- function(X) { t <- rep(0, ncol(X)); for (i in 1:50) { p <- drop(plogis(X %*% t)); I <- crossprod(X, X * (p * (1 - p))); pas <- drop(solve(I, crossprod(X, y - p))); t <- t + pas; if (max(abs(pas)) < 1e-13) break }; v <- drop(X %*% t); list(t = unname(t), V = solve(I), l = sum(y * v - log1p(exp(v))), p = plogis(v)) }
m0 <- logit(X0); p0 <- m0$p
for (nom in c("couple", "taille", "deux")) {
  X <- cbind(X0, as.matrix(d[, list(couple = "marie", taille = "taille", deux = c("marie", "taille"))[[nom]], drop = FALSE])); q <- ncol(X) - 5; m1 <- logit(X); j <- 5 + seq_len(q); s <- crossprod(X, y - p0); I <- crossprod(X, X * (p0 * (1 - p0))); R <- 2 * (m1$l - m0$l)
  sortir(paste0("logit_", nom), c(wald = sum(m1$t[j] * solve(m1$V[j, j, drop = FALSE], m1$t[j])), score = sum(s * solve(I, s)), rapport = R, p_rapport = proba(R, q)))
}
for (j in 6:7) sortir(paste0("logit_deux_", c("couple", "taille")[j - 5]), c(valeur = m1$t[j], ecart_type = sqrt(m1$V[j, j]), wald = m1$t[j]^2 / m1$V[j, j], cote = 100 * (exp(m1$t[j]) - 1)))

T <- 5000                                                            # simulation : H0 vraie (exponentielle), puis fausse (gamma de forme 2)
for (h in 1:2) for (n in if (h == 1) c(10, 50, 200) else c(10, 50)) {
  F <- replicate(T, { x <- numeric(n); for (i in 1:n) for (j in 1:h) x[i] <- x[i] - log(u01()); trois(log(mean(x)) - mean(log(x)), n)[c("W", "Wl", "S", "R")] })
  f <- 100 * rowMeans(F > 1.96^2); sortir(paste0(c("niveau_", "puissance_")[h], n), c(wald = f[[1]], wald_log = f[[2]], score = f[[3]], rapport = f[[4]])); if (h == 1) sortir(paste0("seuil_", n), c(wald = sort(F[1, ])[4751], rapport = sort(F[4, ])[4751]))
}
