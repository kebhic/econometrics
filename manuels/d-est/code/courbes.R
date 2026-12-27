# Moindres carrés non linéaires, équations (6.1) à (6.9) : deux points, courbe d'Engel, fonction de production CES, durée d'un cycle et simulation, R de base

g0 <- 20270416; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(replicate(n, u01()), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ])) }
ajuster <- function(f, y, t, finir = 60) {                                     # f(t) rend la courbe m et ses dérivées M ; pas amortis (6.6), puis Gauss-Newton (6.5)
  l <- 1e-3; q <- f(t); u <- y - q$m; S <- sum(u^2)
  for (i in 1:500) {
    A <- crossprod(q$M); pas <- drop(solve(A + l * diag(diag(A), length(t)), crossprod(q$M, u))); q1 <- f(t + pas); u1 <- y - q1$m; S1 <- sum(u1^2)
    if (is.finite(S1) && S1 < S) { t <- t + pas; q <- q1; u <- u1; S <- S1; l <- l / 10; if (all(abs(pas) < 1e-7 * (1 + abs(t)))) break } else if (l > 1e12) break else l <- l * 10
  }
  for (i in seq_len(finir)) { q <- f(t); u <- y - q$m; t <- t + drop(solve(crossprod(q$M), crossprod(q$M, u))) }
  q <- f(t); u <- y - q$m; I <- solve(crossprod(q$M)); e <- function(V) unname(sqrt(diag(V))); list(t = unname(t), S = sum(u^2), e = e(I * sum(u^2) / (length(y) - length(t))), r = e(I %*% crossprod(q$M * u) %*% I), I = I)      # (6.4)
}
puissance <- function(x) function(t) { p <- x^t[2]; list(m = t[1] * p, M = cbind(p, t[1] * p * log(x))) }
mco <- function(y, X) { b <- drop(solve(crossprod(X), crossprod(X, y))); list(b = unname(b), S = sum((y - X %*% b)^2)) }
couper <- function(f, a, b) { for (i in 1:60) { c <- (a + b) / 2; if ((f(a) > 0) == (f(c) > 0)) a <- c else b <- c }; (a + b) / 2 }      # f change de signe entre a et b
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

x <- c(2, 4); y <- c(3, 8); t <- 1                                   # deux points, y = x^t : trois pas de Gauss-Newton à partir de 1
for (i in 0:3) { m <- x^t; u <- y - m; M <- m * log(x); sortir(paste0("main_", i), c(theta = t, somme = sum(u^2), pas = sum(M * u) / sum(M^2))); t <- t + sum(M * u) / sum(M^2) }
for (i in 1:100) { m <- x^t; M <- m * log(x); t <- t + sum(M * (y - m)) / sum(M^2) }
sortir("main", c(theta = t, somme = sum((y - x^t)^2), logarithme = sum(log(x) * log(y)) / sum(log(x)^2)))

d <- read.csv("../donnees/engel.csv"); x <- d$revenu / 1000; y <- d$alimentation      # 235 ménages : dépense alimentaire = a revenu^b
q <- ajuster(puissance(x), y, c(500, 1)); j <- x < max(x); sortir("engel", c(a = q$t[1], b = q$t[2], ecart_b = q$e[2], robuste_b = q$r[2], somme = q$S / 1e6, somme_droite = mco(y, cbind(1, x))$S / 1e6, log_b = mco(log(y), cbind(1, log(x)))$b[2], sans_riche = ajuster(puissance(x[j]), y[j], c(500, 1))$t[2]))

d <- read.csv("../donnees/production_2019.csv"); n <- nrow(d)        # 144 pays : fonction CES
ces <- function(k, rho = NULL) function(t) {                         # (6.8), en logarithme ; rho fixé si on le donne
  r <- if (is.null(rho)) t[3] else rho; p <- k^r; q <- t[2] * p + 1 - t[2]; list(m = t[1] + log(q) / r, M = cbind(1, (p - 1) / (r * q), if (is.null(rho)) t[2] * p * log(k) / (r * q) - log(q) / r^2))
}
for (nom in c("ces", "humain")) {
  L <- d$emploi * (if (nom == "ces") 1 else d$capital_humain); y <- log(d$pib / L); k <- d$capital / L; g <- exp(mean(log(k))); cd <- mco(y, cbind(1, log(k))); q <- ajuster(ces(k / g), y, c(mean(y), 0.5, 0.5)); r <- q$t[3]; f <- function(z) ajuster(ces(k / g, z), y, c(mean(y), q$t[2]))$S - q$S * (1 + 1.9769315^2 / (n - 3))      # intervalle (6.7)
  sortir(nom, c(cobb_douglas = cd$b[2], somme_cd = cd$S, delta = q$t[2], ecart_delta = q$e[2], rho = r, ecart_rho = q$e[3], robuste_rho = q$r[3], somme = q$S, F = (cd$S - q$S) / (q$S / (n - 3)), sigma = 1 / (1 - r), ecart_sigma = q$e[3] / (1 - r)^2, sigma_bas = 1 / (1 - couper(f, r - 0.81, r)), sigma_haut = 1 / (1 - couper(f, r, r + 0.81)), wald_bas = (1 - 1.9769315 * q$e[3] / (1 - r)) / (1 - r), wald_haut = (1 + 1.9769315 * q$e[3] / (1 - r)) / (1 - r), correlation = cov2cor(q$I)[1, 2]))
  q <- ajuster(ces(k), y, c(mean(y), 0.5, 0.5)); sortir(paste0(nom, "_brut"), c(delta = q$t[2], ecart_delta = q$e[2], rho = q$t[3], somme = q$S, correlation = cov2cor(q$I)[1, 2]))
}

T <- 1:80; y <- cos(2 * pi * T / 20) + 0.8 * normales(80)            # un cycle de 20 trimestres, observé 80 trimestres
base <- function(p) { a <- 2 * pi * T / p; cbind(1, cos(a), sin(a)) }
cycle <- function(t) { a <- 2 * pi * T / t[4]; B <- base(t[4]); list(m = drop(B %*% t[1:3]), M = cbind(B, (t[2] * sin(a) - t[3] * cos(a)) * a / t[4])) }
P <- (80:800) / 10; S <- sapply(P, function(p) mco(y, base(p))$S); i <- 2:(length(P) - 1); sortir("cycle", c(minima = sum(S[i] < S[i - 1] & S[i] < S[i + 1]), meilleur = P[which.min(S)], somme_meilleur = min(S), somme_constante = sum((y - mean(y))^2)))      # concentration : la somme selon la durée seule
pente <- function(p) { q <- cycle(c(mco(y, base(p))$b, p)); sum(q$M[, 4] * (y - q$m)) }      # nulle au fond d'une vallée
for (p in c(10, 14, 18, 24, 30, 45)) { t <- ajuster(cycle, y, c(mco(y, base(p))$b, p), 0)$t[4]; t <- couper(pente, t - 0.3, t + 0.3); sortir(paste0("depart_", p), c(duree = t, somme = mco(y, base(t))$S)) }

for (monde in c("ajoutee", "multipliee")) for (n in c(20, 100)) {    # simulation : y = 2 x^0,8, avec une erreur ajoutée ou multipliée
  F <- replicate(2000, {
    x <- 0.5 + 3.5 * replicate(n, u01()); e <- normales(n); y <- if (monde == "ajoutee") pmax(2 * x^0.8 + 0.3 * e, 0.01) else 2 * x^0.8 * exp(0.3 * e); r <- ajuster(puissance(x), y, c(1, 1)); b <- mco(log(y), cbind(1, log(x)))$b[2]; q <- if (n == 20) 2.1009220 else 1.9844675; h <- r$t[2] - 0.8; c(r$t[2], h^2, abs(h) < q * r$e[2], abs(h) < q * r$r[2], b, (b - 0.8)^2)
  })
  f <- rowMeans(F); sortir(paste0(monde, "_", n), c(courbe = f[1], erreur_courbe = sqrt(f[2]), couverture = 100 * f[3], couverture_robuste = 100 * f[4], logarithme = f[5], erreur_logarithme = sqrt(f[6])))
}
