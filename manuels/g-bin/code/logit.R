# Logit et probit, équations (2.1) à (2.9) : maximum de vraisemblance par la méthode de Newton, rapports de cotes, tests, séparation, simulations, R de base
courbe <- function(z, loi) if (loi == "logit") list(p = plogis(z), q = plogis(-z), f = dlogis(z)) else list(p = pnorm(z), q = pnorm(-z), f = dnorm(z))             # probabilité, probabilité du non, pente de la courbe : (2.2) et (2.3)
estime <- function(y, X, loi = "logit") {                            # Newton (2.8) ; rend les coefficients, les écarts-types, la log-vraisemblance, les probabilités, l'effet moyen
  b <- numeric(ncol(X))
  for (k in 1:100) { m <- courbe(drop(X %*% b), loi); pas <- drop(solve(crossprod(X * (m$f^2 / (m$p * m$q)), X), crossprod(X, m$f * (y - m$p) / (m$p * m$q)))); b <- b + pas; if (max(abs(pas)) < 1e-11) break }
  m <- courbe(drop(X %*% b), loi); V <- solve(crossprod(X * (m$f^2 / (m$p * m$q)), X)); list(b = b, e = sqrt(diag(V)), v = sum(log(ifelse(y == 1, m$p, m$q))), p = m$p, m = mean(m$f) * b)
}
nulle <- function(y) { p <- mean(y); length(y) * (p * log(p) + (1 - p) * log(1 - p)) }                                              # log-vraisemblance avec la seule constante

R <- list(); x <- rep(0:1, c(20, 10)); y <- rep(c(1, 0, 1, 0), c(16, 4, 5, 5)); m <- estime(y, cbind(1, x)); q <- estime(y, cbind(1, x), "probit")$b            # calcul à la main : vingt femmes sans jeune enfant, dix avec
R$main <- c(constante = m$b[[1]], pente = m$b[[2]], ecart_type = m$e[[2]], rapport_cotes = exp(m$b[[2]]), LR = 2 * (m$v - nulle(y)), probit_constante = q[[1]], probit_pente = q[[2]])

d <- read.csv("../donnees/activite.csv"); y <- d$activite; X <- as.matrix(cbind(constante = 1, d[, -1], experience2 = d$experience^2)); l <- estime(y, X); p <- estime(y, X, "probit")                                # activité de 753 femmes mariées, 1975
R$logit <- setNames(l$b, colnames(X)); R$ecart <- setNames(l$e, colnames(X)); R$probit <- setNames(p$b, colnames(X))
R$activite <- c(vrais_logit = l$v, vrais_probit = p$v, vrais_nulle = nulle(y), LR = 2 * (l$v - nulle(y)), ecart_max = max(abs(l$p - p$p)), minimum = min(l$p), maximum = max(l$p), effet_logit = l$m[[2]], effet_probit = p$m[[2]])

d <- read.csv("../donnees/credit.csv"); y <- d$refus; x <- d$charges; m <- estime(y, cbind(1, x)); bornes <- c(0, 0.2, 0.3, 0.4, 0.5, 9)                       # 2 380 demandes de crédit, Boston, 1990
G <- sapply(1:5, function(j) x >= bornes[j] & x < bornes[j + 1])
R$credit <- c(constante = m$b[[1]], pente = m$b[[2]], ecart_type = m$e[[2]], probit_pente = estime(y, cbind(1, x), "probit")$b[[2]], effet_moyen = m$m[[2]], moitie = -m$b[[1]] / m$b[[2]], maximum = max(m$p), vrais = m$v, setNames(apply(G, 2, function(g) mean(m$p[g])), paste0("prevue_", 1:5)))
R$credit["LR_forme"] <- 2 * (estime(y, cbind(G * 1, x))$v - m$v)     # la courbe suffit-elle ? on ajoute quatre indicatrices de tranche (2.9)

h0 <- 20270302; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
tirage <- function(n, loi) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- if (loi == "normale") sqrt(-2 * log(a)) * cos(2 * pi * u()) else -log(a) - 1 }; e }   # normale centrée réduite, ou exponentielle moins un
for (s in list(list("petit", 50, 0, 1, "normale"), list("petit_fort", 30, 0, 3, "normale"), list("grand", 500, 0, 1, "normale"), list("asymetrique_rare", 500, -3.5, 1, "asymetrique"))) {                         # 500 échantillons ; la vraie courbe est un logit
  n <- s[[2]]; c0 <- s[[4]]
  D <- replicate(500, {
    x <- tirage(n, s[[5]]); t <- numeric(n); for (i in 1:n) t[i] <- u(); y <- (t < 1 / (1 + exp(-s[[3]] - c0 * x))) * 1
    if (min(y) == max(y) || max(x[y == 0]) < min(x[y == 1]) || max(x[y == 1]) < min(x[y == 0])) c(NA, NA, NA) else { m <- estime(y, cbind(1, x)); c(m$b[[2]], m$e[[2]], m$m[[2]]) }                               # séparation : le maximum n'existe pas
  })
  g <- !is.na(D[1, ]); D <- D[, g]; R[[paste0("sim_", s[[1]])]] <- c(separation = mean(!g), pente = mean(D[1, ]), mediane = median(D[1, ]), couverture = mean(abs(D[1, ] - c0) < 1.96 * D[2, ]), effet_moyen = mean(D[3, ]))
}
for (k in names(R)) cat(sprintf("%-34s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
