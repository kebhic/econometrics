# M-estimation, équations (1.1) à (1.10) : cinq nombres, Newton, 48 wilayas, plan d'épargne, influence et simulation, R de base

g0 <- 20270411; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
m_estimer <- function(score, t) {                                    # score(t) donne psi, une ligne par observation, et la courbure A
  for (k in 1:200) { s <- score(t); pas <- solve(s$A, colMeans(s$psi)); t <- t + pas; if (max(abs(pas)) < 1e-12 * (1 + max(abs(t)))) break }      # (1.9) : méthode de Newton
  s <- score(t); I <- solve(s$A); n <- nrow(s$psi); V <- I %*% (crossprod(s$psi) / n) %*% t(I) / n; list(t = as.vector(t), se = sqrt(diag(V)))      # (1.8) : écart-type sandwich
}
lineaire <- function(y, X) function(t) list(psi = X * as.vector(y - X %*% t), A = crossprod(X) / length(y))                          # moindres carrés
huber <- function(y, X, c) function(t) { u <- as.vector(y - X %*% t); list(psi = X * pmin(pmax(u, -c), c), A = crossprod(X, X * (abs(u) < c)) / length(y)) }      # (1.4)
logit <- function(y, X) function(t) { p <- as.vector(1 / (1 + exp(-X %*% t))); list(psi = X * (y - p), A = crossprod(X, X * (p * (1 - p))) / length(y)) }
rapport <- function(y, x) function(t) list(psi = cbind(y - t[1] * x), A = matrix(mean(x)))
disperse <- function(y) function(t) list(psi = cbind(y - t[1], (y - t[1])^2 - t[2]^2), A = rbind(c(1, 0), c(2 * mean(y - t[1]), 2 * t[2])))      # moyenne et écart-type ensemble
ecart <- function(y) sqrt(mean((y - mean(y))^2)); largeur <- function(u) median(abs(u - median(u))) / 0.6745                       # écart-type résistant aux valeurs extrêmes
mediane <- function(y) { m <- median(y); h <- 0.9 * min(ecart(y), largeur(y)) * length(y)^-0.2; f <- mean(exp(-0.5 * ((y - m) / h)^2)) / (h * sqrt(2 * pi)); c(m, 1 / (2 * f * sqrt(length(y)))) }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(1, 2, 3, 4, 20); un <- matrix(1, 5); a <- m_estimer(lineaire(y, un), 0); h <- m_estimer(huber(y, un, 3), 3); sortir("main", c(moyenne = a$t, ecart_moyenne = a$se, mediane = median(y), huber = h$t, ecart_huber = h$se))      # cinq nombres
for (d in c(1, 1.2)) { t <- d; for (k in 1:3) { t <- t - sinh(2 * t) / 2; sortir(sprintf("newton_%g", d), setNames(t, paste0("etape_", k))) } }      # Newton sur la perte log cosh : le départ compte

d <- read.csv("../donnees/wilayas.csv"); y <- 1000 * d$creations / d$population; n <- length(y); un <- matrix(1, n); c0 <- 1.345 * largeur(y)      # entreprises créées en 2021 pour 1 000 habitants
a <- m_estimer(lineaire(y, un), 0); h <- m_estimer(huber(y, un, c0), median(y)); r <- m_estimer(rapport(1000 * d$creations, d$population), 0); q <- mediane(y); e <- m_estimer(disperse(y), c(0.7, 0.4))
sortir("wilayas", c(moyenne = a$t, ecart_moyenne = a$se, mediane = q[1], ecart_mediane = q[2], c = c0, huber = h$t, ecart_huber = h$se, coupees = sum(abs(y - h$t) >= c0), pays = r$t, ecart_pays = r$se, dispersion = e$t[2], ecart_dispersion = e$se[2]))
i <- which.max(y); z <- y[-i]; s <- huber(y, un, c0)(h$t)            # (1.10) : retirer la wilaya la plus haute
sortir("sans_max", c(valeur = y[i], moyenne = mean(z), mediane = median(z), huber = m_estimer(huber(z, un[-1, , drop = FALSE], c0), median(z))$t, influence_moyenne = -(y[i] - a$t) / (n - 1), influence_huber = -s$psi[i, 1] / s$A[1, 1] / (n - 1)))

d <- read.csv("../donnees/epargne.csv"); y <- d$patrimoine; n <- length(y); un <- matrix(1, n); a <- m_estimer(lineaire(y, un), 0); q <- mediane(y); sortir("epargne", c(moyenne = a$t, ecart_moyenne = a$se, mediane = q[1], ecart_mediane = q[2], nuls = 100 * mean(y == 0)))
for (c in c(1, 10, 100, 1000)) { h <- m_estimer(huber(y, un, c), q[1]); sortir(sprintf("epargne_huber_%d", as.integer(c)), c(valeur = h$t, ecart_type = h$se)) }
X <- cbind(1, d$eligible, d$revenu / 10, d$revenu^2 / 1000, d$age / 10, d$age^2 / 100, d$marie, d$taille); a <- m_estimer(lineaire(y, X), rep(0, 8)); c0 <- 1.345 * largeur(as.vector(y - X %*% a$t)); h <- m_estimer(huber(y, X, c0), a$t)      # à revenu, âge et famille donnés
l <- m_estimer(logit(1 * (y > 0), X), rep(0, 8)); sortir("eligible", c(moindres_carres = a$t[2], ecart_carres = a$se[2], c = c0, huber = h$t[2], ecart_huber = h$se[2], logit = l$t[2], ecart_logit = l$se[2]))

for (nom in c("normale", "melange")) for (n in c(25, 100, 400)) {    # simulation : loi normale, puis une observation sur dix cinq fois plus dispersée
  part <- if (nom == "normale") 0 else 0.1; un <- matrix(1, n)
  T <- replicate(2000, { y <- replicate(n, { k <- if (u01() < part) 5 else 1; k * normale() }); h <- m_estimer(huber(y, un, 1.345), median(y)); m <- mean(y); c(m, median(y), h$t, abs(m) < 1.96 * ecart(y) / sqrt(n), abs(h$t) < 1.96 * h$se) })
  sortir(paste0("sim_", nom, "_", n), c(moyenne = sqrt(n * mean(T[1, ]^2)), mediane = sqrt(n * mean(T[2, ]^2)), huber = sqrt(n * mean(T[3, ]^2)), couverture_moyenne = 100 * mean(T[4, ]), couverture_huber = 100 * mean(T[5, ])))
}
