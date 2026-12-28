# Cointégration, méthode d'Engle et Granger, équations (5.1) à (5.10) : deux séries à la main, Brent et WTI, puis monnaie, prix et pétrole en Algérie, et quatre simulations, R de base

g0 <- 20270505; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
normales <- function(n) { v <- matrix(vapply(seq_len(2 * ceiling(n / 2)), function(i) u01(), 0), 2); a <- sqrt(-2 * log(v[1, ])); c(a * cos(2 * pi * v[2, ]), a * sin(2 * pi * v[2, ]))[1:n] }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))
carres <- function(X, y) { I <- solve(crossprod(X)); b <- drop(I %*% crossprod(X, y)); list(b = b, e = drop(y - X %*% b), I = I) }
fixes <- function(n, k) cbind(rep(1, n), 1:n - (n + 1) / 2)[, seq_len(k), drop = FALSE]      # rien, constante, constante et tendance
passe <- function(d, m, p) sapply(seq_len(p), function(i) d[(m + 1 - i):(length(d) - i)])
adf <- function(y, k, p, m = p) {                                    # (5.5) : p variations passées ; m : première date commune, pour comparer les p
  d <- diff(y); n <- length(d); X <- cbind(y[(m + 1):n], fixes(n - m, k)); if (p) X <- cbind(X, passe(d, m, p)); r <- carres(X, d[(m + 1):n]); N <- nrow(X); q <- ncol(X); s <- sum(r$e^2)
  list(rho = r$b[1], t = r$b[1] / sqrt(s / (N - q) * r$I[1, 1]), bic = N * log(s / N) + q * log(N))
}
choisir <- function(y, k, P) which.min(sapply(0:P, function(p) adf(y, k, p, P)$bic)) - 1
corde <- function(y, X, k = 1) {                                     # (5.3) : première étape, la relation de long terme
  r <- carres(unname(cbind(fixes(length(y), k), X)), y); n <- length(y); z <- r$e; list(b = r$b[-seq_len(k)], z = z, r2 = 1 - sum(z^2) / sum((y - mean(y))^2), t = r$b[k + 1] / sqrt(sum(z^2) / (n - length(r$b)) * r$I[k + 1, k + 1]))
}
SURFACE <- list("11" = c(-2.86154, -2.8903, -4.234, -40.04), "12" = c(-3.41049, -4.3904, -9.036, -45.374), "21" = c(-3.33613, -6.1101, -6.823, 0), "22" = c(-3.78057, -9.5106, -12.074, 0), "31" = c(-3.74066, -8.5632, -10.852, 27.982), "32" = c(-4.1189, -11.8922, -19.031, 77.332))
seuil <- function(N, k, n) sum(SURFACE[[paste0(N, k)]] / (n - 1)^(0:3))      # (5.6) : seuil à 5 % de MacKinnon, N séries
ecm <- function(y, x, z, p = 1) {                                    # (5.7) : que fait chaque série quand la corde est tendue ?
  dy <- diff(y); dx <- diff(x); n <- length(dy); X <- cbind(z[(p + 1):n], 1, passe(dy, p, p), passe(dx, p, p)); f <- function(d) { r <- carres(X, d[(p + 1):n]); c(r$b[1], r$b[1] / sqrt(sum(r$e^2) / (nrow(X) - ncol(X)) * r$I[1, 1])) }; list(y = f(dy), x = f(dx))
}
dols <- function(y, x, q = 2) {                                      # (5.10) : variations passées, présentes et futures de x ; écart-type de Newey et West
  d <- diff(x); n <- length(y); t <- (q + 2):(n - q); X <- cbind(x[t], 1, sapply(-q:q, function(j) d[t - 1 + j])); r <- carres(X, y[t]); s <- drop(X %*% r$I[, 1]) * r$e; N <- length(t); L <- floor(N^(1 / 3) + 1e-9)
  c(r$b[1], sqrt((sum(s^2) + 2 * sum(sapply(1:L, function(l) (1 - l / (L + 1)) * sum(s[(l + 1):N] * s[1:(N - l)])))) * N / (N - ncol(X))))
}
demi <- function(r, b) log(0.5) / log(1 + r$y[1] - b * r$x[1])       # (5.8) : temps pour perdre la moitié de l'écart

x <- c(1, 2, 4, 3, 5, 7, 6, 8); y <- c(3, 4, 7, 5, 10, 14, 13, 16); c_ <- corde(y, x); a <- adf(c_$z, 0, 0); sortir("main", c(beta = c_$b, rho = a$rho, t = a$t, r2 = c_$r2))      # huit dates, à la main
A <- matrix(c(0.6, 0.4, 0.5, 0.5), 2); l <- sort(eigen(A)$values); sortir("matrice", c(petite = l[1], grande = l[2], a1 = A[1, 1] - 1, a2 = A[2, 1], b2 = A[1, 2] / (A[1, 1] - 1)))      # (5.9)

d <- read.csv("../donnees/petroles.csv"); B <- log(d$brent); W <- log(d$wti); an <- d$annee      # Brent et WTI, par mois
etude <- function(nom, y, X, k, P = 6) {                             # la méthode en deux étapes, avec p choisi par le BIC, puis 1 et 4, et le résultat le plus net
  c <- corde(y, X, k); p <- choisir(c$z, 0, P); sortir(nom, c(beta = c$b[1], r2 = c$r2, t_naif = c$t, retards = p, t = adf(c$z, 0, p)$t, t1 = adf(c$z, 0, 1)$t, t4 = adf(c$z, 0, 4)$t, seuil = seuil(1 + NCOL(X), k, length(y)), plus_net = min(sapply(0:P, function(i) adf(c$z, 0, i)$t)))); invisible(c)
}
seule <- function(nom, y, k) sortir(paste0("seule_", nom), c(niveau = adf(y, k, choisir(y, k, 6))$t, seuil = seuil(1, k, length(y)), hausse = adf(diff(y), 1, choisir(diff(y), 1, 6))$t))
seule("brent", B, 1); seule("wti", W, 1)
partie <- list(tout = an > 0, avant_2011 = an < 2011, depuis_2011 = an >= 2011)
for (a in names(partie)) { g <- partie[[a]]; c_ <- etude(paste0("petroles_", a), B[g], W[g], 1); r <- ecm(B[g], W[g], c_$z); b <- dols(B[g], W[g]); sortir(paste0("petroles_", a), c(n = sum(g), brent = r$y[1], t_brent = r$y[2], wti = r$x[1], t_wti = r$x[2], demi_vie = demi(r, c_$b), dols = b[1], ecart = b[2])) }
etude("petroles_inverse", W, B, 1)
z <- 100 * corde(B, W)$z; j <- which.max(z); sortir("ecart", c(type = sqrt(mean((z - mean(z))^2)), max = z[j], max_annee = an[j], max_mois = d$mois[j], dernier = z[length(z)], douze = adf(z, 0, 12)$t))

d <- read.csv("../donnees/algerie_petrole.csv"); q3 <- function(v) matrix(v, 3); P_ <- log(colMeans(q3(d$brent))); M <- log(q3(d$m2)[3, ]); C <- log(colMeans(q3(d$ipc)))      # Algérie, par trimestre
seule("petrole", P_, 1); seule("monnaie", M, 2); seule("prix", C, 2)
for (k in 1:2) { a <- c("constante", "tendance")[k]; etude(paste0("monnaie_prix_", a), M, C, k); etude(paste0("prix_monnaie_", a), C, M, k); etude(paste0("monnaie_petrole_", a), M, P_, k); etude(paste0("prix_petrole_", a), C, P_, k); etude(paste0("les_trois_", a), M, cbind(C, P_), k) }

for (n in c(92, 475)) {                                              # deux marches sans aucun lien : lois et faux liens
  m <- if (n == 92) 5000 else 2000; S <- replicate(m, { w <- apply(matrix(normales(2 * n), ncol = 2, byrow = TRUE), 2, cumsum); c <- corde(w[, 1], w[, 2]); c(adf(c$z, 0, 0)$t, c$r2, abs(c$t)) })
  sortir(paste0("sans_lien_", n), c(seuil = sort(S[1, ])[m / 20], mackinnon = seuil(2, 1, n), faux_student = 100 * mean(S[3, ] > 1.96), r2 = mean(S[2, ]), faux_df = 100 * mean(S[1, ] < seuil(1, 1, n)), faux_eg = 100 * mean(S[1, ] < seuil(2, 1, n))))
}
memoire <- function(z, l) { for (t in 2:length(z)) z[t] <- z[t] + l * z[t - 1]; z }
for (n in c(92, 475)) for (l in c(0.95, 0.9, 0.8, 0.6)) {            # une vraie corde, plus ou moins molle : la voit-on ?
  h <- replicate(500, { v <- matrix(normales(2 * n), ncol = 2, byrow = TRUE); w <- cumsum(v[, 1]); adf(corde(w + memoire(v[, 2], l), w)$z, 0, 0)$t < seuil(2, 1, n) }); sortir(paste("puissance", n, l, sep = "_"), c(trouve = 100 * mean(h)))
}
for (n in c(50, 100, 200, 400)) {                                    # la pente de long terme : vitesse, et intervalles
  S <- replicate(1000, { v <- matrix(normales(2 * n), ncol = 2, byrow = TRUE); w <- cumsum(v[, 1]); z <- memoire(0.5 * v[, 1] + sqrt(0.75) * v[, 2], 0.5); c <- corde(w + z, w); b <- dols(w + z, w); e <- c$b - 1; c(e, abs(e / (c$b / c$t)) < 1.96, b[1] - 1, abs(b[1] - 1) < 1.96 * b[2]) })
  sortir(paste0("pente_", n), c(erreur = sqrt(mean(S[1, ]^2)), moyenne = mean(S[1, ]), couverture = 100 * mean(S[2, ]), dols_erreur = sqrt(mean(S[3, ]^2)), dols_moyenne = mean(S[3, ]), dols_couverture = 100 * mean(S[4, ])))
}
