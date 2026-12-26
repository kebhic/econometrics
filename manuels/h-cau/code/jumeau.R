# Contrôle synthétique, équations (8.1) à (8.9) : poids positifs, essais à blanc, tabac en Californie, choc pétrolier de 1986 en Algérie, surajustement, R de base

g0 <- 20270408; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
poids <- function(y, X) {                                            # (8.4) et (8.5) : on ajoute un donneur à la fois, on retire ceux dont le poids devient négatif
  M <- crossprod(X - y); J <- ncol(X); w <- numeric(J); P <- which.min(diag(M)); w[P] <- 1; tol <- 1e-10 * sum(diag(M)) / J
  for (k in 1:500) {
    r <- as.vector(M %*% w); r <- r - sum(w * r); r[P] <- 0; j <- which.min(r); if (r[j] > -tol || length(P) >= length(y)) break
    P <- c(P, j); repeat {
      s <- solve(M[P, P], rep(1, length(P))); s <- s / sum(s); if (min(s) > 1e-12) { w[] <- 0; w[P] <- s; break }
      o <- w[P]; i <- s <= 1e-12; v <- o + min(o[i] / (o[i] - s[i])) * (s - o); g <- v > 1e-12; P <- P[g]; w[] <- 0; w[P] <- v[g]
    }
  }
  w
}
ecart <- function(Y, i, D, avant, cst = FALSE) {                     # écart entre l'unité i et son jumeau, construit avec les donneurs D sur les dates d'avant ; cst : (8.6)
  y <- Y[, i]; X <- Y[, D, drop = FALSE]; m <- colMeans(X[avant, , drop = FALSE]) * cst; k <- mean(y[avant]) * cst; X <- sweep(X, 2, m); w <- poids(y[avant] - k, X[avant, , drop = FALSE]); list(w = w, e = as.vector(y - k - X %*% w))
}
rmc <- function(e) sqrt(mean(e^2))
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(10, 12, 11); A <- c(8, 9, 12); B <- c(14, 18, 21); a <- (A - y)[1:2]; b <- (B - y)[1:2]; w <- -sum(b * (a - b)) / sum((a - b)^2)                                                    # deux donneurs, deux dates avant, une après
sortir("main", c(poids_a = w, poids_b = 1 - w, jumeau = w * A[3] + (1 - w) * B[3], effet = y[3] - w * A[3] - (1 - w) * B[3], double_difference = (11 - 11) - (16.5 - (8 + 9 + 14 + 18) / 4)))

etude <- function(nom, Y, an, i, t0, faux, sel) {                    # effet, essais à blanc dans l'espace et dans le temps, un donneur en moins
  n <- ncol(Y); D <- setdiff(1:n, i); av <- an <= t0; q <- ecart(Y, i, D, av); w <- q$w; e <- q$e; f <- ecart(Y, i, D, av, TRUE)$e; R <- sapply(1:n, function(k) { z <- ecart(Y, k, setdiff(D, k), av)$e; rmc(z[!av]) / rmc(z[av]) })     # (8.7) et (8.8)
  dd <- Y[, i] - rowMeans(Y[, D]); s <- sapply(which(w > 0.01), function(k) mean(ecart(Y, i, D[-k], av)$e[!av])); z <- ecart(Y, i, D, an <= faux)$e
  sortir(nom, c(donneurs = length(D), poids_utiles = sum(w > 1e-9), erreur_avant = rmc(e[av]), effet_moyen = mean(e[!av]), effet_final = tail(e, 1), effet_constante = mean(f[!av]), final_constante = tail(f, 1), double_difference = mean(dd[!av]) - mean(dd[av]), rapport = R[i], rang = sum(R >= R[i]), p = sum(R >= R[i]) / n, sans_un_min = min(s), sans_un_max = max(s), faux_essai = mean(z[an > faux & av]), faux_essai_final = tail(z[av], 1)))
  for (k in sel) if (w[k] > 1e-9) sortir(paste0(nom, "_poids"), setNames(w[k], k)); e
}
d <- read.csv("../donnees/tabac.csv"); an <- 1970:2000; Y <- matrix(d$paquets, 31); e <- etude("tabac", Y, an, which(unique(d$etat) == "Californie"), 1988, 1980, 1:38)                 # cigarettes, 39 États américains
for (a in c(1989, 1994, 2000)) sortir("tabac", setNames(e[an == a], paste0("ecart_", a)))
d <- read.csv("../donnees/pib_algerie.csv"); an <- 1970:1991; G <- d$groupe[d$annee == 1970]; Y <- log(matrix(d$pib, 22)); e <- etude("algerie", Y[, G %in% c("algerie", "grand")], an, 1, 1985, 1979, 1:21)            # PIB par habitant, Algérie et donneurs
for (a in 1986:1991) sortir("algerie", setNames(e[an == a], paste0("ecart_", a)))
e <- etude("large", Y, an, 1, 1985, 1979, 1:32); K <- abs(Y[16, ] - Y[16, 1]) < log(2)                                                 # autres listes : revenu de 1985 entre la moitié et le double
e <- etude("etroite", Y[, K], an, 1, 1985, 1979, 1:(sum(K) - 1)); K <- K & G %in% c("algerie", "grand"); e <- etude("stricte", Y[, K], an, 1, 1985, 1979, 1:(sum(K) - 1))

J <- 20                                                              # aucun effet : un facteur commun (8.3), 20 donneurs, 5 dates après
for (T0 in c(4, 12, 40)) {
  Q <- replicate(300, {
    m <- replicate(J + 1, 1 + 0.5 * normale()); L <- 0; Y <- matrix(0, T0 + 5, J + 1); for (t in 1:(T0 + 5)) { L <- L + normale(); Y[t, ] <- L * m + replicate(J + 1, normale()) }
    av <- 1:(T0 + 5) <= T0; e <- ecart(Y, 1, 2:(J + 1), av)$e; z <- Y[, 1] - rowMeans(Y[, -1]); z <- z - mean(z[av]); c(avant = rmc(e[av]), apres = rmc(e[!av]), dd_avant = rmc(z[av]), dd_apres = rmc(z[!av]))
  })
  sortir(paste0("sim_", T0), rowMeans(Q))
}
