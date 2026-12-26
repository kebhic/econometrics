# Probit multinomial et logit mixte, équations (6.1) à (6.9) : simulateur GHK, suites de Halton, vraisemblance simulée, goûts de chaque personne, simulations, R de base

halton <- function(p, n) {                                           # n termes de la suite de Halton de base p, après les 50 premiers
  i <- 51:(n + 50); f <- 1; x <- rep(0, n); while (any(i > 0)) { f <- f / p; x <- x + f * (i %% p); i <- i %/% p }; x
}
sommet <- function(fonction, t, h = 1e-4) {                          # maximum par la méthode de Newton ; fonction rend la valeur et le score ; dérivée seconde par différences du score
  k <- length(t); courbure <- function(t) sapply(1:k, function(j) { e <- replace(rep(0, k), j, h); (fonction(t + e)$g - fonction(t - e)$g) / (2 * h) }); o <- fonction(t)
  for (i in 1:100) {
    H <- courbure(t); pas <- drop(solve(H + t(H), -2 * o$g)); a <- 1; if (sum(pas * o$g) < 0) pas <- o$g / max(abs(o$g)) / 5                             # le sommet n'est pas dans cette direction : on suit la pente
    repeat { u <- t + a * pas; m <- fonction(u); if (m$l >= o$l - 1e-9 || a < 1e-8) break; a <- a / 2 }
    t <- u; o <- m; if (max(abs(a * pas)) < 1e-9) break
  }
  H <- courbure(t); list(t = t, V = solve(-(H + t(H)) / 2), l = o$l)
}
ghk <- function(v, S, u) {                                           # probabilité (6.6) que le premier choix gagne ; v : utilités, le choix étudié en premier ; S : covariances ; u : une liste de tirages, un tableau par étape
  J <- ncol(v); D <- cbind(-1, diag(J - 1)); C <- t(chol(D %*% S %*% t(D))); a <- -v %*% t(D); P <- 1; e <- list()
  for (m in 1:(J - 1)) { s <- a[, m]; if (m > 1) for (q in 1:(m - 1)) s <- s - C[m, q] * e[[q]]; F <- pnorm(s / C[m, m]); if (m == 1) F <- matrix(F, nrow(v), ncol(u[[1]])); P <- P * F; if (m < J - 1) e[[m]] <- qnorm(F * u[[m]]) }
  rowMeans(P)
}
panel <- function(y, X, g, Z) {                                      # vraisemblance simulée (6.7) ; X : écarts entre A et B ; g : personne ; Z : une liste de tirages, un tableau par variable ; le premier coefficient est fixe
  k <- ncol(X); s <- 2 * y - 1; Zg <- lapply(Z, function(z) z[g, , drop = FALSE])
  function(t, tout = FALSE) {
    v <- drop(X %*% t[1:k]); for (j in seq_along(Z)) v <- v + t[k + j] * X[, j + 1] * Zg[[j]]; v <- s * v; L <- rowsum(plogis(v, log.p = TRUE), g); m <- apply(L, 1, max); w <- exp(L - m); q <- rowMeans(w); w <- w / rowSums(w)
    e <- s * plogis(-v) * w[g, , drop = FALSE]; G <- cbind(rowsum(rowSums(e) * X, g), sapply(seq_along(Z), function(j) rowsum(rowSums(e * Zg[[j]]) * X[, j + 1], g))); l <- sum(log(q) + m); if (tout) list(l = l, G = G, w = w) else list(l = l, g = unname(colSums(G)))
  }
}
tirages <- function(n, R, k) lapply(c(2, 3, 5)[1:k], function(p) matrix(qnorm(halton(p, n * R)), n, R, byrow = TRUE))
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

S <- diag(3); S[2, 3] <- S[3, 2] <- 0.5; z <- matrix(0, 1, 3); un <- function(u) ghk(z, S, list(matrix(u, 1)))                                               # calcul à la main : une voiture, deux bus de corrélation 0,5
sortir("main", c(tirage_1 = un(0.4), tirage_2 = un(0.8), moyenne = un(c(0.4, 0.8)), exact = 0.25 + asin(0.75) / (2 * pi), mille = un(halton(2, 1000)), une_fois = (0.8 + 0.3) / 2, deux_fois = (0.8^2 + 0.3^2) / 2, carre = ((0.8 + 0.3) / 2)^2))
d <- read.csv("../donnees/transport.csv"); M <- c("avion", "train", "bus", "voiture"); y <- d$choix; n <- nrow(d); V <- function(nom) as.matrix(d[paste0(nom, "_", M)])                   # probit multinomial : 210 voyages du chapitre 5
X <- lapply(1:4, function(j) cbind(j == 1, j == 2, j == 3, V("attente")[, j] / 60, V("cout")[, j] / 10, V("duree")[, j] / 60, if (j == 1) d$revenu / 10 else 0)); u <- lapply(2:3, function(p) matrix(halton(p, n * 100), n, 100, byrow = TRUE))
probit <- function(libre) {                                          # erreurs de variance 1 ; corrélation rho entre train, bus et voiture ; score par différences
  ln <- function(t) {
    S <- diag(4); if (libre) S[2:4, 2:4] <- S[2:4, 2:4] + t[8] * (1 - diag(3)); v <- sapply(X, function(x) drop(x %*% t[1:7])); P <- rep(0, n)
    for (j in 1:4) { i <- y == j; o <- c(j, setdiff(1:4, j)); P[i] <- ghk(v[i, o], S[o, o], lapply(u, function(a) a[i, ])) }; log(P)
  }
  t <- c(2, 2, 2, -3, -0.1, -0.1, 0.1, if (libre) 0.3); l <- sum(ln(t)); k <- length(t)
  for (r in 1:300) {                                                 # pas de Berndt, Hall, Hall et Hausman : les scores des personnes remplacent la dérivée seconde
    G <- sapply(1:k, function(j) { e <- replace(rep(0, k), j, 1e-4); (ln(t + e) - ln(t - e)) / 2e-4 }); W <- solve(crossprod(G)); pas <- drop(W %*% colSums(G)); a <- 1
    while ((libre && !(abs((t + a * pas)[8] - 0.295) < 0.695)) || (sum(ln(t + a * pas)) < l - 1e-9 && a > 1e-8)) a <- a / 2
    t <- t + a * pas; l <- sum(ln(t)); if (max(abs(a * pas)) < 1e-10) break
  }
  list(t = t, e = sqrt(diag(W)), l = l)
}
noms <- c("c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion", "rho"); l0 <- probit(FALSE)$l; p <- probit(TRUE); sortir("probit", c(setNames(p$t, noms), vrais = p$l, vrais_sans = l0, LR = 2 * (p$l - l0), valeur = 10 * p$t[6] / p$t[5])); sortir("ecart_probit", setNames(p$e, noms))

d <- read.csv("../donnees/rail.csv"); g <- d$personne; y <- d$choix_a; N <- max(g); X <- cbind((d$prix_a - d$prix_b) / 10, (d$duree_a - d$duree_b) / 60, d$changements_a - d$changements_b, d$confort_a - d$confort_b); noms <- c("prix", "duree", "changement", "confort")     # 235 voyageurs, 2 929 choix, Pays-Bas, 1987 ; prix en dizaines de florins
simple <- function(f, k) function(t) { o <- f(c(t, rep(0, k - 1))); list(l = o$l, g = o$g[1:k]) }; f <- panel(y, X, g, rep(list(matrix(0, N, 1)), 3)); e <- sommet(simple(f, 4), rep(0, 4)); b <- e$t; B <- e$V %*% crossprod(f(c(b, 0, 0, 0), TRUE)$G[, 1:4]) %*% e$V
sortir("logit", c(setNames(b, noms), vrais = e$l, valeur = 10 * b[2] / b[1])); sortir("ecart_logit", setNames(sqrt(diag(e$V)), noms)); sortir("groupe", setNames(sqrt(diag(B)), noms))                                                       # écarts-types simples, puis groupés par personne
valeur <- function(t, W, a, c) { h <- rep(0, length(t)); h[a] <- 1 / t[c]; h[c] <- -t[a] / t[c]^2; c(10 * t[a] / t[c], 10 * sqrt(sum(h * (W %*% h)))) }; sortir("valeur_logit", setNames(valeur(b, B, 2, 1), c("moyenne", "ecart")))
t <- c(2 * b, 1, 1, 1); for (r in c(50, 200, 500)) { Z <- tirages(N, r, 3); f <- panel(y, X, g, Z); m <- sommet(f, t); t <- m$t; sortir(paste0("tirages_", r), c(vrais = m$l, prix = t[1], duree = t[2], s_duree = t[5])) }
noms <- c(noms, "s_duree", "s_changement", "s_confort"); sortir("mixte", c(setNames(t, noms), LR = 2 * (m$l - e$l))); sortir("ecart_mixte", setNames(sqrt(diag(m$V)), noms))
c1 <- 10 * t[2] / t[1]; s <- 10 * abs(t[5] / t[1]); sortir("valeur", c(moyenne = c1, ecart_moyenne = valeur(t, m$V, 2, 1)[2], dispersion = s, negatif = pnorm(-c1 / s), plus_de_30 = pnorm((c1 - 30) / s)))                                  # loi de la valeur d'une heure (6.8), en florins
q <- 10 * (t[2] + t[5] * rowSums(f(t, TRUE)$w * Z[[1]])) / t[1]; sortir("personne", c(moyenne = mean(q), dispersion = sqrt(mean((q - mean(q))^2)), minimum = min(q), maximum = max(q), negatif = mean(q < 0)))                                 # valeur attendue de chaque personne (6.9)
c2 <- drop(tirages(1, 20000, 1)[[1]]); for (p in c(5, 10, 20, 30)) sortir(paste0("rapide_", p), c(logit = plogis(b[1] * p / 10 - b[2] / 2), mixte = mean(plogis(t[1] * p / 10 - (t[2] + t[5] * c2) / 2))))                                      # un train plus rapide de trente minutes, plus cher de p florins

g0 <- 20270306; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; normale <- function() { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }
Z <- tirages(200, 100, 1); g <- rep(1:200, each = 8); Q <- list(matrix(0, 200, 1))
F <- sapply(1:100, function(i) {                                     # 100 fois 200 personnes et 8 choix ; prix : -1 pour tous ; durée : moyenne -1, dispersion 1
  a <- rep(sapply(1:200, function(k) normale()), each = 8); X <- matrix(sapply(1:3200, function(k) normale()), 1600, 2, byrow = TRUE); v <- -X[, 1] + (a - 1) * X[, 2]; y <- as.numeric(sapply(1:1600, function(k) u01()) < plogis(v))
  e <- sommet(simple(panel(y, X, g, Q), 2), c(0, 0)); b <- e$t; m <- sommet(panel(y, X, g, Z), c(1.2 * b, 0.8)); t <- m$t; c(b, abs(b[2] / b[1] - 1) < 1.96 * valeur(b, e$V, 2, 1)[2] / 10, t[1], abs(t[3]), abs(t[2] / t[1] - 1) < 1.96 * valeur(t, m$V, 2, 1)[2] / 10)
})
sortir("sim", setNames(rowMeans(F), c("logit_prix", "logit_duree", "logit_couverture", "mixte_prix", "mixte_dispersion", "mixte_couverture")))
