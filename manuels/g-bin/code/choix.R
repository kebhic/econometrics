# Logit multinomial, conditionnel et emboîté, équations (5.1) à (5.9) : maximum de vraisemblance, valeur du temps, test de Hausman et McFadden, scénarios, simulations, R de base

# X : une liste, un tableau par choix ; une ligne par personne, une colonne par variable
utilite <- function(X, b) sapply(X, function(x) drop(x %*% b))
moyenne <- function(X, p) Reduce(`+`, lapply(seq_along(X), function(j) p[, j] * X[[j]]))
prise <- function(X, y) { Z <- X[[1]]; for (j in seq_along(X)) Z[y == j, ] <- X[[j]][y == j, ]; Z }                                                      # variables du choix observé
proba <- function(X, b, garde = NULL) { v <- utilite(X, b); if (!is.null(garde)) v[, !garde] <- -1e9; e <- exp(v - apply(v, 1, max)); e / rowSums(e) }    # probabilités du logit (5.3) ; garde : choix possibles
logit <- function(y, X, garde = NULL) {                              # Newton sur (5.4) ; rend les coefficients, la matrice des variances, la log-vraisemblance
  b <- rep(0, ncol(X[[1]])); x <- prise(X, y)
  info <- function(p, m) Reduce(`+`, lapply(seq_along(X), function(j) crossprod(X[[j]] * p[, j], X[[j]]))) - crossprod(m)
  for (i in 1:100) { p <- proba(X, b, garde); m <- moyenne(X, p); pas <- solve(info(p, m), colSums(x - m)); b <- b + pas; if (max(abs(pas)) < 1e-11) break }
  p <- proba(X, b, garde); list(b = b, V = solve(info(p, moyenne(X, p))), v = sum(log(p[cbind(seq_along(y), y)])))
}
nid <- function(X, t) {                                              # logit emboîté (5.7) : le premier choix est seul, les autres sont dans un nid ; t : coefficients, puis lambda
  l <- t[length(t)]; v <- utilite(X, t[-length(t)]); w <- v[, -1] / l; m <- apply(w, 1, max); I <- m + log(rowSums(exp(w - m))); q <- exp(w - I); g <- 1 / (1 + exp(v[, 1] - l * I)); list(p = cbind(1 - g, g * q), q = q, g = g, I = I, v = v)
}
score <- function(y, X, t) {                                         # log-vraisemblance (5.8) et ses dérivées
  a <- nid(X, t); l <- t[length(t)]; s <- y > 1; i <- cbind(seq_along(y), y); x <- moyenne(X[-1], a$q); u <- rowSums(a$q * a$v[, -1])
  db <- ifelse(s, 1, 0) * (prise(X, y) / l + (l - 1) / l * x) + ifelse(s, 0, 1) * X[[1]] - a$g * x - (1 - a$g) * X[[1]]
  dl <- ifelse(s, -a$v[i] / l^2 + a$I + (1 - l) / l^2 * u, 0) - a$g * (a$I - u / l); list(l = sum(log(a$p[i])), g = c(colSums(db), sum(dl)))
}
emboite <- function(y, X, t) {                                       # Newton ; la dérivée seconde est calculée par différences du score
  k <- length(t); courbure <- function(t) sapply(1:k, function(j) { h <- replace(rep(0, k), j, 1e-4); (score(y, X, t + h)$g - score(y, X, t - h)$g) / 2e-4 }); o <- score(y, X, t)
  for (i in 1:100) {
    H <- courbure(t); pas <- solve(H + t(H), -2 * o$g); a <- 1; if (sum(pas * o$g) < 0) pas <- o$g / max(abs(o$g)) / 10                                   # le sommet n'est pas dans cette direction : on suit la pente
    repeat { u <- t + a * pas; n <- if (u[k] > 0.02) score(y, X, u) else list(l = -Inf); if (n$l >= o$l - 1e-10 || a < 1e-8) break; a <- a / 2 }
    t <- u; o <- n; if (max(abs(a * pas)) < 1e-10) break
  }
  H <- courbure(t); list(t = t, V = solve(-(H + t(H)) / 2), v = o$l)
}
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

v <- c(-0.05 * 20 - 0.02 * 60, -0.05 * 50 - 0.02 * 30, -0.05 * 30 - 0.02 * 40); p <- exp(v) / sum(exp(v))                                                 # calcul à la main : bus, voiture, train ; puis un second bus
sortir("main", c(bus = p[1], voiture = p[2], train = p[3], valeur_heure = 60 * 0.02 / 0.05, voiture_sans_train = p[2] / (p[1] + p[2]), deux_bus_logit = 2 / 3, deux_bus_nid = 2^0.3 / (1 + 2^0.3)))
d <- read.csv("../donnees/transport.csv"); M <- c("avion", "train", "bus", "voiture"); y <- d$choix; n <- nrow(d); r <- d$revenu / 10                        # 210 voyages entre Sydney et Melbourne
V <- function(nom, u) as.matrix(d[paste0(nom, "_", M)]) / u; A <- V("attente", 60); C <- V("cout", 10); D <- V("duree", 60)                                # attente et durée en heures, coût en dizaines de dollars, revenu en dizaines de milliers
K <- lapply(1:4, function(j) matrix(as.numeric(1:3 == j), n, 3, byrow = TRUE)); avec <- function(r) lapply(K, function(k) cbind(k, k * r)); sortir("parts", setNames(tabulate(y, 4) / n, M))
e <- logit(y, avec(r)); s <- sqrt(diag(e$V)); f <- colMeans(proba(avec(r + 1), e$b) - proba(avec(r), e$b)); M3 <- M[1:3]
sortir("multinomial", c(setNames(e$b, c(paste0("constante_", M3), paste0("revenu_", M3))), setNames(s[4:6], paste0("ecart_", M3)), vrais = e$v, LR = 2 * (e$v - logit(y, K)$v), setNames(f, paste0("effet_", M))))
table4 <- function(A, C, D) lapply(1:4, function(j) unname(cbind(K[[j]], A[, j], C[, j], D[, j], if (j == 1) r else 0))); noms <- c("c_avion", "c_train", "c_bus", "attente", "cout", "duree", "revenu_avion"); X <- table4(A, C, D); e <- logit(y, X)
sortir("conditionnel", c(setNames(e$b, noms), vrais = e$v)); sortir("ecart", setNames(sqrt(diag(e$V)), noms))
valeur <- function(b, S, j) { g <- rep(0, length(b)); g[j] <- 1 / b[5]; g[5] <- -b[j] / b[5]^2; c(10 * b[j] / b[5], 10 * sqrt(sum(g * (S %*% g)))) }      # valeur d'une heure (5.5), en dollars, et son écart-type
sortir("valeur", setNames(c(valeur(e$b, e$V, 6), valeur(e$b, e$V, 4)), c("duree", "ecart_duree", "attente", "ecart_attente")))
s <- y > 1; h <- logit(y[s], lapply(X, function(x) x[s, 2:6]), c(FALSE, TRUE, TRUE, TRUE)); u <- h$b - e$b[2:6]; Q <- h$V - e$V[2:6, 2:6]                  # test de Hausman et McFadden (5.6), sans l'avion
sortir("HM", c(T = sum(u * solve(Q, u)), minimum = min(eigen(Q, symmetric = TRUE)$values), setNames(h$b, c("train", "bus", "attente", "cout", "duree"))))
m <- emboite(y, X, c(e$b, 1)); sortir("emboite", c(setNames(m$t, c(noms, "lambda")), vrais = m$v, LR = 2 * (m$v - e$v))); sortir("ecart_nid", setNames(sqrt(diag(m$V)), c(noms, "lambda"))); sortir("valeur_nid", setNames(valeur(m$t, m$V, 6), c("duree", "ecart_duree")))
plus <- function(Z, j, a) { Z[, j] <- Z[, j] + a; Z }
for (nom in c("train_rapide", "avion_cher")) {                       # deux scénarios : un train plus rapide de deux heures ; un avion plus cher de vingt dollars
  Z <- if (nom == "train_rapide") table4(A, C, plus(D, 2, -2)) else table4(A, plus(C, 1, 2), D); sortir(nom, c(setNames(colMeans(proba(Z, e$b) - proba(X, e$b)), paste0("logit_", M)), setNames(colMeans(nid(Z, m$t)$p - nid(X, m$t)$p), paste0("nid_", M))))
}

g0 <- 20270305; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }; vrai <- c(0.5, -1, 0.4)
F <- t(sapply(1:200, function(i) {                                   # 200 fois 500 personnes, trois choix ; le premier est seul, les deux autres sont dans un nid, lambda 0,4
  x <- matrix(sapply(1:1500, function(k) { a <- u01(); sqrt(-2 * log(a)) * cos(2 * pi * u01()) }), 500, 3, byrow = TRUE); X <- lapply(1:3, function(j) cbind(as.numeric(j == 1), x[, j])); p <- nid(X, vrai)$p; z <- sapply(1:500, function(k) u01())
  y <- 1 + (z > p[, 1]) + (z > p[, 1] + p[, 2]); e <- logit(y, X); m <- emboite(y, X, c(e$b, 1)); Z <- X; Z[[2]] <- plus(X[[2]], 2, 1); a <- colMeans(nid(Z, vrai)$p - p); u <- colMeans(proba(Z, e$b) - proba(X, e$b)); w <- colMeans(nid(Z, m$t)$p - nid(X, m$t)$p)
  c(m$t[3], abs(m$t[3] - 0.4) < 1.96 * sqrt(m$V[3, 3]), 2 * (m$v - e$v) > 3.841458821, a[1] / a[2], u[1] / u[2], w[1] / w[2], m$t[2])
}))
sortir("sim", c(setNames(colMeans(F), c("lambda", "couverture", "rejet", "vient_vrai", "vient_logit", "vient_nid", "pente")), dispersion = sqrt(mean((F[, 1] - mean(F[, 1]))^2))))
