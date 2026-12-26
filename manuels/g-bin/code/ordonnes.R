# Modèles ordonnés, équations (4.1) à (4.9) : seuils, maximum de vraisemblance par la méthode de Newton, effets par niveau, test des pentes parallèles, simulations, R de base

courbe <- function(z, loi) {                                        # fonction de répartition, densité, dérivée de la densité
  if (loi == "logit") { f <- plogis(z) * plogis(-z); return(list(plogis(z), f, f * (plogis(-z) - plogis(z)))) }
  list(pnorm(z), dnorm(z), -z * dnorm(z))
}
ordonne <- function(y, X, w = rep(1, length(y)), loi = "logit") {   # Newton sur la log-vraisemblance (4.4) ; rend les pentes puis les seuils, la matrice des variances, la log-vraisemblance
  X <- as.matrix(X); J <- max(y); B <- cbind(-X, outer(y, 1:(J - 1), "==")); A <- cbind(-X, outer(y - 1, 1:(J - 1), "=="))
  haut <- ifelse(y == J, 40, 0); bas <- ifelse(y == 1, -40, 0)      # les deux bouts valent plus et moins l'infini : 40 suffit
  t <- c(rep(0, ncol(X)), qlogis(sapply(1:(J - 1), function(j) sum(w[y <= j])) / sum(w)))
  for (i in 1:100) {
    b <- courbe(drop(B %*% t) + haut, loi); a <- courbe(drop(A %*% t) + bas, loi); p <- b[[1]] - a[[1]]
    g <- crossprod(B, w * b[[2]] / p) - crossprod(A, w * a[[2]] / p); M <- crossprod(B * (w * b[[2]] * a[[2]] / p^2), A)
    H <- crossprod(B * (w * (b[[3]] / p - (b[[2]] / p)^2)), B) - crossprod(A * (w * (a[[3]] / p + (a[[2]] / p)^2)), A) + M + t(M)
    pas <- drop(solve(H, g)); t <- t - pas; if (max(abs(pas)) < 1e-11) break
  }
  list(t = t, V = solve(-H), v = sum(w * log(p)))
}
niveaux <- function(t, X, J) {                                       # probabilité de chaque niveau (4.2), et sa dérivée pour chaque coefficient
  X <- as.matrix(X); n <- nrow(X); m <- ncol(X) + J - 1; F <- list(rep(0, n)); G <- list(matrix(0, n, m))
  for (j in 1:(J - 1)) { s <- cbind(-X, matrix(as.numeric(1:(J - 1) == j), n, J - 1, byrow = TRUE)); f <- plogis(drop(s %*% t)); F[[j + 1]] <- f; G[[j + 1]] <- f * (1 - f) * s }
  F[[J + 1]] <- rep(1, n); G[[J + 1]] <- matrix(0, n, m); list(p = lapply(1:J, function(j) F[[j + 1]] - F[[j]]), g = lapply(1:J, function(j) G[[j + 1]] - G[[j]]))
}
effets <- function(e, X0, X1, J, w) {                                # effet moyen du passage de X0 à X1 sur chaque niveau (4.6), et son écart-type
  a <- niveaux(e$t, X0, J); b <- niveaux(e$t, X1, J); w <- w / sum(w)
  r <- sapply(1:J, function(j) { d <- colSums(w * (b$g[[j]] - a$g[[j]])); c(sum(w * (b$p[[j]] - a$p[[j]])), sqrt(sum(d * (e$V %*% d)))) }); setNames(c(r), paste0(c("n", "e"), rep(1:J, each = 2)))
}
logit <- function(y, X, w) {                                         # logit à deux réponses, avec des poids (chapitre 2)
  b <- rep(0, ncol(X))
  for (i in 1:100) { p <- plogis(drop(X %*% b)); I <- solve(crossprod(X * (w * p * (1 - p)), X)); pas <- drop(I %*% crossprod(X, w * (y - p))); b <- b + pas; if (max(abs(pas)) < 1e-11) break }
  list(b = b, I = I, p = p)
}
coupures <- function(y, X, w) {                                      # un logit par coupure (4.7), puis test de Brant (4.8) : toutes les pentes, et chaque variable
  J <- max(y); k <- ncol(X); Z <- cbind(1, X); S <- lapply(1:(J - 1), function(j) logit(as.numeric(y > j), Z, w)); C <- matrix(0, (J - 1) * k, (J - 1) * k)
  for (a in 1:(J - 1)) for (b in a:(J - 1)) { c <- (S[[a]]$I %*% crossprod(Z * (w * S[[b]]$p * (1 - S[[a]]$p)), Z) %*% S[[b]]$I)[-1, -1]; i <- (a - 1) * k + 1:k; j <- (b - 1) * k + 1:k; C[i, j] <- c; C[j, i] <- t(c) }
  b <- unlist(lapply(S, function(s) s$b[-1])); D <- kronecker(cbind(1, -diag(J - 2)), diag(k)); d <- drop(D %*% b); W <- D %*% C %*% t(D)
  seul <- sapply(1:k, function(v) { i <- seq(v, length(d), by = k); sum(d[i] * solve(W[i, i], d[i])) }); list(b = matrix(b, J - 1, k, byrow = TRUE), e = matrix(sqrt(diag(C)), J - 1, k, byrow = TRUE), T = sum(d * solve(W, d)), seul = seul)
}
change <- function(X, j, v) { X[, j] <- v; X }
sortir <- function(nom, t) for (c in names(t)) cat(sprintf("%-34s %.10g\n", paste0(nom, "_", c), t[[c]]))

y <- c(1, 2, 3, 1, 2, 3); deux <- cbind(c(0, 0, 0, 1, 1, 1)); e <- ordonne(y, deux, c(40, 30, 30, 20, 30, 50)); p <- niveaux(e$t, cbind(0:1), 3)$p
sortir("main", c(cote_1 = log(2 / 3 / 0.25), cote_2 = log(7 / 3), pente = e$t[1], ecart = sqrt(e$V[1, 1]), seuil_1 = e$t[2], seuil_2 = e$t[3], setNames(sapply(p, `[`, 1), paste0("p", 1:3, "_A")), setNames(sapply(p, `[`, 2), paste0("p", 1:3, "_B"))))
g <- read.csv("../donnees/logement.csv"); noms <- names(g)[2:7]; y <- g$satisfaction; w <- g$nombre; X <- as.matrix(g[noms]); e <- ordonne(y, X, w); u <- ordonne(y, X, w, "probit")                                # 1 681 locataires, Copenhague
sortir("logement", c(setNames(e$t, c(noms, "seuil_1", "seuil_2")), vrais = e$v, vrais_probit = u$v)); sortir("ecart", setNames(sqrt(diag(e$V))[1:6], noms)); sortir("probit", setNames(u$t[1:6], noms))
sortir("droite", coef(lm(y ~ X, weights = w))[-1] |> setNames(noms))                                                                                          # droite sur les codes 1, 2, 3
Z <- change(change(X, 1, 0), 2, 0); sortir("effet_influence", effets(e, Z, change(Z, 2, 1), 3, w)); Z <- change(change(change(X, 3, 0), 4, 0), 5, 0); sortir("effet_terrasse", effets(e, Z, change(Z, 5, 1), 3, w)); sortir("effet_contacts", effets(e, change(X, 6, 0), change(X, 6, 1), 3, w))
p <- niveaux(e$t, rbind(c(0, 0, 0, 0, 1, 0), c(0, 1, 0, 0, 0, 1)), 3)$p; sortir("profil", c(setNames(sapply(p, `[`, 1), paste0("moins_", 1:3)), setNames(sapply(p, `[`, 2), paste0("plus_", 1:3))))
s <- coupures(y, X, w); sortir("brant_logement", c(total = s$T, setNames(c(s$b), paste0(rep(noms, each = 2), "_", 1:2))))

g <- read.csv("../donnees/sante.csv"); noms <- names(g)[-1]; y <- g$sante; X <- as.matrix(g[noms]); w <- rep(1, length(y)); e <- ordonne(y, X)                   # 3 307 adultes, États-Unis, années 1970
sortir("sante", c(setNames(e$t, c(noms, paste0("seuil_", 1:3))), vrais = e$v)); sortir("ecart_sante", setNames(sqrt(diag(e$V))[1:5], noms))
m <- effets(e, X, change(X, 1, X[, 1] + 4), 4, w); sortir("effet_revenu", m); sortir("effet_etudes", effets(e, X, change(X, 2, X[, 2] + 4), 4, w))
s <- coupures(y, X, w); sortir("brant_sante", c(total = s$T, setNames(s$seul, paste0("test_", noms))))
for (j in 1:3) sortir(paste0("coupure_", j), c(setNames(s$b[j, ], noms), ecart_revenu = s$e[j, 1], ecart_etudes = s$e[j, 2]))
for (j in 1:3) { c <- logit(as.numeric(y > j), cbind(1, X), w)$b; z <- drop(cbind(1, X) %*% c); sortir("depasser", setNames(c(sum(m[paste0("n", (j + 1):4)]), mean(plogis(z + 4 * c[2]) - plogis(z))), paste0(c("commune_", "propre_"), j))) }    # 4 000 dollars de plus : chance de dépasser chaque niveau, avec une pente commune puis avec trois pentes

for (nom in c("hautes", "basses")) {                                 # même satisfaction moyenne, mais le groupe B est deux fois plus dispersé
  h <- if (nom == "hautes") c(0.5, 1.5) else c(-1.5, -0.5); F <- function(s) diff(c(0, pnorm(h / s), 1)); sortir(paste0("disperse_", nom), c(probit_B = ordonne(c(1, 2, 3, 1, 2, 3), deux, c(F(1), F(2)), "probit")$t[1], A3 = F(1)[3], B3 = F(2)[3]))
}
g0 <- 20270304; u01 <- function() { g0 <<- (g0 * 1664525 + 1013904223) %% 4294967296; (g0 + 0.5) / 4294967296 }
D <- t(sapply(1:300, function(i) {                                   # 300 fois 400 personnes ; pente vraie 0,8 ; quatre niveaux, seuils -1, 0,5 et 2
  z <- sapply(1:400, function(k) { a <- u01(); b <- u01(); c(sqrt(-2 * log(a)) * cos(2 * pi * b), u01()) }); x <- z[1, ]; s <- 0.8 * x + log(z[2, ] / (1 - z[2, ])); y <- 1 + (s > -1) + (s > 0.5) + (s > 2)
  e <- ordonne(y, cbind(x)); c(e$t[1], abs(e$t[1] - 0.8) < 1.96 * sqrt(e$V[1, 1]), logit(as.numeric(y > 2), cbind(1, x), 1)$b[2], logit(as.numeric(y > 3), cbind(1, x), 1)$b[2], ordonne(pmax(y, 2) - 1, cbind(x))$t[1])
})); m <- colMeans(D); s <- sqrt(colMeans(sweep(D, 2, m)^2))
sortir("sim", c(quatre = m[[1]], couverture = m[[2]], coupe_2 = m[[3]], coupe_3 = m[[4]], trois = m[[5]], dispersion_quatre = s[[1]], dispersion_coupe_2 = s[[3]], dispersion_coupe_3 = s[[4]], dispersion_trois = s[[5]]))
