# Modèles multiniveaux, équations (7.1) à (7.9) : trois niveaux, pentes par pays, estimation rapprochée, prévision, simulations, R de base
intra <- function(Z) Z - rowMeans(Z)
pentes <- function(Y, X) {                                           # une régression par individu : pente, variance (7.3)
  x <- intra(X); z <- intra(Y); S <- rowSums(x^2); b <- rowSums(x * z) / S; list(b = b, v = rowSums((z - b * x)^2) / (ncol(Y) - 2) / S)
}
ajuste <- function(b, v, t, Z) {                                     # moindres carrés pondérés par 1 / (tau2 + v), et dérivée de la vraisemblance restreinte
  w <- 1 / (t + v); A <- solve(crossprod(Z * w, Z)); g <- A %*% crossprod(Z, w * b); r <- b - Z %*% g
  list(f = sum(w) - sum(diag(A %*% crossprod(Z * w^2, Z))) - sum(w^2 * r^2), g = c(g), e = sqrt(diag(A)))
}
reml <- function(b, v, Z = matrix(1, length(b), 1)) {                # variance des pentes par vraisemblance restreinte : on cherche le zéro de la dérivée par dichotomie
  bas <- 0; haut <- 10 * var(b); if (ajuste(b, v, 0, Z)$f >= 0) haut <- 0
  if (haut > 0) for (i in 1:80) { m <- (bas + haut) / 2; if (ajuste(b, v, m, Z)$f < 0) bas <- m else haut <- m }
  t <- (bas + haut) / 2; c(list(t = t), ajuste(b, v, t, Z))
}
rapprocher <- function(b, v, t, m) { p <- t / (t + v); list(r = p * b + (1 - p) * m, p = p) }                    # (7.6)

R <- list(); b <- c(0.2, 0.2, 0.5, 1.1); v <- c(0.04, 0.04, 0.04, 0.12)                                       # calcul à la main : quatre pays
t <- var(b) - mean(v); a <- ajuste(b, v, t, matrix(1, 4, 1)); s <- rapprocher(b, v, t, a$g); R$main <- c(tau2 = t, moyenne = a$g, ecart_type = a$e, poids_A = s$p[1], poids_D = s$p[4], rapprochee_A = s$r[1], rapprochee_C = s$r[3], rapprochee_D = s$r[4])
d <- read.csv("../donnees/panel.csv"); tab <- function(v) matrix(v, 144, 30, byrow = TRUE); g <- unique(d$code) != "VEN"; codes <- unique(d$code)[g]                                      # sans le Venezuela (chapitre 2)
q <- read.csv("../donnees/pays.csv"); ou <- q$continent[match(codes, q$code)]; y <- tab(log(d$pib_vol / d$emploi))[g, ]; k <- tab(log(d$capital_vol / d$emploi))[g, ]; h <- tab(log(d$capital_humain))[g, ]; l <- tab(log(d$emploi))[g, ]; N <- 143
diffe <- function(Z) Z[, -1] - Z[, -ncol(Z)]
niveaux <- function(Z) {                                             # parts de la variance : continent, pays, temps (7.2)
  T <- ncol(Z); m <- rowMeans(Z); n <- tapply(m, ou, length); J <- length(n); s <- sum((Z - m)^2) / (N * (T - 1))
  P <- T * sum((m - ave(m, ou))^2) / (N - J); C <- T * sum((ave(m, ou) - mean(m))^2) / (J - 1); n0 <- (N - sum(n^2) / N) / (J - 1)
  p <- max(0, (P - s) / T); c0 <- max(0, (C - P) / (T * n0)); c(continent = c0, pays = p, temps = s) / (c0 + p + s)
}
for (z in list(list("production", y), list("capital", k), list("education", h), list("croissance", diffe(y)))) R[[paste0("niveaux_", z[[1]])]] <- niveaux(z[[2]])

variation <- function(Z) sweep(diffe(Z), 2, colMeans(diffe(Z)))      # variation annuelle, moins la moyenne mondiale de l'année
dy <- variation(y); dk <- variation(k); dl <- variation(l); a <- pentes(dy, dk); b <- a$b; v <- a$v; m <- reml(b, v); s <- rapprocher(b, v, m$t, m$g); tau <- sqrt(m$t)
R$pentes <- c(moyenne = m$g, ecart_type = m$e, tau = tau, tau_swamy = sqrt(var(b) - mean(v)), effets_fixes = sum(intra(dk) * dy) / sum(intra(dk)^2), dispersion_propres = sd(b), dispersion_rapprochees = sd(s$r), negatives_propres = sum(b < 0), negatives_rapprochees = sum(s$r < 0), bas = m$g - 1.96 * tau, haut = m$g + 1.96 * tau)
for (c0 in c("DZA", "MAR", "CHN", "RUS", "CAF")) { i <- match(c0, codes); R[[paste0("pays_", c0)]] <- c(propre = b[i], ecart_type = sqrt(v[i]), poids = s$p[i], rapprochee = s$r[i]) }
a <- rowMeans(h); e <- reml(b, v, cbind(1, a - mean(a))); R$education <- c(pente = e$g[2], ecart_type = e$e[2], tau = sqrt(e$t))                                                          # la pente dépend-elle de l'éducation du pays ? (7.8)
part <- apply(dl, 1, var) / apply(dk, 1, var); i <- match("DZA", codes); separe <- function(j) { v <- function(Z) c(t(intra(Z)[j, , drop = FALSE])); a <- v(dk + dl); l <- v(dl); m <- lm(v(dy + dl) ~ 0 + a + l); c(coef(m)[[1]], sqrt(sum(resid(m)^2) / (length(a) - 2 - length(j)) * solve(crossprod(cbind(a, l)))[1, 1])) }
R$emploi <- c(part_mediane = median(part), part_DZA = part[i], pente_DZA = separe(i)[1], ecart_type_DZA = separe(i)[2], pente_tous = separe(1:N)[1])                                       # emploi séparé : production totale sur capital total et emploi
a <- pentes(dy[, 1:15], dk[, 1:15]); b2 <- pentes(dy[, 16:29], dk[, 16:29])$b; m <- reml(a$b, a$v); erreur <- function(c0) 100 * sqrt(mean((intra(dy[, 16:29]) - c0 * intra(dk[, 16:29]))^2))
R$prevision <- c(propre = erreur(a$b), commune = erreur(m$g), rapprochee = erreur(rapprocher(a$b, a$v, m$t, m$g)$r), aucune = erreur(0), correlation = cor(a$b, b2))                            # pentes de 1991 à 2005, erreurs de 2006 à 2019

h0 <- 20270207; u <- function() { h0 <<- (h0 * 1664525 + 1013904223) %% 4294967296; (h0 + 0.5) / 4294967296 }
normales <- function(n) { e <- numeric(n); for (i in 1:n) { a <- u(); e[i] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }; e }
for (z in list(list("court", 50, 8, 0.3), list("long", 50, 29, 0.3), list("identiques", 50, 8, 0), list("cinq_groupes", 5, 8, 0.3))) {                                                    # 500 panels par cas ; pente moyenne 0,5 ; erreurs de variance 1
  N <- z[[2]]; T <- z[[3]]
  D <- replicate(500, { X <- matrix(normales(N * T), N, T, byrow = TRUE); p <- 0.5 + z[[4]] * normales(N); a <- pentes(p * X + matrix(normales(N * T), N, T, byrow = TRUE), X); m <- reml(a$b, a$v)
    c(mean((a$b - p)^2), mean((m$g - p)^2), mean((rapprocher(a$b, a$v, m$t, m$g)$r - p)^2), m$t == 0) })
  D <- rowMeans(D); R[[paste0("sim_", z[[1]])]] <- c(propre = sqrt(D[1]), commune = sqrt(D[2]), rapprochee = sqrt(D[3]), tau_nul = D[4])
}
for (k in names(R)) cat(sprintf("%-28s %.10g\n", paste0(k, "_", names(R[[k]])), R[[k]]), sep = "")
