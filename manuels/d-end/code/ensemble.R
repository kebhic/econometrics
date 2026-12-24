# Systèmes : SUR et triples moindres carrés, équations (7.4) à (7.12), R de base
g <- read.csv("../donnees/grunfeld.csv"); k <- read.csv("../donnees/klein.csv")
centre <- function(...) scale(cbind(...), scale = FALSE)[, , drop = FALSE]                                   # variables centrées : la constante disparaît
systeme <- function(y, X, Z = NULL, lie = FALSE) {                   # lie = FALSE : une équation à la fois ; TRUE : ensemble (7.4), (7.9)
  M <- length(y); n <- length(y[[1]]); H <- if (is.null(Z)) diag(n) else Z %*% solve(crossprod(Z), t(Z))
  U <- sapply(1:M, function(i) y[[i]] - X[[i]] %*% solve(t(X[[i]]) %*% H %*% X[[i]], t(X[[i]]) %*% H %*% y[[i]])); S <- crossprod(U) / n
  W <- solve(if (lie) S else diag(diag(S)))
  A <- do.call(rbind, lapply(1:M, function(i) do.call(cbind, lapply(1:M, function(j) W[i, j] * t(X[[i]]) %*% H %*% X[[j]]))))
  V <- solve(A); d <- unlist(lapply(1:M, function(i) Reduce(`+`, lapply(1:M, function(j) W[i, j] * t(X[[i]]) %*% H %*% y[[j]]))))
  list(b = as.vector(V %*% d), se = unname(sqrt(diag(V))), S = S, V = V, H = H)
}
multiplicateurs <- function(b, h = 20) {                             # effet sur la production d'une dépense publique plus élevée de 1, chaque année
  a <- b[1:3]; i <- b[4:6]; w <- b[7:9]; P <- Y <- K <- 0; r <- numeric(h)
  A <- rbind(c(1, 0, -a[3], 0, -a[1]), c(0, 1, 0, 0, -i[1]), c(0, 0, 1, -w[1], 0), c(-1, -1, 0, 1, 0), c(0, 0, 1, -1, 1))            # C, I, Wp, Y, P
  for (u in 1:h) { s <- solve(A, c(a[2] * P, i[2] * P + i[3] * K, w[2] * Y, 1, 0)); Y <- s[4]; P <- s[5]; K <- K + s[2]; r[u] <- Y }
  r
}
R <- list(); b <- systeme(list(c(3, 1, -3, -1), c(5, -3, -3, 1)), list(cbind(c(1, 1, -1, -1)), cbind(c(1, -1, 1, -1))), lie = TRUE)$b
R$main <- c(b1 = b[1], b2 = b[2])                                    # calcul à la main
y <- lapply(list(g$invest_ge, g$invest_wh), centre); X <- list(centre(g$valeur_ge, g$capital_ge), centre(g$valeur_wh, g$capital_wh))
m <- systeme(y, X); s <- systeme(y, X, lie = TRUE); S <- m$S; rho <- S[1, 2] / sqrt(S[1, 1] * S[2, 2]); q <- c(ge_valeur = 1, ge_capital = 2, wh_valeur = 3, wh_capital = 4)
for (n in names(q)) R[[n]] <- c(mco = m$b[q[[n]]], se = m$se[q[[n]]], sur = s$b[q[[n]]], se_sur = s$se[q[[n]]])
d <- s$b[1:2] - s$b[3:4]; Q <- cbind(diag(2), -diag(2)); R$lien <- c(rho = rho, LM = 20 * rho^2, egalite = sum(d * solve(Q %*% s$V %*% t(Q), d)))
y <- lapply(list(k$consommation, k$investissement, k$salaires_prives), centre)
X <- list(centre(k$profits, k$profits_avant, k$salaires_prives + k$salaires_publics), centre(k$profits, k$profits_avant, k$capital_avant), centre(k$produit, k$produit_avant, k$annee))
Z <- centre(k$depense_publique, k$impots, k$salaires_publics, k$annee, k$capital_avant, k$profits_avant, k$produit_avant)
d2 <- systeme(y, X, Z); d3 <- systeme(y, X, Z, lie = TRUE); C <- cov2cor(d2$S); noms <- c("C_P", "C_Pa", "C_W", "I_P", "I_Pa", "I_K", "W_Y", "W_Ya", "W_t")
for (j in 1:9) R[[noms[j]]] <- c(dmc = d2$b[j], se = d2$se[j], tmc = d3$b[j], se_tmc = d3$se[j])
e <- unlist(lapply(1:3, function(i) y[[i]] - X[[i]] %*% d3$b[3 * i - 2:0])); R$erreurs <- c(CI = C[1, 2], CW = C[1, 3], IW = C[2, 3], J = drop(e %*% kronecker(solve(d2$S), d2$H) %*% e))
B <- list(mco = systeme(y, X)$b, dmc = d2$b, tmc = d3$b)
for (n in names(B)) { r <- multiplicateurs(B[[n]]); R[[paste0("k_", n)]] <- c(an1 = r[1], max = max(r), date = which.max(r)) }
for (n in names(R)) cat(sprintf("%-18s %.10g\n", paste0(n, "_", names(R[[n]])), R[[n]]), sep = "")
