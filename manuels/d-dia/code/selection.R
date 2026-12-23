# Sélection de modèles et inférence après sélection, équations (8.1) à (8.9), R de base
d <- read.csv("../donnees/croissance.csv"); y <- d$croissance; x <- d$pib65
W <- as.matrix(d[, -(1:2)]); n <- nrow(W); p <- ncol(W)
pval <- function(t, nu) {                                      # p-valeur de Student : aire, méthode de Simpson
  aire <- function(a, b) { u <- a + (b - a) * (0:400) / 400; w <- c(1, rep(c(4, 2), 199), 4, 1); sum(w * cos(u)^(nu - 1)) * (b - a) / 1200 }
  aire(atan(abs(t) / sqrt(nu)), pi / 2) / aire(0, pi / 2)
}
mco <- function(y, X) {                                        # variables centrées et réduites ; rend les pentes seulement
  X <- as.matrix(X); s <- apply(X, 2, sd); X <- cbind(1, scale(X)); A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y))
  e <- drop(y - X %*% b); h <- rowSums((X %*% A) * X); nu <- length(y) - ncol(X)
  list(b = b[-1] / s, e = e, et = sqrt(sum(e^2) / nu * diag(A))[-1] / s, hc3 = sqrt(colSums((X %*% A * e / (1 - h))^2))[-1] / s, nu = nu)
}
pas <- function(y, W, garde = NULL) {                          # sélection pas à pas par le BIC (8.1)
  n <- length(y); r <- y - mean(y); Q <- scale(W, scale = FALSE); q0 <- colSums(Q^2); S <- integer(0)
  oter <- function(u) { r <<- r - u * sum(u * r); Q <<- Q - outer(u, drop(crossprod(Q, u))) }
  if (!is.null(garde)) { g <- garde - mean(garde); oter(g / sqrt(sum(g^2))) }
  repeat {
    q <- colSums(Q^2); gain <- ifelse(q > 1e-8 * q0, drop(crossprod(Q, r))^2 / q, 0); gain[S] <- 0; j <- which.max(gain)
    if (n * log((sum(r^2) - gain[j]) / sum(r^2)) + log(n) >= 0) break
    S <- c(S, j); oter(Q[, j] / sqrt(q[j]))
  }
  unname(S)
}
lasso <- function(v, lambda) {                                 # (8.6), une variable à la fois
  Z <- scale(W, scale = FALSE); Z <- sweep(Z, 2, sqrt(colMeans(Z^2)), "/"); r <- v - mean(v); b <- numeric(p)
  repeat {
    m <- 0
    for (j in 1:p) {
      a <- b[j] + sum(Z[, j] * r) / n; s <- sign(a) * max(abs(a) - lambda, 0); r <- r - Z[, j] * (s - b[j])
      m <- max(m, abs(s - b[j])); b[j] <- s
    }
    if (m < 1e-13 * sd(v)) return(which(b != 0))
  }
}
choisir <- function(v) {                                       # pénalité (8.8), quantile normal d'ordre 1 - 0,1 / (2 p ln n)
  s <- sd(v)
  for (i in 1:15) {
    S <- lasso(v, 1.1 * s * 3.5603321257028259 / sqrt(n)); e <- if (length(S)) mco(v, W[, S])$e else v - mean(v)
    s1 <- sqrt(sum(e^2) / (n - length(S) - 1)); if (abs(s1 - s) < 1e-12) break; s <- s1
  }
  S
}
effet <- function(S) { m <- mco(y, cbind(x, W[, S])); c(m$b[[1]], m$hc3[[1]]) }
Sy <- choisir(y); Sx <- choisir(x); D <- union(Sy, Sx); B <- pas(y, W, x)
court <- effet(integer(0)); tout <- mco(y, cbind(x, W)); double <- effet(D); bic <- effet(B)
P <- sort(sapply(1:p, function(j) { m <- mco(y, cbind(x, W[, j])); pval(m$b[[2]] / m$et[[2]], m$nu) }))
holm <- which(c(P > 0.05 / (p - 1:p + 1), TRUE))[1] - 1; bh <- max(c(0, which(P <= 0.05 * (1:p) / p)))
# Du bruit pur à la place de la croissance : 500 pays imaginaires sans aucun lien avec les 60 variables
h <- 20261223; u <- function() { h <<- (h * 1664525 + 1013904223) %% 4294967296; (h + 0.5) / 4294967296 }
sig <- function(e, z) { r <- cor(e, z); pval(r * sqrt((length(e) - 2) / (1 - r^2)), length(e) - 2) < 0.05 }
A <- seq(1, n, 2); f <- c(0, 0, 0, 0)
for (i in 1:500) {
  e <- numeric(n); for (k in 1:n) { a <- u(); e[k] <- sqrt(-2 * log(a)) * cos(2 * pi * u()) }
  j <- which.max(abs(cor(e, W))); S <- pas(e, W); j2 <- which.max(abs(cor(e[A], W[A, ])))
  s2 <- if (length(S)) { m <- mco(e, W[, S]); any(sapply(m$b / m$et, pval, m$nu) < 0.05) } else FALSE
  f <- f + c(sig(e, W[, j]), s2, length(S), sig(e[-A], W[-A, j2]))
}
res <- c(court = court[1], court_hc3 = court[2], tout = tout$b[[1]], tout_et = tout$et[[1]], lasso_y = length(Sy), lasso_x = length(Sx),
         double = double[1], double_hc3 = double[2], double_t = double[1] / double[2], bic_taille = length(B), bic = bic[1], bic_hc3 = bic[2],
         p_min = P[1], p_brut = sum(P < 0.05), bonferroni = sum(P <= 0.05 / p), holm = holm, bh = bh,
         bruit_meilleure = f[1] / 500, bruit_bic = f[2] / 500, bruit_taille = f[3] / 500, bruit_moitie = f[4] / 500)
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
