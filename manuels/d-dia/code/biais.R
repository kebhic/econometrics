# Variables omises et erreurs de mesure, équations (6.2) à (6.9), R de base
d <- read.csv("../donnees/star_suite.csv"); n <- nrow(d); un <- rep(1, n)
s <- function(v) (v - mean(v)) / sd(v)                         # note centrée et réduite
y <- s(d$score_an1); lec <- s(d$lecture); mat <- s(d$maths); cant <- d$cantine
estime <- function(X, Z = X) {                                 # (6.9) ; Z = X donne les moindres carrés
  Z <- cbind(1, Z); X <- cbind(1, X); A <- solve(crossprod(Z, X)); b <- drop(A %*% crossprod(Z, y))
  e <- drop(y - X %*% b); S <- rowsum(Z * e, d$ecole); G <- nrow(S); k <- ncol(X)
  V <- A %*% crossprod(S) %*% t(A) * G / (G - 1) * (n - 1) / (n - k)   # par école, (5.6)
  list(b = b[-1], et = sqrt(diag(V))[-1], cl = sqrt(abs(sum(e^2) / (n - k) * diag(A)))[-1], ddl = n - k)
}
residu <- function(v, W) { W <- cbind(1, W); drop(v - W %*% solve(crossprod(W), crossprod(W, v))) }
m0 <- estime(cant); m1 <- estime(cbind(cant, lec)); m2 <- estime(cbind(cant, lec), cbind(cant, mat))
p0 <- estime(d$petite); p1 <- estime(cbind(d$petite, cant)); p2 <- estime(cbind(d$petite, lec))
r2y <- cor(residu(y, cant), residu(lec, cant))^2; r2d <- cor(cant, lec)^2   # R2 partiels de la variable omise
biais <- -m0$cl * sqrt(m0$ddl * r2y * r2d / (1 - r2d))         # (6.4), signe donné par (6.3)
f2 <- (m1$b[[1]] / m1$cl[[1]])^2 / m1$ddl; rv <- (sqrt(f2^2 + 4 * f2) - f2) / 2       # (6.5)
l1 <- estime(lec); l2 <- estime(lec, mat)
res <- c(eleves = n, cant_seul = m0$b[[1]], cant_seul_et = m0$et[[1]], cant_lec = m1$b[[1]], cant_lec_et = m1$et[[1]],
         cant_corr = m2$b[[1]], cant_corr_et = m2$et[[1]], niv_lec = m1$b[[2]], niv_corr = m2$b[[2]],
         biais = m0$b[[1]] - m1$b[[1]], biais_formule = biais, r2_note = r2y, r2_cantine = r2d, robustesse = rv,
         fiabilite = cor(lec, mat), pente = l1$b[[1]], pente_corr = l2$b[[1]], pente_corr_et = l2$et[[1]],
         petite = p0$b[[1]], petite_cant = p1$b[[1]], petite_lec = p2$b[[1]])
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
