# Identification par instruments, équations (2.3) à (2.10), R de base
d <- read.csv("../donnees/poisson.csv"); n <- nrow(d)
y <- log(d$quantite); x <- log(d$prix); J <- as.matrix(d[, c("lundi", "mardi", "mercredi", "jeudi")]); forte <- as.numeric(d$vagues > 4.5)
estime <- function(y, x, z = x, W = NULL) {                    # (2.6) et (2.10) ; z = x donne les moindres carrés
  X <- cbind(1, x, W); Z <- cbind(1, z, W); A <- solve(crossprod(Z, X)); b <- drop(A %*% crossprod(Z, y)); e <- drop(y - X %*% b)
  V <- A %*% crossprod(Z * e) %*% t(A) * n / (n - ncol(X))
  list(b = b[[2]], et = sqrt(V[2, 2]), e = e)
}
mco <- estime(y, x); vague <- estime(y, x, d$vagues); jours <- estime(y, x, d$vagues, J); mj <- estime(y, x, W = J)
dx <- mean(x[forte == 1]) - mean(x[forte == 0]); dy <- mean(y[forte == 1]) - mean(y[forte == 0]); w <- estime(y, x, forte)   # (2.5)
p1 <- estime(x, d$vagues); r1 <- estime(y, d$vagues)           # effets de la mer sur le prix, puis sur la quantité
f1 <- estime(x, forte); f2 <- estime(y, forte)
R2 <- function(v, W) { W <- cbind(1, W); e <- v - W %*% solve(crossprod(W), crossprod(W, v)); 1 - sum(e^2) / sum((v - mean(v))^2) }
res <- c(jours = n, forte = sum(forte), mco = mco$b, mco_et = mco$et, mco_jours = mj$b, mco_jours_et = mj$et,
         prix = dx, prix_et = f1$et, quantite = dy, quantite_et = f2$et, wald = dy / dx, wald_iv = w$b, wald_et = w$et,
         vague_prix = p1$b, vague_prix_et = p1$et, vague_qte = r1$b, vague_qte_et = r1$et, rapport = r1$b / p1$b, iv = vague$b, iv_et = vague$et,
         iv_jours = jours$b, iv_jours_et = jours$et, cor_zx = cor(x, d$vagues), cor_forte = cor(x, forte), cor_ze = round(cor(d$vagues, vague$e), 8) + 0,
         r2_mer_jours = R2(d$vagues, J))
cat(sprintf("%-14s %.10g\n", names(res), res), sep = "")
