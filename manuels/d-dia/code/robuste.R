# Hétéroscédasticité, équations (2.4) à (2.8), R de base
d <- read.csv("../donnees/engel.csv")

analyse <- function(x, y) {
  X <- cbind(1, x); n <- length(y); k <- 2
  A <- chol2inv(qr.R(qr(X))); b <- drop(A %*% crossprod(X, y))
  e <- drop(y - X %*% b); h <- rowSums((X %*% A) * X)
  sandwich <- function(w) A %*% crossprod(X * w, X) %*% A      # (2.4)
  V <- list(cl = sum(e^2) / (n - k) * A, hc0 = sandwich(e^2),
            hc1 = n / (n - k) * sandwich(e^2),
            hc2 = sandwich(e^2 / (1 - h)), hc3 = sandwich(e^2 / (1 - h)^2))   # (2.6)
  r2 <- function(Z) {                                          # R2 de e^2 sur Z
    v <- e^2 - mean(e^2); 1 - sum(qr.resid(qr(cbind(1, scale(Z))), v)^2) / sum(v^2)
  }
  list(b = b[2], et = sapply(V, function(v) sqrt(v[2, 2])),
       bp = n * r2(x), blanc = n * r2(cbind(x, x^2)), e = e)   # (2.7) et (2.8)
}
m <- analyse(d$revenu, d$alimentation)
g <- analyse(log(d$revenu), log(d$alimentation))

i <- order(d$revenu); q <- length(i) %/% 4                     # quart pauvre, quart riche
res <- c(pente = m$b, et = m$et, breusch_pagan = m$bp, white = m$blanc, p_white = exp(-m$blanc / 2),
         disp_pauvres = sd(m$e[i[1:q]]), disp_riches = sd(m$e[rev(i)[1:q]]),
         elasticite = g$b, log = g$et[c("cl", "hc3")], log_bp = g$bp, log_white = g$blanc,
         log_pauvres = sd(g$e[i[1:q]]), log_riches = sd(g$e[rev(i)[1:q]]))
cat(sprintf("%-16s %.10g\n", gsub(".", "_", names(res), fixed = TRUE), res), sep = "")
