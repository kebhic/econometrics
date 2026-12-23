# Inférence par grappes, équations (5.3) à (5.6), R de base
d <- read.csv("../donnees/star_maternelle.csv"); y <- d$score; n <- length(y)
somme <- function(z, g) rowsum(as.matrix(z), g, reorder = FALSE)
grappes <- function(x, g) {
  X <- cbind(1, x); A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b)
  S <- somme(X * e, g); G <- nrow(S); k <- ncol(X)             # une somme par grappe
  V <- A %*% crossprod(S) %*% A * G / (G - 1) * (n - 1) / (n - k)      # (5.6)
  list(b = b[[2]], e = e, cl = sqrt(sum(e^2) / (n - k) * A[2, 2]), gr = sqrt(V[2, 2]))
}
rho <- function(e, g) {                                        # (5.5), analyse de la variance
  t <- drop(somme(rep(1, n), g)); m <- drop(somme(e, g)) / t; G <- length(t)
  W <- (sum(e^2) - sum(t * m^2)) / (n - G); B <- sum(t * (m - mean(e))^2) / (G - 1)
  n0 <- (n - sum(t^2) / n) / (G - 1); (B - W) / (B + (n0 - 1) * W)
}
moulton <- function(x, r, g) { z <- x - mean(x); S <- sum(z^2); sqrt(1 + r * (sum(somme(z, g)^2) - S) / S) }   # (5.4)
g <- d$ecole; petite <- as.numeric(d$classe == "petite"); V <- list(fille = d$fille, petite = petite, rural = d$rural)
res <- c(eleves = n, ecoles = length(unique(g)), rho = rho(y - mean(y), g))
for (v in names(V)) {
  m <- grappes(V[[v]], g)
  res <- c(res, setNames(c(m$b, m$cl, m$gr, m$gr / m$cl, moulton(V[[v]], rho(m$e, g), g)), paste0(v, c("", "_cl", "_gr", "_rapport", "_moulton"))))
}
res <- c(res, t_rural_cl = res[["rural"]] / res[["rural_cl"]], t_rural_gr = res[["rural"]] / res[["rural_gr"]],
         petite_classe = grappes(petite, paste(g, petite))$gr)
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
