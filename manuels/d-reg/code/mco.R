# Moindres carrés en R de base, équations (2.6) à (2.10)
d <- read.csv("../donnees/engel.csv")
y <- d$alimentation
X <- cbind(1, d$revenu)
n <- nrow(X); k <- ncol(X)

decomposition <- qr(X)                    # X = QR
b  <- qr.coef(decomposition, y)           # coefficients
e  <- y - X %*% b                         # résidus
s2 <- sum(e^2) / (n - k)                  # variance estimée
A  <- chol2inv(qr.R(decomposition))       # (X'X)^{-1}
V  <- s2 * A                              # variance classique
W  <- n / (n - k) * A %*% crossprod(X * as.vector(e)) %*% A   # variance HC1
R2 <- 1 - sum(e^2) / sum((y - mean(y))^2)

res <- c(constante = b[1], pente = b[2],
         et_constante = sqrt(V[1, 1]), et_pente = sqrt(V[2, 2]),
         hc1_pente = sqrt(W[2, 2]), R2 = R2,
         orthogonalite = max(abs(crossprod(X, e))) / sum(abs(X * as.vector(y))))
cat(sprintf("%-14s %.10g\n", names(res), res), sep = "")
