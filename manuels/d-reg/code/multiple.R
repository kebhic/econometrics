# Régression multiple, équations (4.4) à (4.9), R de base
p  <- read.csv("../donnees/production_2019.csv")
y  <- log(p$pib / p$emploi)                       # production par travailleur
x1 <- log(p$capital / p$emploi)                   # capital par travailleur
x2 <- log(p$capital_humain)                       # indice de capital humain
n  <- length(y)

mco <- function(X, y) {                           # coefficients, résidus
  b <- solve(crossprod(X), crossprod(X, y))
  list(b = drop(b), e = drop(y - X %*% b))
}

X    <- cbind(1, x1, x2); k <- ncol(X)
long <- mco(X, y)                                 # les deux variables
seul <- mco(cbind(1, x2), y)                      # capital humain seul
aux  <- mco(cbind(1, x2), x1)                     # capital sur capital humain

r  <- mco(cbind(1, x1), x2)$e                     # ce que x1 n'explique pas de x2
ry <- mco(cbind(1, x1), y)$e                      # ce que x1 n'explique pas de y

s2  <- sum(long$e^2) / (n - k)
A   <- solve(crossprod(X))
HC1 <- n / (n - k) * A %*% crossprod(X * long$e) %*% A
SCT <- sum((y - mean(y))^2)
v   <- p$iso != "VEN"

res <- c(constante = long$b[[1]], capital = long$b[[2]], humain = long$b[[3]],
         humain_fwl = sum(r * ry) / sum(r^2),     # (4.4)
         et_humain = sqrt(s2 / sum(r^2)),         # (4.6)
         hc1_humain = sqrt(HC1[3, 3]),
         humain_seul = seul$b[[2]],
         delta = aux$b[[2]],
         decomposition = long$b[[3]] + long$b[[2]] * aux$b[[2]],   # (4.7)
         vif = sum((x2 - mean(x2))^2) / sum(r^2),
         R2 = 1 - sum(long$e^2) / SCT,
         R2_ajuste = 1 - s2 / (SCT / (n - 1)),    # (4.9)
         humain_sans_ven = mco(X[v, ], y[v])$b[[3]],
         residu_algerie = long$e[p$iso == "DZA"])
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
