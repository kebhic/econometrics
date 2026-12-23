# Théorème de Gauss-Markov, équations (5.3) à (5.7), R de base
m <- read.csv("../donnees/engel.csv")
m <- m[order(m$revenu), ]
x <- m$revenu; y <- m$alimentation; n <- length(x)

# Trois pentes linéaires en y : trois listes de poids
w_mco     <- (x - mean(x)) / sum((x - mean(x))^2)
w_extreme <- c(-1, rep(0, n - 2), 1) / (x[n] - x[1])
h   <- n %/% 2; bas <- 1:h; haut <- (n - h + 1):n
w_groupes <- numeric(n)
w_groupes[haut] <- 1; w_groupes[bas] <- -1
w_groupes <- w_groupes / (sum(x[haut]) - sum(x[bas]))
W <- cbind(mco = w_mco, extreme = w_extreme, groupes = w_groupes)

pente  <- drop(crossprod(W, y))                   # estimations
stopifnot(abs(colSums(W)) < 1e-9, abs(crossprod(W, x) - 1) < 1e-9)   # (5.3)
v      <- colSums(W^2)                            # variance / sigma^2
d      <- w_groupes - w_mco

# Si V(u_i | x) est proportionnelle à x_i^2 : moindres carrés pondérés
X   <- cbind(1, x); P <- 1 / x^2
A   <- solve(crossprod(X))
V_mco <- A %*% crossprod(X * x) %*% A             # (5.6)
V_mcp <- solve(crossprod(X, X * P))               # (5.7)
b_mcp <- drop(V_mcp %*% crossprod(X, y * P))

res <- c(pente_mco = pente[[1]], pente_extreme = pente[[2]], pente_groupes = pente[[3]],
         rapport_extreme = v[[2]] / v[[1]], rapport_groupes = v[[3]] / v[[1]],
         pythagore = (v[[1]] + sum(d^2)) / v[[3]],                 # (5.5)
         constante_mcp = b_mcp[[1]], pente_mcp = b_mcp[[2]],
         rapport_mco_mcp = V_mco[2, 2] / V_mcp[2, 2])
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
