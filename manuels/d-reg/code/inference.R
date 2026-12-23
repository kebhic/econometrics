# Inférence, équations (6.4) à (6.11), R de base
p <- read.csv("../donnees/production_2019.csv")
y <- log(p$pib)
X <- cbind(1, log(p$capital), log(p$emploi), log(p$capital_humain))
n <- nrow(X); k <- ncol(X); nu <- n - k

mco <- function(X, y) {
  A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b)
  list(A = A, b = b, e = e, SCR = sum(e^2), et = sqrt(sum(e^2) / (nrow(X) - ncol(X)) * diag(A)))
}
m   <- mco(X, y)
s2  <- m$SCR / nu
HC1 <- n / nu * m$A %*% crossprod(X * m$e) %*% m$A

# Student : le capital humain a-t-il un effet ?
t_cl <- m$b[4] / m$et[4]                          # (6.4)
t_rb <- m$b[4] / sqrt(HC1[4, 4])                  # (6.11)
crit <- qt(0.975, nu)

# Rendements constants : capital + emploi = 1
a    <- c(0, 1, 1, 0)
som  <- sum(a * m$b)
et_s <- sqrt(s2 * drop(t(a) %*% m$A %*% a))

# Fisher : rendements constants ET aucun effet du capital humain
SCR0 <- mco(cbind(1, X[, 2] - X[, 3]), y - X[, 3])$SCR
F2   <- ((SCR0 - m$SCR) / 2) / s2                 # (6.6)
R    <- rbind(a, c(0, 0, 0, 1)); d <- R %*% m$b - c(1, 0)
Fw   <- drop(t(d) %*% solve(s2 * R %*% m$A %*% t(R), d)) / 2        # (6.7)

v  <- p$iso != "VEN"; sv <- mco(X[v, ], y[v])     # sans le Venezuela
res <- c(humain = m$b[4], et = m$et[4], t = t_cl, p_valeur = 2 * pt(-abs(t_cl), nu),
         critique = crit, ic_bas = m$b[4] - crit * m$et[4], ic_haut = m$b[4] + crit * m$et[4],
         t_robuste = t_rb, p_robuste = 2 * pt(-abs(t_rb), nu),
         somme = som, et_somme = et_s, p_somme = 2 * pt(-abs(som - 1) / et_s, nu),
         F_scr = F2, F_wald = Fw, p_F = pf(F2, 2, nu, lower.tail = FALSE),
         humain_sans_ven = sv$b[4], et_sans_ven = sv$et[4])
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
