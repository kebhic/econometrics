# Multicolinéarité, équations (1.2) à (1.6), R de base
d <- read.csv("../donnees/longley.csv")
y <- d$emploi; X <- as.matrix(d[, c("pnb", "deflateur", "chomeurs", "armee", "population", "annee")])

mco <- function(X, y) {                           # variables centrées, décomposition QR
  Xc <- scale(X, scale = FALSE); q <- qr(Xc); b <- qr.coef(q, y - mean(y))
  e <- y - mean(y) - drop(Xc %*% b); nu <- length(y) - ncol(X) - 1
  list(b = b, SCR = sum(e^2), nu = nu, V = sum(e^2) / nu * chol2inv(qr.R(q)))
}
vif <- function(X) diag(solve(cor(X)))            # (1.4)

m  <- mco(X, y)
v  <- vif(X)
l  <- eigen(cor(X), symmetric = TRUE)$values      # valeurs propres
m3 <- mco(X[, c("pnb", "chomeurs", "armee")], y)  # trois variables
F3 <- ((m3$SCR - m$SCR) / 3) / (m$SCR / m$nu)     # faut-il garder les trois autres ?
s62 <- mco(X[-16, ], y[-16])                      # sans l'année 1962

# Production de 144 pays : l'effet total est plus précis que chaque effet
p <- read.csv("../donnees/production_2019.csv", na.strings = "")
P <- cbind(log(p$capital), log(p$emploi), log(p$capital_humain))
g <- mco(P, log(p$pib)); a <- c(1, 1, 0); w <- c(1, -1, 0)

res <- c(vif_pnb = v[["pnb"]], vif_annee = v[["annee"]], vif_armee = v[["armee"]],
         kappa = sqrt(max(l) / min(l)),           # (1.6)
         pnb_6 = m$b[[1]], et_6 = sqrt(m$V[1, 1]), pnb_3 = m3$b[[1]], et_3 = sqrt(m3$V[1, 1]),
         vif_3 = vif(X[, c("pnb", "chomeurs", "armee")])[[1]],
         F_trois = F3, p_trois = pf(F3, 3, m$nu, lower.tail = FALSE),
         popul = m$b[[5]], popul_62 = s62$b[[5]],
         vif_capital = vif(P)[1], capital = g$b[1], et_capital = sqrt(g$V[1, 1]),
         et_emploi = sqrt(g$V[2, 2]), somme = sum(a * g$b),
         et_somme = sqrt(drop(a %*% g$V %*% a)),  # (1.5)
         et_ecart = sqrt(drop(w %*% g$V %*% w)))
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
