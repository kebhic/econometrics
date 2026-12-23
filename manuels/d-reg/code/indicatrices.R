# Variables indicatrices et interactions, équations (7.2) à (7.8), R de base
p <- read.csv("../donnees/continents_2019.csv")
y <- log(p$pib / p$emploi)                        # production par travailleur
x <- log(p$capital / p$emploi)                    # capital par travailleur
D <- as.numeric(p$continent == "Afrique")         # (7.1)
n <- length(y)

mco <- function(X, y) {
  A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b)
  nu <- nrow(X) - ncol(X)
  list(b = b, V = sum(e^2) / nu * A, SCR = sum(e^2), nu = nu)
}
brut  <- mco(cbind(1, D), y)                      # (7.2)
net   <- mco(cbind(1, x, D), y)                   # (7.3)
libre <- mco(cbind(1, x, D, D * x), y)            # (7.4)
une   <- mco(cbind(1, x), y)                      # une seule droite
af    <- mco(cbind(1, x)[D == 1, ], y[D == 1])    # Afrique seule

m    <- mean(x[D == 1])                           # écart au capital moyen de l'Afrique
g    <- c(0, 0, 1, m)
ec   <- sum(g * libre$b)                          # (7.5)
et_e <- sqrt(drop(t(g) %*% libre$V %*% g))        # (7.6)
chow <- ((une$SCR - libre$SCR) / 2) / (libre$SCR / libre$nu)        # (7.7)

C  <- sapply(c("Amérique", "Asie", "Europe", "Océanie"), function(c) p$continent == c)
ct <- mco(cbind(1, C), y)                         # (7.2), référence : Afrique
Fc <- ((sum((y - mean(y))^2) - ct$SCR) / 4) / (ct$SCR / ct$nu)

res <- c(moy_autres = brut$b[[1]], moy_afrique = mean(y[D == 1]),
         ecart_brut = brut$b[[2]], et_brut = sqrt(brut$V[2, 2]),
         pourcent = 100 * (exp(brut$b[[2]]) - 1), # (7.8)
         ecart_net = net$b[[3]], et_net = sqrt(net$V[3, 3]),
         p_net = 2 * pt(-abs(net$b[[3]] / sqrt(net$V[3, 3])), net$nu),
         delta0 = libre$b[[3]], delta1 = libre$b[[4]],
         pente_afrique = libre$b[[2]] + libre$b[[4]], pente_separee = af$b[[2]],
         ecart_moyen = ec, et_ecart = et_e,
         F_chow = chow, p_chow = pf(chow, 2, libre$nu, lower.tail = FALSE),
         europe = ct$b[[4]], F_continents = Fc)
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
