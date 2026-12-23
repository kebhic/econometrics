# Observations influentes et estimation robuste, équations (7.1) à (7.9), R de base
diagnostic <- function(x, y) {
  X <- cbind(1, x); n <- nrow(X); k <- 2; A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y))
  e <- drop(y - X %*% b); h <- rowSums((X %*% A) * X); s2 <- sum(e^2) / (n - k)      # (7.1)
  sans <- b[[2]] - drop(X %*% A[, 2]) * e / (1 - h)                                 # (7.2)
  si2 <- (sum(e^2) - e^2 / (1 - h)) / (n - k - 1)
  list(b = b, et = sqrt(s2 * A[2, 2]), hc3 = sqrt(sum((drop(X %*% A[, 2]) * e / (1 - h))^2)), h = h, sans = sans,
       t = e / sqrt(si2 * (1 - h)), cook = e^2 * h / (k * s2 * (1 - h)^2))          # (7.3), (7.4)
}
echelle <- function(e) median(abs(e - median(e))) / 0.6744897501960817              # (7.8)
theil <- function(x, y) {                                                           # (7.9)
  p <- combn(length(x), 2); dx <- x[p[2, ]] - x[p[1, ]]; dy <- y[p[2, ]] - y[p[1, ]]
  b <- median((dy / dx)[dx != 0]); c(median(y - b * x), b)
}
mestim <- function(x, y, b, poids, s = NULL) {                                      # (7.5), pondérations répétées
  X <- cbind(1, x)
  for (i in 1:2000) {
    e <- drop(y - X %*% b); w <- poids(e / (if (is.null(s)) echelle(e) else s))
    a <- drop(solve(crossprod(X * w, X), crossprod(X * w, y))); fini <- max(abs(a - b)) < 1e-13; b <- a
    if (fini) break
  }
  list(b = b, w = w)
}
huber <- function(u) pmin(1, 1.345 / pmax(abs(u), 1e-300))                          # (7.6)
tukey <- function(u) ifelse(abs(u) < 4.685, (1 - (u / 4.685)^2)^2, 0)               # (7.7)
robustes <- function(x, y) {
  t0 <- theil(x, y); s <- echelle(y - t0[1] - t0[2] * x)
  list(theil = t0[2], huber = mestim(x, y, diagnostic(x, y)$b, huber)$b[[2]], tukey = mestim(x, y, t0, tukey, s))
}
d <- read.csv("../donnees/pays_2019.csv"); x <- d$pib_hab; y <- d$conso_hab
m <- diagnostic(x, y); r <- robustes(x, y); q <- which(d$iso == "QAT"); i <- which(d$iso == "IRL")
reste <- !d$iso %in% c("QAT", "IRL", "MAC")
l <- diagnostic(log(x), log(y)); rl <- robustes(log(x), log(y))
w <- read.csv("../donnees/wilayas_2008.csv"); u <- w$urbanisation; a <- w$analphabetisme
mw <- diagnostic(u, a); rw <- robustes(u, a)
res <- c(pente = m$b[[2]], pente_et = m$et, pente_hc3 = m$hc3, qatar_levier = m$h[[q]], qatar_t = m$t[[q]],
         qatar_cook = m$cook[[q]], sans_qatar = m$sans[[q]], irlande_cook = m$cook[[i]], sans_irlande = m$sans[[i]],
         sans_trois = diagnostic(x[reste], y[reste])$b[[2]], theil = r$theil, huber = r$huber, tukey = r$tukey$b[[2]],
         poids_faibles = sum(r$tukey$w < 0.05), log_mco = l$b[[2]], log_sans_trois = diagnostic(log(x[reste]), log(y[reste]))$b[[2]],
         log_tukey = rl$tukey$b[[2]], wil_mco = mw$b[[2]], wil_cook = max(mw$cook), wil_huber = rw$huber, wil_tukey = rw$tukey$b[[2]])
cat(sprintf("%-16s %.10g\n", names(res), res), sep = "")
