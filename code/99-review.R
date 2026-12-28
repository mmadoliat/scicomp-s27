# MSSC 6000 Scientific Computing: Comprehensive Review
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/99-review.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Loading a Research Ship -----------------------------------------------------

ship <- list(w = c(7, 9, 3, 7, 5, 9, 2, 7, 9, 5), v = c(9, 14, 11, 15, 19, 18, 15, 11, 7, 12),
             C = matrix(0, 10, 10), W = 20)
pairs <- rbind(c(1, 3), c(2, 4), c(3, 9), c(4, 7), c(5, 7), c(6, 7), c(7, 10))
ship$C[pairs] <- 1; ship$C <- ship$C + t(ship$C)

cargo <- rbind(weight = ship$w, value = ship$v); colnames(cargo) <- LETTERS[1:10]
cargo


# Define the Problem Before You Solve It --------------------------------------

score <- function(z, p) {
  if (sum(z * p$w) > p$W || any(p$C[z == 1, z == 1] == 1)) return(-Inf)
  sum(z * p$v)
}
loads  <- as.matrix(expand.grid(rep(list(0:1), 10)))     # the oracle: all 1024 loads
values <- apply(loads, 1, score, p = ship)
c(feasible = sum(values > -Inf), best = max(values), ties = sum(values == max(values)))
LETTERS[which(loads[which.max(values), ] == 1)]


# Attack 1: Greedy ------------------------------------------------------------

greedy_load <- function(ord, p) {
  z <- integer(length(p$w))
  for (j in ord) {
    z[j] <- 1L
    if (score(z, p) == -Inf) z[j] <- 0L             # leave it on the pier
  }
  z }
rules <- list(per_ton = order(-ship$v / ship$w), by_value = order(-ship$v))
found <- sapply(rules, greedy_load, p = ship)
rbind(value = apply(found, 2, score, p = ship),
      load  = apply(found, 2, function(z) paste(LETTERS[which(z == 1)], collapse = "")))


# Attack 2: Branch, Prune, Bound ----------------------------------------------

bound <- function(rest, room, p) {
  rest  <- rest[order(-p$v[rest] / p$w[rest])]           # best value per ton first
  start <- cumsum(p$w[rest]) - p$w[rest]                 # tons loaded before each
  share <- pmin(1, pmax(0, room - start) / p$w[rest])    # 1, ..., 1, part, 0, ...
  sum(share * p$v[rest])
}
c(all_ten = bound(1:10, room = 20, ship), optimum = max(values))


# Attack 2: The Search --------------------------------------------------------

backtrack <- function(p, ord, use_bound = TRUE) {
  best <- 0; best_z <- 0 * p$w; nodes <- 0; n <- length(ord)
  visit <- function(k, z, room, value) {
    nodes <<- nodes + 1
    if (value > best) { best <<- value; best_z <<- z }
    if (k > n || use_bound && value + bound(ord[k:n], room, p) <= best) return(NULL)
    j <- ord[k]                                       # first load it, then leave it
    if (p$w[j] <= room && all(p$C[j, z == 1] == 0))
      visit(k + 1, replace(z, j, 1), room - p$w[j], value + p$v[j])
    visit(k + 1, z, room, value) }
  visit(1, best_z, p$W, 0); list(solution = best_z, value = best, nodes = nodes) }

by_value <- order(-ship$v)
c(value = backtrack(ship, by_value)$value, brute_force = 2^10,
  no_bound = backtrack(ship, by_value, FALSE)$nodes,
  bound_A_to_J = backtrack(ship, 1:10)$nodes,
  bound_by_value = backtrack(ship, by_value)$nodes)


# The Tree You Would Draw on Paper --------------------------------------------

ord <- by_value; best <- 0; lev <- 4; tree <- list()
walk <- function(k, z, room, value, x) {              # the same search, recording the top levels
  if (value > best) best <<- value
  cutoff <- k > 10 || value + bound(ord[k:10], room, ship) <= best
  if (k <= lev + 1) tree[[length(tree) + 1]] <<- data.frame(k = k, x = x, value = value, status = if (cutoff) "bound" else "open")
  if (cutoff) return(invisible())
  j <- ord[k]; h <- 0.5 / 2^k; heavy <- ship$w[j] > room; clash <- any(ship$C[j, z == 1] == 1)
  if (!heavy && !clash) walk(k + 1, replace(z, j, 1), room - ship$w[j], value + ship$v[j], x - h)
  else if (k <= lev) tree[[length(tree) + 1]] <<- data.frame(k = k + 1, x = x - h, value = NA, status = if (clash) "conflict" else "heavy")
  walk(k + 1, z, room, value, x + h)
}
walk(1, integer(10), 20, 0, 0.5); tree <- do.call(rbind, tree)
par(mar = c(0, 6, 0, 0))
plot(NULL, xlim = c(0, 1), ylim = c(-lev - 1.95, -0.7), axes = FALSE, xlab = "", ylab = "")
for (i in which(tree$k > 1)) { h <- 0.5 / 2^(tree$k[i] - 1)
  parent <- which(tree$k == tree$k[i] - 1 & (abs(tree$x - tree$x[i] - h) < 1e-9 | abs(tree$x - tree$x[i] + h) < 1e-9))[1]
  segments(tree$x[parent], -tree$k[parent], tree$x[i], -tree$k[i], col = "grey50", lwd = 2)
  if (tree$k[i] <= 3) text((tree$x[parent] + tree$x[i]) / 2, -tree$k[i] + 0.5, if (tree$x[i] < tree$x[parent]) "load" else "leave", cex = 1.7, pos = if (tree$x[i] < tree$x[parent]) 2 else 4) }
points(tree$x, -tree$k, pch = 21, cex = 7, lwd = 2, bg = c(open = "#A7D5E8", bound = "#F26BAA", conflict = "#e36414", heavy = "#FFCC00")[tree$status])
text(tree$x, -tree$k, ifelse(is.na(tree$value), "X", tree$value), cex = 1.5, font = 2)
text(-0.055, -(1:lev) - 0.5, paste0(LETTERS[ord[1:lev]], "?"), cex = 2, font = 2, xpd = NA, col = "#003366")
legend("bottom", c("value so far", "conflict", "too heavy", "bound"), pch = 21, pt.bg = c("#A7D5E8", "#e36414", "#FFCC00", "#F26BAA"), pt.cex = 3, cex = 1.5, horiz = TRUE, bty = "n")


# Attack 3: Simulated Annealing, the Code -------------------------------------

tweak <- function(z, p) {
  j <- sample.int(length(z), 1); z[j] <- 1 - z[j]
  if (z[j] == 1) z[p$C[j, ] == 1] <- 0                        # repair conflicts with j
  while (sum(z * p$w) > p$W) {                                # repair the weight
    others <- setdiff(which(z == 1), j)
    z[others[sample.int(length(others), 1)]] <- 0
  }
  z
}

anneal <- function(z, p, temp = 10, cooling = 0.99, steps = 500) {
  best <- z; trace <- numeric(steps)
  for (i in 1:steps) {
    y <- tweak(z, p); delta <- score(y, p) - score(z, p)
    if (delta >= 0 || runif(1) < exp(delta / temp)) z <- y
    if (score(z, p) > score(best, p)) best <- z
    temp <- cooling * temp; trace[i] <- score(best, p)
  }
  list(solution = best, value = trace[steps], trace = trace) }


# One Run Proves Nothing ------------------------------------------------------

set.seed(6099)
runs <- function(temp) replicate(100, anneal(integer(10), ship, temp = temp)$value)
table(hill_climbing = runs(1e-9))
table(annealing = runs(10))


# Same Problem, Four Methods, Side by Side ------------------------------------

record_nodes <- function(p, ord) {                             # best value after every node
  best <- 0; best_z <- integer(10); tr <- list()
  visit <- function(k, z, room, value) {
    if (value > best) { best <<- value; best_z <<- z }
    tr[[length(tr) + 1]] <<- best_z
    if (k > 10 || value + bound(ord[k:10], room, p) <= best) return(invisible()); j <- ord[k]
    if (p$w[j] <= room && all(p$C[j, z == 1] == 0)) visit(k + 1, replace(z, j, 1L), room - p$w[j], value + p$v[j])
    visit(k + 1, z, room, value)
  }
  visit(1, integer(10), p$W, 0); do.call(rbind, tr)
}
record_brute <- function() { b <- 0 * loads; cur <- 0; bz <- loads[1, ]
  for (i in 1:1024) { if (values[i] > cur) { cur <- values[i]; bz <- loads[i, ] }; b[i, ] <- bz }; b }
record_greedy <- function() { z <- integer(10); out <- matrix(0, 10, 10)
  for (i in 1:10) { j <- rules$per_ton[i]; z[j] <- 1L; if (score(z, ship) == -Inf) z[j] <- 0L; out[i, ] <- z }; out }
record_anneal <- function() { z <- best <- integer(10); temp <- 10; out <- matrix(0, 500, 10)
  for (i in 1:500) { y <- tweak(z, ship); d <- score(y, ship) - score(z, ship)
    if (d >= 0 || runif(1) < exp(d / temp)) z <- y
    if (score(z, ship) > score(best, ship)) best <- z
    temp <- 0.99 * temp; out[i, ] <- best }; out }
set.seed(6099)
tr <- list("brute force" = record_brute(), greedy = record_greedy(), backtracking = record_nodes(ship, by_value), annealing = record_anneal())
val <- lapply(tr, function(m) apply(m, 1, score, p = ship)); mcol <- c("grey45", "#e36414", "#F26BAA", "#003366")
draw_race <- function(k) {
  layout(matrix(1:2, 1), widths = c(5, 4)); par(oma = c(0, 0, 3, 0), mar = c(5, 5.5, 1, 1))
  plot(NULL, xlim = c(1, 1024), ylim = c(0, 62), log = "x", xlab = "loads evaluated (log scale)", ylab = "best value so far", cex.lab = 1.7, cex.axis = 1.5, las = 1)
  abline(h = max(values), lty = 2, lwd = 2, col = "grey60"); text(1, 60, "optimum 57", pos = 4, cex = 1.5, col = "grey40")
  for (m in 1:4) { s <- val[[m]]; e <- min(k, length(s)); lines(1:e, s[1:e], type = "s", lwd = 5, col = mcol[m]); points(e, s[e], pch = if (k >= length(s)) 15 else 21, bg = mcol[m], col = mcol[m], cex = 2.5) }
  par(mar = c(5, 9, 1, 5))
  plot(NULL, xlim = c(0.5, 10.5), ylim = c(0.4, 4.6), axes = FALSE, xlab = "best load so far", ylab = "", cex.lab = 1.7)
  axis(1, 1:10, LETTERS[1:10], tick = FALSE, cex.axis = 1.6, line = -1, gap.axis = 0)
  for (m in 1:4) { e <- min(k, nrow(tr[[m]])); z <- tr[[m]][e, ]
    rect(1:10 - 0.45, 5 - m - 0.32, 1:10 + 0.45, 5 - m + 0.32, col = ifelse(z == 1, mcol[m], "#EEEEEE"), border = NA)
    mtext(names(tr)[m], 2, 0.3, at = 5 - m, las = 1, cex = 1.35, col = mcol[m], font = 2)
    mtext(val[[m]][e], 4, 0.5, at = 5 - m, las = 1, cex = 1.7, font = 2) }
  done <- names(tr)[sapply(tr, nrow) <= k]
  mtext(sprintf("After %d evaluation%s: %s", k, if (k == 1) "" else "s", if (length(done)) paste(paste(done, collapse = ", "), if (length(done) == 1) "has finished" else "have finished") else "nobody has finished"), 3, 0.7, outer = TRUE, cex = 1.7, font = 2)
}
for (k in c(1, 2, 3, 5, 8, 10, 20, 40, 60, 100, 200, 500, 1024)) draw_race(k)


# When Nobody Knows the Optimum -----------------------------------------------

set.seed(6099); n <- 40
fleet <- list(w = sample(2:9, n, TRUE), v = sample(3:20, n, TRUE), W = 60)
fleet$C <- matrix(0, n, n)
fleet$C[upper.tri(fleet$C)] <- rbinom(n * (n - 1) / 2, 1, 0.15)     # 15% of the pairs
fleet$C <- fleet$C + t(fleet$C)
sa <- replicate(20, anneal(integer(n), fleet, cooling = 0.998, steps = 4000)$value)
c(greedy = score(greedy_load(order(-fleet$v / fleet$w), fleet), fleet),
  sa = quantile(sa, c(0, 0.5, 1)), upper_bound = bound(1:n, fleet$W, fleet))


# Numerical Reliability in Four Questions -------------------------------------

0.1 + 0.2 == 0.3
isTRUE(all.equal(0.1 + 0.2, 0.3))

x <- 1e-8
c(bad  = (1 - cos(x)) / x^2,
  good = 2 * sin(x / 2)^2 / x^2)

H <- 1 / outer(1:10, 0:9, "+")   # Hilbert
b <- H %*% rep(1, 10)
x_hat <- solve(H, b)
c(residual = max(abs(H %*% x_hat - b)),
  error    = max(abs(x_hat - 1)),
  kappa    = kappa(H, exact = TRUE))


# Iterative Methods on One Slide ----------------------------------------------

ceiling(log(1e-10) / log(0.85))                 # PageRank steps until 0.85^k < 1e-10
descend <- function(eta, x = 1) { for (k in 1:20) x <- x - eta * 4 * x; x }  # 2 x^2
sapply(c("0.1" = 0.1, "0.45" = 0.45, "0.5" = 0.5, "0.55" = 0.55), descend)


# Performance: Measure, Then Decide -------------------------------------------

speedup <- function(share, factor) 1 / ((1 - share) + share / factor)
c(hot_line = speedup(0.90, 100), cold_line = speedup(0.10, 100))    # 100 times faster


# From Raw Inputs to a Prediction ---------------------------------------------

encode <- function(
    temp, h, sky, weekend, rides) {
  a <- 2 * pi * h / 24
  c((temp - 12) / 9,
    sin(a), cos(a), sky == 1:4,
    weekend, log1p(rides) - 2)
}
rides <- rep(5, 24)
length(encode(20, 23, 2, 0, rides))


# One Training Step -----------------------------------------------------------

set.seed(6099)
X  <- matrix(rnorm(8 * 3), 8); Y <- diag(2)[rep(1:2, 4), ]   # 8 cases, 2 classes
W1 <- matrix(rnorm(12), 3, 4); W2 <- matrix(rnorm(8), 4, 2)  # no biases here
forward <- function(W1, W2) {
  H <- pmax(X %*% W1, 0); E <- exp(H %*% W2); P <- E / rowSums(E)
  list(H = H, P = P, loss = -mean(log(P[Y == 1]))) }
old <- forward(W1, W2)                                       # 1. forward, 2. loss
G2  <- crossprod(old$H, old$P - Y) / 8                       # 3. backward: last layer
G1  <- crossprod(X, ((old$P - Y) %*% t(W2)) * (old$H > 0)) / 8         # then the first
new <- forward(W1 - 0.1 * G1, W2 - 0.1 * G2)                 # 4. gradient step
c(before = old$loss, after = new$loss)

