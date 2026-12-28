# MSSC 6000 Scientific Computing: Gradient-Based Iteration
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/21-gradient.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# A Model Without a Formula ---------------------------------------------------

set.seed(6021)
n <- 200
age <- rnorm(n, 60, 8); marker <- rnorm(n, 2, 0.5)
y <- rbinom(n, 1, plogis(-7 + 0.08 * age + 1.2 * marker))

par(mar = c(4.5, 5, 0.5, 1))
plot(marker, age, pch = 21, bg = ifelse(y == 1, "#FFCC00", "#003366"), col = "grey30", cex = 2, xlab = "blood marker", ylab = "age (years)", cex.lab = 1.6, cex.axis = 1.4, bty = "l")
legend("topright", c("worked", "did not work"), pch = 21, pt.bg = c("#FFCC00", "#003366"), pt.cex = 2, cex = 1.4, bg = "white")


# The Gradient Step -----------------------------------------------------------

grad_descent <- function(f, grad, x0, step, tol = 1e-8, max_iter = 1000) {
  x <- x0;  path <- list(x0)
  for (k in seq_len(max_iter)) {
    g <- grad(x)
    if (sqrt(sum(g^2)) <= tol) break                # flat: we have arrived
    x <- x - step * g
    path[[k + 1]] <- x
  }
  list(solution = x, value = f(x), evals = k, path = do.call(rbind, path))
}

fit <- grad_descent(f = function(x) 2 * (x - 5)^2, grad = function(x) 4 * (x - 5),
                    x0 = 1, step = 0.1)
c(solution = fit$solution, evals = fit$evals)


# One Dimension, Completely ---------------------------------------------------

par(mar = c(4.5, 5, 0.5, 1)); k <- 0:12
plot(NULL, xlim = c(0, 12), ylim = c(-3.2, 3.2), xlab = "iteration k", ylab = expression(error ~ e[k]), cex.lab = 1.6, cex.axis = 1.4, bty = "l")
abline(h = 0, col = "grey60")
sty <- list(c(0.75, "#003366"), c(-0.75, "#e36414"), c(-1.1, "#F26BAA"))
for (z in sty) lines(k, as.numeric(z[1])^k, type = "o", pch = 19, lwd = 4, cex = 1.4, col = z[2])
legend("topleft", c("factor 0.75", "factor -0.75", "factor -1.1"), col = sapply(sty, `[`, 2), lwd = 4, pch = 19, cex = 1.5, bty = "n")


# Checking the Activity With Code ---------------------------------------------

tab <- t(sapply(c(0.05, 0.25, 0.4, 0.5, 0.6), function(s) {
  path <- sapply(0:20, function(k) 5 + (1 - 4 * s)^k * (1 - 5))      # our formula
  run  <- grad_descent(identity, function(x) 4 * (x - 5), 1, s, max_iter = 20)$path[, 1]
  stopifnot(all.equal(run, path[seq_along(run)]))
  c(step = s, factor = 1 - 4 * s, x1 = path[2], x2 = path[3], x20 = path[21])
}))
print(tab, digits = 4)

x <- c(10, 4, 6);  r <- diff(x)[2] / diff(x)[1]              # the detective case
c(factor = r, minimum = x[1] + diff(x)[1] / (1 - r), curvature = (1 - r) / 0.4)


# Does the Theory Predict the Computer? ---------------------------------------

A <- matrix(c(8, 3, 3, 3), 2);  b <- c(1, 2);  x_star <- solve(A, b)
lambda <- eigen(A)$values;  L <- max(lambda);  mu <- min(lambda)
predicted <- function(s) max(abs(1 - s * lambda))
observed  <- function(s, k = 40) {                     # error shrinkage in step 40
  path <- grad_descent(function(x) 0, function(x) drop(A %*% x - b), c(4, 4), s,
                       tol = 0, max_iter = k)$path
  err <- sqrt(colSums((t(path) - x_star)^2))
  err[k + 1] / err[k]
}

s <- c(small = 0.02, `1/L` = 1 / L, best = 2 / (L + mu), large = 0.2, too_large = 0.22)
round(rbind(step = s, predicted = sapply(s, predicted),
            observed = sapply(s, observed)), 4)


# Same Start, Three Step Sizes ------------------------------------------------

q  <- function(x) (10 * x[1]^2 + x[2]^2) / 2
dq <- function(x) c(10 * x[1], x[2])
s3 <- c(0.09, 0.19, 0.205)
paths <- lapply(s3, function(s) grad_descent(q, dq, c(4, 20), s, tol = 0, max_iter = 16)$path)
gx <- seq(-10, 10, length.out = 120); gy <- seq(-10, 22, length.out = 120)
gz <- outer(gx, gy, function(a, b) (10 * a^2 + b^2) / 2)
word <- c("shrinks in both directions", "jumps across, still converges", "jumps farther every time")
for (k in 0:16) {
  par(mfrow = c(1, 3), mar = c(4, 4.8, 3, 0.5), oma = c(0, 0, 2.6, 0))
  for (j in 1:3) {
    P <- paths[[j]][1:(k + 1), , drop = FALSE]
    contour(gx, gy, gz, levels = c(2, 10, 30, 70, 130, 220, 340, 480), drawlabels = FALSE, col = "#A7D5E8", lwd = 2, xlab = expression(x[1]), ylab = if (j == 1) expression(x[2]) else "",
            main = sprintf("s = %g: factors %.2f and %.2f", s3[j], 1 - 10 * s3[j], 1 - s3[j]), cex.main = 1.6, cex.lab = 1.6, cex.axis = 1.4)
    points(0, 0, pch = 8, cex = 2, lwd = 3, col = "#F26BAA")
    lines(P, lwd = 3, col = "#003366"); points(P, pch = 19, cex = 1.1, col = "#003366")
    points(P[k + 1, 1], P[k + 1, 2], pch = 21, cex = 2.6, bg = c("#FFCC00", "#FFCC00", "#e36414")[j], lwd = 2)
    text(0, -8, sprintf("f = %.1f: %s", q(P[k + 1, ]), word[j]), cex = 1.5)
  }
  mtext(if (k == 0) "Start at (4, 20). The limit is 2/L = 0.2. What will happen?" else sprintf("Iteration %d. Distance from the valley floor: %.2f (left), %.2f (middle), %.2f (right)", k, abs(paths[[1]][k + 1, 1]), abs(paths[[2]][k + 1, 1]), abs(paths[[3]][k + 1, 1])), outer = TRUE, cex = 1.3, font = 2)
}


# Conditioning Decides the Speed ----------------------------------------------

iterations <- function(kappa) {
  grad_descent(function(x) 0,
    grad = function(x) c(kappa, 1) * x,
    x0 = c(1, 1), step = 2 / (kappa + 1),
    tol = 1e-6, max_iter = 1e5)$evals - 1
}
kappa <- c("1" = 1, "10" = 10,
           "100" = 100, "1000" = 1000)
sapply(kappa, iterations)

par(mfrow = c(2, 1), mar = c(3, 3, 2.5, 0.5))
for (kp in c(2, 25)) {
  P <- grad_descent(function(x) 0, function(x) c(1, kp) * x, c(10, 10 / kp), 2 / (kp + 1), tol = 0, max_iter = 25)$path
  u <- seq(-3, 11, length.out = 150); w <- seq(-8, 8, length.out = 150) / sqrt(kp)
  contour(u, w, outer(u, w, function(a, b) a^2 + kp * b^2), levels = (c(1, 3, 5, 7, 9, 11, 13))^2, drawlabels = FALSE, col = "#A7D5E8", lwd = 2, main = bquote(kappa == .(kp) * ": 25 steps"), cex.main = 1.7, cex.axis = 1.2)
  lines(P, lwd = 3, col = "#003366"); points(P, pch = 19, cex = 0.9, col = "#003366"); points(0, 0, pch = 8, cex = 2, lwd = 3, col = "#e36414")
}


# Remedy 1: Momentum ----------------------------------------------------------

grad_descent <- function(f, grad, x0, step, momentum = 0, tol = 1e-8, max_iter = 1000) {
  x <- x0;  v <- 0 * x0;  path <- list(x0)
  for (k in seq_len(max_iter)) {
    g <- grad(x)
    if (sqrt(sum(g^2)) <= tol) break
    v <- momentum * v - step * g                    # new: a velocity with memory
    x <- x + v
    path[[k + 1]] <- x
  }
  list(solution = x, value = f(x), evals = k, path = do.call(rbind, path))
}


# What Momentum Buys ----------------------------------------------------------

with_momentum <- function(kappa) {
  r <- sqrt(kappa)
  grad_descent(function(x) 0,
    grad = function(x) c(kappa, 1) * x,
    x0 = c(1, 1), step = 4 / (r + 1)^2,
    momentum = ((r - 1) / (r + 1))^2,
    tol = 1e-6, max_iter = 1e5)$evals - 1
}
rbind(plain = sapply(kappa, iterations),
      momentum = sapply(kappa, with_momentum))

par(mfrow = c(2, 1), mar = c(3, 3, 2.5, 0.5)); kp <- 25
for (type in 1:2) {
  P <- if (type == 1) grad_descent(function(x) 0, function(x) c(1, kp) * x, c(10, 10 / kp), 2 / (kp + 1), tol = 0, max_iter = 25)$path else
    grad_descent(function(x) 0, function(x) c(1, kp) * x, c(10, 10 / kp), 4 / (sqrt(kp) + 1)^2, ((sqrt(kp) - 1) / (sqrt(kp) + 1))^2, tol = 0, max_iter = 25)$path
  u <- seq(-3, 11, length.out = 150); w <- seq(-6, 6, length.out = 150) / sqrt(kp)
  contour(u, w, outer(u, w, function(a, b) a^2 + kp * b^2), levels = (c(1, 3, 5, 7, 9, 11))^2, drawlabels = FALSE, col = "#A7D5E8", lwd = 2, main = c("plain, 25 steps", "momentum, 25 steps")[type], cex.main = 1.7, cex.axis = 1.2)
  lines(P, lwd = 3, col = "#003366"); points(P, pch = 19, cex = 0.9, col = "#003366"); points(0, 0, pch = 8, cex = 2, lwd = 3, col = "#e36414")
}


# Every Stopping Rule Can Be Fooled -------------------------------------------

stop_by_change <- function(s, tau = 1e-4) {             # (10 x1^2 + x2^2) / 2, minimum 0
  x <- c(4, 20);  size <- function(z) sqrt(sum(z^2))
  for (k in 1:1e5) {
    move <- s * dq(x);  x <- x - move
    if (size(move) <= tau * (1 + size(x))) return(c(iterations = k, f = q(x))) }
}
s <- c(0.1, 0.001, 0.00001)
print(data.frame(step = s, t(sapply(s, stop_by_change))), digits = 3)


# A Gradient Without Calculus -------------------------------------------------

num_grad <- function(f, x, h = 1e-6) {
  g <- numeric(length(x))
  for (j in seq_along(x)) {
    up <- down <- x;  up[j] <- x[j] + h;  down[j] <- x[j] - h
    g[j] <- (f(up) - f(down)) / (2 * h)
  }
  g
}
rbind(numerical = num_grad(q, c(4, 20)), analytic = dq(c(4, 20)))


# How Small Should h Be? ------------------------------------------------------

h  <- 10^seq(-1, -15, by = -0.25)
g1 <- function(x) exp(sin(x)); dg1 <- cos(1) * exp(sin(1))
forward <- abs((g1(1 + h) - g1(1)) / h - dg1)
central <- abs((g1(1 + h) - g1(1 - h)) / (2 * h) - dg1)

par(mar = c(4.5, 5.5, 0.5, 1))
plot(h, pmax(central, 1e-13), log = "xy", type = "o", pch = 19, lwd = 4, col = "#003366", ylim = c(1e-13, 1), xlab = "h", ylab = "absolute error", cex.lab = 1.6, cex.axis = 1.4, bty = "l")
lines(h, pmax(forward, 1e-13), type = "o", pch = 19, lwd = 4, col = "#e36414")
abline(v = .Machine$double.eps^c(1/3, 1/2), lty = 2, lwd = 2, col = c("#003366", "#e36414"))
legend("bottomleft", c("forward difference", "central difference"), col = c("#e36414", "#003366"), lwd = 4, pch = 19, cex = 1.5, bty = "n")


# The Objective and Its Gradient ----------------------------------------------

nll <- function(beta, X, y) {
  eta <- drop(X %*% beta)
  mean(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta)      # no overflow for large eta
}
nll_grad <- function(beta, X, y) {
  p <- plogis(drop(X %*% beta))
  drop(crossprod(X, p - y)) / length(y)
}


# Check the Gradient Before You Use It ----------------------------------------

grad_error <- function(f, grad, x, h = 1e-5, ...) {          # largest relative error
  a <- grad(x, ...);  b <- num_grad(function(z) f(z, ...), x, h)
  max(abs(a - b) / pmax(abs(a), abs(b), 1e-8))
}
bug_scale <- function(beta, X, y) length(y) * nll_grad(beta, X, y)      # forgot 1/n
bug_copy  <- function(beta, X, y) nll_grad(beta, X, y)[c(1, 2, 2)]      # wrong index
Z <- cbind(1, scale(age), scale(marker))                      # standardized predictors
set.seed(6021);  beta <- rnorm(3)                             # a random point, not 0
sapply(list(correct = nll_grad, forgot_1_over_n = bug_scale, wrong_index = bug_copy),
       function(g) grad_error(nll, g, beta, X = Z, y = y))


# Raw Data Against Standardized Data ------------------------------------------

X <- cbind(1, age, marker)
fit_logistic <- function(M, max_iter = 20000) {
  L   <- max(eigen(crossprod(M) / nrow(M))$values) / 4
  fit <- grad_descent(function(b) nll(b, M, y), function(b) nll_grad(b, M, y),
                      x0 = numeric(3), step = 1 / L, tol = 1e-6, max_iter = max_iter)
  c(kappa = kappa(crossprod(M), exact = TRUE), evals = fit$evals, nll = fit$value,
    grad_norm = sqrt(sum(nll_grad(fit$solution, M, y)^2)))
}
out <- rbind(raw = fit_logistic(X), standardized = fit_logistic(Z))
print(data.frame(out), digits = 4)

reference <- glm(y ~ age + marker, family = binomial, control = list(epsilon = 1e-12))
best_nll  <- as.numeric(-logLik(reference)) / n


# Newton in One Slide ---------------------------------------------------------

beta <- numeric(3)
for (k in 1:25) {
  p    <- plogis(drop(X %*% beta))                       # raw, badly scaled X
  g    <- nll_grad(beta, X, y)
  if (sqrt(sum(g^2)) < 1e-10) break
  beta <- beta - solve(crossprod(X, p * (1 - p) * X) / n, g)
}
rbind(newton = c(beta, updates = k - 1), glm = c(coef(reference), NA))


# Preview: Mini-Batches -------------------------------------------------------

set.seed(6021); N <- 20000
XB <- cbind(1, rnorm(N), rnorm(N)); yB <- rbinom(N, 1, plogis(drop(XB %*% c(0.5, 1, -2))))
target <- nll(coef(glm(yB ~ XB - 1, family = binomial)), XB, yB)
LB <- max(eigen(crossprod(XB) / N)$values) / 4
sgd <- function(s, m, passes) {
  b <- numeric(3); out <- NULL; done <- 0
  while (done < passes * N) {
    i <- if (m == N) seq_len(N) else sample.int(N, m)
    b <- b - s * nll_grad(b, XB[i, , drop = FALSE], yB[i]); done <- done + m
    if (m == N || (done / m) %% 10 == 0) out <- rbind(out, c(done / N, nll(b, XB, yB) - target))
  }
  rbind(c(0, log(2) - target), out)
}
full <- sgd(1 / LB, N, 15); b1 <- sgd(1, 50, 15); b2 <- sgd(0.1, 50, 15)
par(mar = c(4.5, 6, 0.5, 1))
plot(full, type = "o", pch = 19, lwd = 5, col = "#003366", log = "y", ylim = c(1e-7, 1), xlab = "passes through the data (epochs)", ylab = "distance to the minimum", cex.lab = 1.5, cex.axis = 1.4, bty = "l")
lines(b1, col = "#e36414", lwd = 2); lines(b2, col = "#F26BAA", lwd = 2); lines(full, type = "o", pch = 19, lwd = 5, col = "#003366")
legend("topright", c("all 20,000 rows, s = 1/L", "50 rows, s = 1", "50 rows, s = 0.1"), col = c("#003366", "#e36414", "#F26BAA"), lwd = 5, cex = 1.4, bty = "n")


# Into the Package: SciComp 0.0.21 --------------------------------------------

# (not run on the slide)
# test_that("the step size limit 2 / L is sharp", {              # L = 10
#   quad  <- function(x) (10 * x[1]^2 + x[2]^2) / 2
#   dquad <- function(x) c(10 * x[1], x[2])
#   ok  <- grad_descent(quad, dquad, c(4, 20), step = 0.199, max_iter = 5000)
#   bad <- grad_descent(quad, dquad, c(4, 20), step = 0.201, max_iter = 5000)
#   expect_true(ok$converged)
#   expect_gt(bad$value, quad(c(4, 20)))
# })

