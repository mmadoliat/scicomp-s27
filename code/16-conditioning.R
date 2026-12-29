# MSSC 6000 Scientific Computing: Conditioning and Stability
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/16-conditioning.html
# Run it from top to bottom in a fresh session.

library(knitr)
library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Two Labs, One Experiment ----------------------------------------------------

A <- rbind(c(1, 1), c(1, 1.0001))
rbind(lab1 = solve(A, c(2, 2.0001)), lab2 = solve(A, c(2, 2.0002)))


# Nearly Parallel Lines -------------------------------------------------------

A_good <- rbind(c(1, 1), c(1, -1)); A_bad <- rbind(c(1, 1), c(1, 1.15))
delta <- round(0.1 * sin(seq(0, 2 * pi, length.out = 17)), 4) + 0
draw_system <- function(A, k, lab) {
  b0 <- rowSums(A); S <- sapply(delta[1:k], function(d) solve(A, b0 + c(0, d)))
  plot(NULL, xlim = c(0, 2), ylim = c(0, 2), xlab = "x", ylab = "y", cex.lab = 1.6, cex.axis = 1.4, asp = 1)
  abline(b0[2] / A[2, 2], -A[2, 1] / A[2, 2], col = "#e3641455", lwd = 3, lty = 2)
  abline(b0[1] / A[1, 2], -A[1, 1] / A[1, 2], col = "#003366", lwd = 5)
  abline((b0[2] + delta[k]) / A[2, 2], -A[2, 1] / A[2, 2], col = "#e36414", lwd = 5)
  points(S[1, ], S[2, ], pch = 21, bg = "#A7D5E8", col = "#003366", cex = 2.1, lwd = 1.5)
  points(S[1, k], S[2, k], pch = 21, bg = "#FFCC00", cex = 3.2, lwd = 2)
  move <- sqrt(sum((S[, k] - 1)^2))
  title(sprintf("%s: moved by %.2f", lab, move), cex.main = 1.6)
}
for (k in seq_along(delta)) {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 2.2, 0))
  draw_system(A_good, k, "Crossing at a right angle"); draw_system(A_bad, k, "Nearly parallel")
  mtext(sprintf("Shift the right-hand side of the orange line by %+.3f. Where does the solution go?", delta[k]),
        outer = TRUE, cex = 1.9, font = 2)
}


# The Condition Number of a Function ------------------------------------------

x <- c(2, 30, 1.001, 0.9999)
kap <- c(0.5, abs(x[2]), 1 / abs(log(x[3])), x[4] / abs(1 - x[4]))
tab <- data.frame(Function = c("$\\sqrt{x}$", "$e^x$", "$\\log x$", "$1-x$"),
                  k = c("$\\tfrac12$", "$\\lvert x\\rvert$", "$1/\\lvert\\log x\\rvert$", "$\\lvert x\\rvert/\\lvert 1-x\\rvert$"),
                  At = sprintf("$x=%s$", format(x, drop0trailing = TRUE, trim = TRUE)), Value = format(signif(kap, 4), drop0trailing = TRUE, trim = TRUE),
                  Verdict = c("excellent", "loses 1 to 2 digits", "loses 3 digits", "loses 4 digits"))
names(tab)[2] <- "$\\kappa_f(x)$"; names(tab)[4] <- "$\\kappa$ there"
kable(tab, align = "lllll")


# Measure the Sensitivity Yourself --------------------------------------------

sensitivity <- function(f, x, rel = 1e-8, reps = 200) {
  y <- f(x)
  change <- replicate(reps, abs(f(x * (1 + rel * runif(1, -1, 1))) / y - 1))
  max(change) / rel                      # worst observed amplification
}
set.seed(6017)
c(sqrt = sensitivity(sqrt, 2), exp = sensitivity(exp, 30),
  log = sensitivity(log, 1.001), one_minus = sensitivity(function(x) 1 - x, 0.9999))


# The Condition Number of a Linear System -------------------------------------

sapply(list(right_angle = A_good, nearly_parallel = A_bad, two_labs = A),
       kappa, exact = TRUE)


# Forward and Backward Error --------------------------------------------------

par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(0, 18), ylim = c(0, 4.2), axes = FALSE, xlab = "", ylab = "")
th <- seq(0, 2 * pi, length.out = 200)
polygon(2.7 + 2.7 * cos(th), 1.85 + 1.75 * sin(th), col = "#A7D5E855", border = "#003366", lwd = 2)
polygon(15.3 + 2.7 * cos(th), 1.85 + 1.75 * sin(th), col = "#FFCC0044", border = "#003366", lwd = 2)
text(c(2.7, 15.3), 3.95, c("problems (data)", "answers"), cex = 1.7, font = 2)
arrows(3.8, 2.7, 14.1, 2.7, lwd = 4, length = 0.15, col = "#003366"); text(9, 3, "exact solution", cex = 1.5, col = "#003366")
arrows(3.8, 2.6, 14.1, 1.15, lwd = 4, length = 0.15, col = "#e36414"); text(10.2, 2.1, "your algorithm", cex = 1.5, col = "#e36414", srt = -8)
arrows(3.8, 1, 14.1, 1, lwd = 3, length = 0.15, col = "#003366", lty = 2); text(9, 0.65, "exact solution of a nearby problem", cex = 1.4, col = "#003366")
points(c(3.5, 14.4, 14.4, 3.5), c(2.7, 2.7, 1, 1), pch = 19, cex = 2.6, col = c("#003366", "#003366", "#e36414", "#003366"))
text(c(3.05, 14.85, 14.85, 2.6), c(2.7, 2.7, 1, 1), c("d", "x", expression(hat(x)), expression(d + Delta * d)), cex = 1.8)
arrows(3.5, 2.45, 3.5, 1.25, code = 3, lwd = 4, length = 0.1, col = "#F26BAA"); text(3.4, 1.85, "backward error", pos = 2, cex = 1.4, col = "#c03a7a", font = 2)
arrows(14.4, 2.45, 14.4, 1.25, code = 3, lwd = 4, length = 0.1, col = "#F26BAA"); text(14.5, 1.85, "forward error", pos = 4, cex = 1.4, col = "#c03a7a", font = 2)


# A Perfect Residual, a Useless Answer ----------------------------------------

hilbert <- function(n) outer(1:n, 1:n, function(i, j) 1 / (i + j - 1))
norm2   <- function(v) sqrt(sum(v^2))
report <- sapply(c(4, 6, 8, 10, 12), function(n) {
  H <- hilbert(n); x <- rep(1, n); b <- H %*% x
  x_hat <- solve(H, b, tol = 0)               # tol = 0: do not stop, we want to see it
  c(n = n, kappa = kappa(H, exact = TRUE), residual = norm2(b - H %*% x_hat) / norm2(b),
    error = norm2(x_hat - x) / norm2(x))
})
t(signif(report, 2))


# A Report, Not Just an Answer ------------------------------------------------

solve_report <- function(A, b) {
  x <- solve(A, b, tol = 0)
  residual <- sum(abs(b - A %*% x)) / sum(abs(b))
  list(solution = x, residual = residual, rcond = rcond(A),
       error_bound = max(residual, .Machine$double.eps) / rcond(A))
}
str(solve_report(hilbert(8), rowSums(hilbert(8)))[-1])


# An AI Checked Its Own Answer ------------------------------------------------

ai <- local({
  A <- hilbert(10); b <- rowSums(A); x <- solve(A, b)
  c(residual = norm2(b - A %*% x) / norm2(b), kappa = kappa(A, exact = TRUE))
})


# The Quadratic Formula, Done Right -------------------------------------------

textbook_roots <- function(a, b, c) {
  d <- sqrt(b^2 - 4 * a * c)
  c((-b + d) / (2 * a),
    (-b - d) / (2 * a))
}
textbook_roots(1, 1e8, 1)

quadratic_roots <- function(a, b, c) {
  d <- sqrt(b^2 - 4 * a * c)
  s <- if (b >= 0) 1 else -1
  q <- -(b + s * d) / 2
  c(q / a, c / q)
}
quadratic_roots(1, 1e8, 1)


# A Recurrence That Explodes --------------------------------------------------

forward <- numeric(40)
forward[1] <- 1 - (1 - exp(-1))    # I_1
for (n in 2:40)
  forward[n] <- 1 - n * forward[n - 1]

backward <- numeric(40)            # I_40 = 0
for (n in 40:2)
  backward[n - 1] <- (1 - backward[n]) / n

show <- c(5, 10, 15, 17, 18, 20)
data.frame(n = show, forward = signif(forward[show], 4), backward = signif(backward[show], 4), bound = signif(1 / (show + 1), 4))


# Solve, Do Not Invert --------------------------------------------------------

H <- hilbert(10); x <- rep(1, 10); b <- H %*% x
x_solve <- solve(H, b, tol = 0)
x_inv   <- solve(H, tol = 0) %*% b
sapply(list(solve = x_solve, inverse = x_inv), function(z)
  c(residual = norm2(b - H %*% z) / norm2(b), error = norm2(z - x) / norm2(x)))


# Least Squares: Leave It to QR -----------------------------------------------

try(year <- 2000:2026)
try(y <- 5 + 0.3 * (year - 2013) + 0.02 * (year - 2013)^2)
try(X <- cbind(1, year, year^2))
try(c(kappa_X = kappa(X, exact = TRUE), kappa_XtX = kappa(crossprod(X), exact = TRUE)))
try(solve(crossprod(X), crossprod(X, y)))

Z <- cbind(1, year - 2013, (year - 2013)^2)
c(kappa_Z = kappa(Z, exact = TRUE), beta = solve(crossprod(Z), crossprod(Z, y)))


# How Small Should the Step Be? -----------------------------------------------

h <- 10^seq(-15, 0, by = 0.1); u <- 2^-53
fw <- abs((sin(1 + h) - sin(1)) / h - cos(1)); ce <- abs((sin(1 + h) - sin(1 - h)) / (2 * h) - cos(1))
par(mar = c(5, 6.5, 3, 1))
plot(h, fw, log = "xy", pch = 19, col = "#e36414", ylim = c(1e-12, 1), cex.lab = 1.6, xaxt = "n", yaxt = "n",
     xlab = "step h", ylab = "", main = "Derivative of sin(x) at x = 1", cex.main = 1.6)
mtext("absolute error", side = 2, line = 4.6, cex = 1.6)
axis(1, at = 10^c(-15, -10, -5, 0), labels = expression(10^-15, 10^-10, 10^-5, 1), cex.axis = 1.5)
axis(2, at = 10^c(-12, -8, -4, 0), labels = expression(10^-12, 10^-8, 10^-4, 1), cex.axis = 1.5, las = 1)
points(h, ce, pch = 19, col = "#003366")
lines(h, h / 2 * sin(1) + 2 * u * sin(1) / h, lwd = 3, col = "#e36414"); lines(h, h^2 / 6 * cos(1) + u * sin(1) / h, lwd = 3, col = "#003366")
legend("bottomleft", c("forward", "central", "error model"), pch = c(19, 19, NA), lty = c(NA, NA, 1), lwd = 3,
       col = c("#e36414", "#003366", "grey40"), cex = 1.5, bg = "white", box.col = "white")


# Group Activity: Who Is Guilty? ----------------------------------------------

exp_series <- function(x, K = 150) sum(c(1, cumprod(x / (1:K))))
simpson_v1 <- function(f, a, b, n) {
  x <- seq(a, b, length.out = n + 1)
  w <- c(1, rep(c(4, 2), length.out = n))
  (b - a) / (3 * n) * sum(w * f(x))
}
err_v1 <- sapply(c(8, 16, 32), function(n) abs(simpson_v1(exp, 0, 1, n) - (exp(1) - 1)))


# Checking Case A: Two Copies of One Variable ---------------------------------

set.seed(6047)
cm   <- rnorm(40, 172, 9); inch <- round(cm / 2.54, 1)        # the same height, twice
kg   <- 0.9 * cm - 85 + rnorm(40, sd = 6)
full <- lm(kg ~ cm + inch)
k    <- which.max(abs(dfbeta(full)[, "cm"]))                  # most influential person
less <- lm(kg ~ cm + inch, subset = -k)
rbind(all_40 = coef(full), without_k = coef(less))
c(kappa = kappa(model.matrix(full), exact = TRUE),
  change_in_fit = max(abs(predict(less, data.frame(cm, inch)) - fitted(full))))


# Checking Case B: The Series for exp(-30) ------------------------------------

exp_series <- function(x, K = 150) sum(c(1, cumprod(x / (1:K))))
c(series = exp_series(-30), reciprocal = 1 / exp_series(30), exact = exp(-30))

k <- 0:90; term <- exp(k * log(30) - lgamma(k + 1))
par(mar = c(4.6, 6, 0.8, 1))
plot(k, term, log = "y", type = "h", lwd = 6, col = ifelse(k %% 2 == 0, "#003366", "#e36414"), yaxt = "n", ylim = c(1e-14, 1e13),
     xlab = "k", ylab = "", xlim = c(0, 132), cex.lab = 1.6, cex.axis = 1.5)
mtext("size of term k", side = 2, line = 4.3, cex = 1.6)
axis(2, at = 10^c(-12, -6, 0, 6, 12), labels = expression(10^-12, 10^-6, 1, 10^6, 10^12), las = 1, cex.axis = 1.4)
abline(h = exp(-30), lwd = 4, lty = 2, col = "#F26BAA"); abline(h = max(term) * 2^-53, lwd = 4, lty = 3, col = "grey40")
text(114, c(exp(-30) * 60, max(term) * 2^-53 * 60), c("the answer", "rounding error of the largest term"), cex = 1.25, font = 2,
     col = c("#c03a7a", "grey30"))
legend("topright", c("positive", "negative"), fill = c("#003366", "#e36414"), cex = 1.5, bty = "n", horiz = TRUE)


# Checking Case C: The Convergence Order --------------------------------------

w_v1 <- function(n) c(1, rep(c(4, 2), length.out = n))            # 1 4 2 4 2 ... 4 2
w_v2 <- function(n) c(1, rep(c(4, 2), length.out = n - 1), 1)     # 1 4 2 4 2 ... 4 1
error <- function(n, w)                               # Simpson for exp(x) on [0, 1]
  abs(sum(w(n) * exp(seq(0, 1, length.out = n + 1))) / (3 * n) - (exp(1) - 1))
n <- c(4, 8, 16, 32)
order_of <- function(w) { e <- sapply(n, error, w = w); log2(e[-4] / e[-1]) }
cbind(n = n[-1], order_v1 = order_of(w_v1), order_v2 = order_of(w_v2))


# Into the Package: SciComp 0.0.16 --------------------------------------------

# (not run on the slide)
# test_that("the error bound is valid when the true solution is known", {
#   for (n in 2:9) {
#     H <- outer(1:n, 1:n, function(i, j) 1 / (i + j - 1))
#     r <- solve_report(H, rowSums(H))                    # true solution: all ones
#     expect_lte(sum(abs(r$solution - 1)) / n, r$error_bound)
#   }
# })

