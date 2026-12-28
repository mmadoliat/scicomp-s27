# MSSC 6000 Scientific Computing: Diagnostic Visualization
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/23-diagnostics.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Three Runs, One Number ------------------------------------------------------

mu <- c("#003366", "#e36414", "#F26BAA", "#5aa9c9", "#FFCC00", "#777777")
grad_descent <- function(f, grad, x0, step = 0.1, momentum = 0, max_iter = 100) {
  x <- x0; v <- 0 * x0; value <- f(x0)
  for (k in seq_len(max_iter)) {
    v <- momentum * v - step * grad(x)
    x <- x + v
    value[k + 1] <- f(x)
  }
  list(solution = x, value = f(x), evals = max_iter,
       trace = data.frame(iter = 0:max_iter, value = value))
}
f <- function(x) (x[1]^2 + 20 * x[2]^2) / 2
g <- function(x) c(x[1], 20 * x[2])
x0 <- c(4, 2)
gap <- function(s) grad_descent(f, g, x0, step = s)$value - 0.05
run_A <- grad_descent(f, g, x0, step = uniroot(gap, c(0.005, 0.05), tol = 1e-12)$root)
run_B <- grad_descent(f, g, x0, step = uniroot(gap, c(0.0953, 0.1), tol = 1e-12)$root)
run_C <- grad_descent(f, function(x) g(x) - c(sqrt(0.1), 0), x0, step = 0.09)

sapply(list(A = run_A, B = run_B, C = run_C), function(r) signif(r$value, 2))


# The Same Three Runs, With Their Traces --------------------------------------

par(mfrow = c(1, 3), mar = c(5, 5.5, 3, 1))
ttl <- c("A: still going down", "B: bouncing, slowly going down", "C: arrived, but not at 0")
for (i in 1:3) {
  tr <- list(run_A, run_B, run_C)[[i]]$trace
  plot(tr$iter, tr$value, type = "l", log = "y", lwd = 5, col = mu[i], ylim = c(0.03, 60), main = ttl[i],
       xlab = "iteration", ylab = "f(x)", cex.lab = 1.9, cex.axis = 1.6, cex.main = 2)
  abline(h = 0.05, lty = 2, lwd = 2, col = "grey50")
}


# Record First, Plot Later ----------------------------------------------------

# (not run on the slide)
# grad_descent <- function(f, grad, x0, step = 0.1, momentum = 0, max_iter = 100) {
#   x <- x0; v <- 0 * x0; value <- f(x0)
#   for (k in seq_len(max_iter)) {
#     v <- momentum * v - step * grad(x)
#     x <- x + v
#     value[k + 1] <- f(x)                                      # the diagnostic record
#   }
#   list(solution = x, value = f(x), evals = max_iter,
#        trace = data.frame(iter = 0:max_iter, value = value))
# }


# Linear Axes Hide, Log Axes Show ---------------------------------------------

steps <- c(0.02, 0.05, 2 / 21)
fits <- lapply(steps, function(s) grad_descent(f, g, x0, step = s, max_iter = 120))
par(mfrow = c(1, 2), mar = c(5, 5.5, 3, 1))
for (lg in c("", "y")) {
  plot(NULL, xlim = c(0, 120), ylim = if (lg == "") c(0, 48) else c(1e-9, 100), log = lg, xlab = "iteration",
       ylab = "f(x)", main = if (lg == "") "Linear axis" else "Logarithmic axis", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8)
  for (i in 1:3) lines(fits[[i]]$trace, lwd = 5, col = mu[i], lty = c(1, 2, 4)[i])
  legend(if (lg == "") "topright" else "bottomleft", paste("step", round(steps, 3)), col = mu, lty = c(1, 2, 4), lwd = 5, cex = 1.5, bty = "n")
}


# One Function to Compare Runs ------------------------------------------------

invisible(palette(mu))

plot_convergence <- function(...) {
  runs <- lapply(list(...), function(r) r$trace)
  all  <- do.call(rbind, runs)
  plot(all, type = "n", log = "y")
  id <- seq_along(runs)
  for (i in id)
    lines(runs[[i]], col = i, lty = i, lwd = 4)
  legend("topright", names(runs),
         col = id, lty = id, lwd = 4)
}

plain <- grad_descent(f, g, x0, step = 2 / 21, max_iter = 80)
heavy <- grad_descent(f, g, x0, step = 0.13, momentum = 0.4, max_iter = 80)
par(mar = c(5, 5, 1, 1), cex = 1.5, cex.lab = 1.15)
plot_convergence(plain = plain, momentum = heavy)


# Straight Line = Linear Convergence ------------------------------------------

tr  <- subset(fits[[3]]$trace, iter >= 20)                # skip the first iterations
fit <- lm(log10(value) ~ iter, data = tr)
kappa <- 20
c(measured = 10^coef(fit)[["iter"]], theory = ((kappa - 1) / (kappa + 1))^2)

ceiling((-12 - coef(fit)[[1]]) / coef(fit)[["iter"]])


# Three Shapes to Recognize ---------------------------------------------------

bis <- { lo <- 1; hi <- 2; w <- numeric(40); for (k in 1:40) { m <- (lo + hi) / 2; if (m^2 > 2) hi <- m else lo <- m; w[k] <- hi - lo }; w }
new <- { x <- 2; e <- numeric(6); for (k in 1:6) { x <- (x + 2 / x) / 2; e[k] <- abs(x - sqrt(2)) }; e[e > 0] }
sub <- { x <- 1; e <- numeric(40); for (k in 1:40) { x <- x - 0.1 * 4 * x^3; e[k] <- x^4 }; e }
par(mfrow = c(1, 2), mar = c(5, 5.5, 3, 1))
for (lg in c("y", "xy")) {
  plot(NULL, xlim = c(1, 40), ylim = c(1e-13, 2), log = lg, xlab = "iteration", ylab = "error", cex.lab = 1.7,
       cex.axis = 1.4, cex.main = 1.8, main = if (lg == "y") "Log axis for the error only" else "Log axes for both")
  lines(seq_along(sub), sub, lwd = 5, col = mu[2], lty = 2); lines(seq_along(bis), bis, lwd = 5, col = mu[1])
  lines(seq_along(new), new, lwd = 5, col = mu[3], lty = 4, type = "b", pch = 19)
  if (lg == "xy") legend(4.6, 1e-8, c("gradient, x^4", "bisection", "Newton"), col = mu[c(2, 1, 3)], lty = c(2, 1, 4), lwd = 5, cex = 1.4, bty = "n")
}


# When You Do Not Know the Optimum --------------------------------------------

slow <- grad_descent(f, g, x0, step = 1e-5, max_iter = 1000)
c(last_change = 1e-5 * sqrt(sum(g(slow$solution)^2)),
  distance_to_minimum = sqrt(sum(slow$solution^2)))


# A Scaling Plot Tests a Prediction -------------------------------------------

set.seed(6000); n <- 100 * 2^(0:5)
time_ms <- function(k) {
  X <- matrix(rnorm(3 * k), k)
  s <- system.time(for (r in 1:5) dist(X))
  s[["elapsed"]] / 5 * 1000
}
ms  <- sapply(n, function(k)
  replicate(15, time_ms(k)))
med <- apply(ms, 2, median)

coef(lm(log(med) ~ log(n),
        subset = n >= 800))[[2]]

par(mar = c(5, 5.5, 2.5, 1))
shown <- pmax(ms, 0.1)
matplot(n, t(shown), log = "xy", type = "p", pch = 19, cex = 1.1, col = "#A7D5E8", xlab = "n", ylab = "time (ms)",
        cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.6, main = "15 timings per size")
lines(n, pmax(med, 0.1), type = "b", pch = 19, lwd = 4, cex = 1.4, col = "#003366")
lines(n, med[6] * (n / 3200)^2, lwd = 4, lty = 2, col = "#e36414")
legend("topleft", c("one timing", "median", "slope 2"), col = c("#A7D5E8", "#003366", "#e36414"), pch = c(19, 19, NA),
       lty = c(NA, 1, 2), lwd = 4, cex = 1.5, bty = "n")


# Residuals Show Where a Model Fails ------------------------------------------

euler <- function(h) { t <- seq(0, 40, by = h); T <- 90; for (i in seq_along(t)[-1]) T[i] <- T[i - 1] - h * 0.12 * (T[i - 1] - 20); data.frame(t, T, res = T - (20 + 70 * exp(-0.12 * t))) }
hs <- c(2, 1, 0.5); sol <- lapply(hs, euler)
par(mfrow = c(1, 2), mar = c(5, 5.5, 3, 1))
curve(20 + 70 * exp(-0.12 * x), 0, 40, lwd = 5, col = "grey60", xlab = "time (min)", ylab = "temperature", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8, main = "The solutions")
for (i in 1:3) lines(sol[[i]]$t, sol[[i]]$T, col = mu[i], lwd = 3, lty = c(1, 2, 4)[i])
legend("topright", c("exact", paste("h =", hs)), col = c("grey60", mu[1:3]), lty = c(1, 1, 2, 4), lwd = 4, cex = 1.5, bty = "n")
plot(NULL, xlim = c(0, 40), ylim = c(-3.6, 0.2), xlab = "time (min)", ylab = "computed - exact", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8, main = "The residuals")
abline(h = 0, col = "grey60", lwd = 2)
for (i in 1:3) lines(sol[[i]]$t, sol[[i]]$res, col = mu[i], lwd = 5, lty = c(1, 2, 4)[i])

worst <- sapply(sol, function(s) max(abs(s$res)))              # h = 2, 1, 0.5
c(worst = worst, ratio = worst[-1] / worst[-3])


# Two Seeds, Two Conclusions --------------------------------------------------

bumpy <- function(x) sum(x^2 + 10 * (1 - cos(2 * pi * x)))        # minimum 0 at the origin
anneal <- function(move, cooling = 0.995, temp = 20, max_iter = 1500) {
  x <- runif(2, -4, 4); fx <- bumpy(x); best <- fx; trace <- numeric(max_iter)
  for (k in seq_len(max_iter)) {
    y <- x + rnorm(2, sd = move); fy <- bumpy(y)
    if (fy < fx || runif(1) < exp((fx - fy) / temp)) { x <- y; fx <- fy }
    best <- min(best, fx); trace[k] <- best; temp <- cooling * temp
  }
  trace
}
one <- function(seed, move) { set.seed(seed); anneal(move) }
gain  <- sapply(1:20, function(s) log(one(s, 0.35)[1500] / one(s, 0.5)[1500]))
seeds <- c(which.min(gain), which.max(gain))
axis_y <- function() axis(2, c(0.01, 0.1, 1, 10), c("0.01", "0.1", "1", "10"), cex.axis = 1.4)
par(mfrow = c(1, 2), mar = c(5, 5.5, 3, 1))
for (i in 1:2) {
  plot(one(seeds[i], 0.35), type = "l", log = "y", yaxt = "n", ylim = c(1e-4, 60), lwd = 5, col = mu[2], xlab = "iteration", ylab = "best value so far",
       cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8, main = sprintf("Seed %d: %s moves win", seeds[i], c("small", "large")[i])); axis_y()
  lines(one(seeds[i], 0.5), lwd = 5, col = mu[1], lty = 2)
  legend("bottomleft", c("small moves, sd 0.35", "large moves, sd 0.5"), col = mu[2:1], lty = 1:2, lwd = 5, cex = 1.5, bty = "n")
}


# From Spaghetti to a Quantile Band -------------------------------------------

set.seed(6000); large <- replicate(30, anneal(0.5))
for (m in c(1, 2, 3, 4, 5, 7, 10, 14, 19, 24, 30, 31)) {
  k <- min(m, 30); R <- large[, 1:k, drop = FALSE]; q <- apply(R, 1, quantile, c(0.1, 0.5, 0.9)); it <- 1:1500
  layout(matrix(1:2, 1), widths = c(1.9, 1)); par(mar = c(5, 5.5, 3.5, 0.5))
  plot(NULL, xlim = c(1, 1500), ylim = c(0.005, 60), log = "y", yaxt = "n", xlab = "iteration", ylab = "best value so far", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.55,
       main = if (m == 1) "One run. Is this typical?" else if (m == 31) "Without the single runs: median and 10% to 90% band" else sprintf("%d runs: median at the end is %.2f", k, q[2, 1500]))
  axis_y()
  if (k > 2) polygon(c(it, rev(it)), pmax(c(q[1, ], rev(q[3, ])), 0.004), col = "#A7D5E8", border = NA)
  if (m < 31) matlines(it, R, col = "#00336655", lty = 1, lwd = 1.5)
  if (k > 2) lines(it, q[2, ], lwd = 6, col = "#e36414") else matlines(it, R, col = "#003366", lty = 1, lwd = 4)
  par(mar = c(5, 1, 3.5, 1))
  plot(seq_len(k), pmax(R[1500, ], 0.005), xlim = c(0, 31), ylim = c(0.005, 60), log = "y", yaxt = "n", cex = 1.8, pch = ifelse(R[1500, ] < 0.5, 19, 17), col = ifelse(R[1500, ] < 0.5, "#003366", "#F26BAA"),
       xlab = "run", ylab = "", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.5, main = sprintf("Final value: %d of %d below 0.5", sum(R[1500, ] < 0.5), k))
  abline(h = 0.5, lty = 2, lwd = 2, col = "grey50")
}


# Compare Distributions, Not Champions ----------------------------------------

set.seed(6001)
small <- replicate(30, anneal(0.35))
final <- cbind(small = small[1500, ],
               large = large[1500, ])
stats <- function(v) c(median = median(v),
  q90 = quantile(v, 0.9)[[1]],
  solved = mean(v < 0.5))
round(apply(final, 2, stats), 2)

ci <- apply(final, 2, function(v) paste(sprintf("%.2f", binom.test(sum(v < 0.5), 30)$conf.int), collapse = " to "))

layout(matrix(1:2, 2), heights = c(1.35, 1)); par(mar = c(5, 5.5, 2.5, 1)); it <- 1:1500
plot(NULL, xlim = c(1, 1500), ylim = c(0.01, 60), log = "y", yaxt = "n", xlab = "iteration", ylab = "best value so far", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, main = "Median and 10% to 90% band"); axis_y()
for (i in 1:2) {
  q <- apply(list(small, large)[[i]], 1, quantile, c(0.1, 0.5, 0.9))
  polygon(c(it, rev(it)), pmax(c(q[1, ], rev(q[3, ])), 0.005), col = c("#e3641433", "#00336633")[i], border = NA)
  lines(it, q[2, ], lwd = 6, col = mu[2:1][i], lty = i)
}
legend("topright", c("small moves", "large moves"), col = mu[2:1], lty = 1:2, lwd = 6, cex = 1.5, bty = "n")
par(mar = c(5, 5.5, 2.5, 1)); set.seed(1)
stripchart(as.data.frame(pmax(final, 0.005)), method = "jitter", jitter = 0.2, pch = c(19, 17), cex = 1.5, col = paste0(mu[2:1], "AA"), log = "x", xaxt = "n", xlab = "final value", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6, main = "All 60 final values")
axis(1, c(0.01, 0.1, 1, 10), c("0.01", "0.1", "1", "10"), cex.axis = 1.4); abline(v = 0.5, lty = 2, lwd = 2, col = "grey50")


# Sensitivity: A Map of the Tuning Parameters ---------------------------------

cost <- function(step, momentum) {
  r <- grad_descent(f, g, x0, step,
                    momentum, 250)
  v <- r$trace$value
  open <- which(!(v < 1e-6 * v[1]))
  k <- max(open)
  if (k == 251) NA else k
}

st <- seq(0.005, 0.2, length.out = 45); mo <- seq(0, 0.95, length.out = 45)
Z <- outer(st, mo, Vectorize(cost)); pal <- hcl.colors(64, "viridis", rev = TRUE)
layout(matrix(1:2, 1), widths = c(5.4, 1)); par(mar = c(5, 5.5, 3, 0.5))
image(st, mo, log10(Z), col = pal, xlab = "step size", ylab = expression("momentum " * beta), cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.7, main = "Iterations needed (grey: not reached)")
u <- par("usr"); bad <- which(is.na(Z), arr.ind = TRUE); dx <- diff(st)[1] / 2; dy <- diff(mo)[1] / 2
rect(st[bad[, 1]] - dx, mo[bad[, 2]] - dy, st[bad[, 1]] + dx, mo[bad[, 2]] + dy, col = "#d0d0d0", border = NA)
lines(0.1 * (1 + mo), mo, lty = 2, lwd = 4, col = "#e36414"); box()
w <- which(Z == min(Z, na.rm = TRUE), arr.ind = TRUE)[1, ]; points(st[w[1]], mo[w[2]], pch = 4, cex = 3, lwd = 5, col = "#F26BAA")
par(mar = c(5, 0.5, 3, 4)); r <- range(log10(Z), na.rm = TRUE)
image(1, seq(r[1], r[2], length.out = 64), matrix(1:64, 1), col = pal, axes = FALSE, xlab = "", ylab = "")
tk <- c(20, 50, 100, 200); axis(4, log10(tk), tk, las = 1, cex.axis = 1.4); box()
best_set <- c(step = st[w[1]], momentum = mo[w[2]], iterations = min(Z, na.rm = TRUE))


# Group Activity: Diagnose Five Runs ------------------------------------------

set.seed(6000); N <- 40; X <- matrix(rnorm(N * 5), N) %*% diag(c(1, 1.3, 0.8, 1.6, 0.6)); y <- X %*% c(2, -1, 0, 1, 3) + rnorm(N)
lam <- 0.3
ridge  <- function(b) sum((y - X %*% b)^2) / (2 * N) + lam / 2 * sum(b^2)
ridge_grad <- function(b) drop(-crossprod(X, y - X %*% b)) / N + lam * b
H <- crossprod(X) / N + lam * diag(5); L <- max(eigen(H)$values); b_opt <- solve(H, crossprod(X, y) / N); f_opt <- ridge(b_opt)
no_penalty <- function(b) drop(-crossprod(X, y - X %*% b)) / N
coarse <- function(b, move = 1, max_iter = 120) { v <- ridge(b); for (k in 1:max_iter) { z <- b; j <- sample(5, 1); z[j] <- z[j] + sample(c(-1, 1), 1) * move; if (ridge(z) < ridge(b)) b <- z; v[k + 1] <- ridge(b) }; data.frame(iter = 0:max_iter, value = v) }
b0 <- rep(-2.4, 5)
mystery <- list(A = grad_descent(ridge, no_penalty, b0, 1 / L, max_iter = 120)$trace, B = grad_descent(ridge, ridge_grad, b0, 0.015 / L, max_iter = 120)$trace,
                C = grad_descent(ridge, ridge_grad, b0, 1.4 / L, max_iter = 26)$trace, D = coarse(b0), E = grad_descent(ridge, ridge_grad, b0, 2.1 / L, max_iter = 40)$trace)
par(mfrow = c(2, 3), mar = c(5, 5, 3, 0.5))
for (i in 1:5) {
  t <- mystery[[i]]; e <- t$value - f_opt
  plot(t$iter, e, type = "l", log = "y", xlim = c(0, 120), ylim = c(1e-9, 1e5), lwd = 5, col = mu[1], xlab = "iteration", yaxt = "n",
       ylab = if (i %in% c(1, 4)) "value - optimum" else "", main = names(mystery)[i], cex.lab = 2.2, cex.axis = 1.8, cex.main = 3)
  axis(2, 10^c(-8, -4, 0, 4), c("1e-8", "1e-4", "1", "1e4"), cex.axis = 1.8)
  points(tail(t$iter, 1), tail(e, 1), pch = 19, cex = 3, col = mu[2])
}


# Checking the Activity With Code ---------------------------------------------

num_grad <- function(f, x, h = 1e-6) sapply(seq_along(x), function(j) {
  e <- replace(0 * x, j, h); (f(x + e) - f(x - e)) / (2 * h)
})
set.seed(1); b <- rnorm(5)
c(run_A = max(abs(no_penalty(b) - num_grad(ridge, b))),
  run_C = max(abs(ridge_grad(b) - num_grad(ridge, b))))

sapply(mystery, function(t) {
  e <- t$value - f_opt; K <- length(e)
  c(final_gap = e[K], early = (e[11] / e[6])^(1/5), late = (e[K] / e[K - 5])^(1/5))
})


# Same Data, Two Stories ------------------------------------------------------

set.seed(6004); acc <- matrix(rbinom(60, 200, 0.9) / 200, 20, dimnames = list(NULL, c("M1", "M2", "M3"))); m <- colMeans(acc)
par(mfrow = c(1, 2), mar = c(4, 6, 3, 1))
lim <- c(min(m) - 0.0015, max(m) + 0.0005)
b <- barplot(m, ylim = lim, xpd = FALSE, col = mu[c(6, 6, 6)], border = NA, ylab = "accuracy", cex.lab = 1.7, cex.axis = 1.4, cex.names = 1.8, cex.main = 1.8, main = "Misleading: bars from a cut axis"); box(bty = "l")
stripchart(as.data.frame(acc), vertical = TRUE, method = "jitter", jitter = 0.12, pch = 19, cex = 1.5, col = "#5aa9c9AA", ylim = c(0.8, 1), ylab = "accuracy", cex.lab = 1.7, cex.axis = 1.6, cex.main = 1.8, main = "Honest: every test set and the mean")
segments(1:3 - 0.25, m, 1:3 + 0.25, m, lwd = 7, col = "#e36414")


# Color Is an Axis Too --------------------------------------------------------

gray_version <- function(col) gray((c(0.2126, 0.7152, 0.0722) %*% (col2rgb(col) / 255)^2.2)^(1 / 2.2))
rb <- rainbow(64, end = 0.85); vi <- hcl.colors(64, "viridis")
par(mfrow = c(1, 4), mar = c(1, 1, 3.5, 1))
pals <- list("Rainbow" = rb, "Rainbow in gray" = gray_version(rb), "Viridis" = vi, "Viridis in gray" = gray_version(vi))
for (nm in names(pals)) { image(volcano, col = pals[[nm]], axes = FALSE, main = nm, cex.main = 2.3); box() }


# Small Multiples: Same Axes, One Change --------------------------------------

par(mfrow = c(2, 4), mar = c(2.5, 3, 2.5, 0.5), cex.main = 2, cex.axis = 1.4)
for (s in c(0.01, 0.03, 0.05, 0.07, 0.09, 0.095, 0.1, 0.105)) {
  tr <- grad_descent(f, g, x0, step = s, max_iter = 60)$trace
  plot(tr, type = "l", log = "y", ylim = c(1e-6, 1e6), lwd = 5, main = paste("step", s))
}


# A Small App to Explore ------------------------------------------------------

library(shiny)
ui <- fluidPage(
  sliderInput("step", "Step size",
              0.005, 0.25, 0.05),
  sliderInput("momentum", "Momentum",
              0, 0.95, 0),
  sliderInput("kappa", "Condition number",
              1, 100, 20),
  textOutput("verdict"),
  plotOutput("trace"))


# The Server Is a Function, So Test It ----------------------------------------

server <- function(input, output, session) {
  run <- reactive({
    grad <- function(x) c(x[1], input$kappa * x[2])
    f    <- function(x) sum(x * grad(x)) / 2
    grad_descent(f, grad, c(4, 2), input$step, input$momentum)
  })
  output$trace   <- renderPlot(plot(run()$trace, type = "l", log = "y"))
  output$verdict <- renderText(if (run()$value > 50) "diverging" else "fine")
}

testServer(server, {
  session$setInputs(step = 0.05, momentum = 0, kappa = 20); print(output$verdict)
  session$setInputs(step = 0.12);                           print(output$verdict)
})


# Into the Package: SciComp 0.0.23 --------------------------------------------

# (not run on the slide)
# test_that("values that cannot be drawn are reported, not hidden", {
#   bad <- data.frame(iter = 1:4, value = c(1, 0, -1, Inf))
#   expect_message(plot_convergence(bad), "3 non-positive or non-finite")
# })

