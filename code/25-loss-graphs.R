# MSSC 6000 Scientific Computing: Loss Functions and Graphs
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/25-loss-graphs.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# The Knob That Does Not Answer -----------------------------------------------

set.seed(6024)
n <- 200
present <- cbind(A = rep(c(0, 1, 0, 1), n / 4), B = rep(c(0, 0, 1, 1), n / 4))
X <- present + rnorm(2 * n, sd = 0.13)
works <- as.numeric(present[, "A"] != present[, "B"])

a1 <- pmax(X[, 1] + X[, 2], 0)              # the two hidden ReLU units of Lecture 24
a2 <- pmax(X[, 1] + X[, 2] - 1, 0)
score    <- function(w) 6 * (a1 + w * a2 - 0.5)
accuracy <- function(w) mean((score(w) > 0) == works)
sapply(c(left = -0.1, now = 0, right = 0.1), accuracy)


# From Scores to Probabilities ------------------------------------------------

z <- c(cat = 2, dog = 1, bird = -1)
p <- exp(z) / sum(exp(z))
p


# Softmax Overflows, and the Repair -------------------------------------------

z_big <- c(1000, 999, 0)
exp(z_big) / sum(exp(z_big))          # the formula, typed as it is written

softmax <- function(Z) {                    # one row per case
  if (is.vector(Z)) Z <- matrix(Z, nrow = 1)
  E <- exp(Z - apply(Z, 1, max))            # here recycling down the columns is right
  E / rowSums(E)
}
round(softmax(z_big), 4)


# Cross-Entropy: Pay for the Probability You Did Not Give ---------------------

cross_entropy <- function(P, y)
  -mean(log(P[cbind(seq_along(y), y)]))
P <- softmax(rbind(c(2, 1, -1),
                   c(0, 0,  0)))
cross_entropy(P, y = c(1, 3))

pp <- seq(0.004, 1, length.out = 400)
par(mar = c(4.8, 5, 2.8, 1))
plot(pp, -log(pp), type = "l", lwd = 6, col = "#003366", xlab = "probability given to the true class",
     ylab = "loss", main = "Confident and wrong is expensive", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.7)
q <- c(0.01, 0.1, 0.5, 0.9)
points(q, -log(q), pch = 19, cex = 2, col = "#e36414")
text(q[1:3] + 0.03, -log(q[1:3]) + 0.12, sprintf("p = %.2f: %.2f", q, -log(q))[1:3], pos = 4, cex = 1.5, offset = 0.2)
text(0.88, 0.4, sprintf("p = 0.90: %.2f", -log(0.9)), cex = 1.5)


# This Loss Is a Likelihood ---------------------------------------------------

fit <- glm(works ~ X, binomial)              # the logistic regression of Lecture 24
P2  <- cbind(1 - fitted(fit), fitted(fit))
c(cross_entropy = cross_entropy(P2, works + 1), minus_loglik = -logLik(fit) / n)


# Compute the Loss From the Scores --------------------------------------------

cross_entropy(softmax(c(0, 800)), y = 1)

cross_entropy_scores <- function(Z, y) {
  m <- apply(Z, 1, max)
  mean(m + log(rowSums(exp(Z - m))) - Z[cbind(seq_along(y), y)])
}
cross_entropy_scores(rbind(c(0, 800)), y = 1)


# Accuracy Is a Staircase -----------------------------------------------------

ce <- function(w) cross_entropy_scores(cbind(0, score(w)), works + 1)
w_grid <- seq(-5, 1, by = 0.02)

par(mfrow = c(1, 2), mar = c(4.8, 5, 2.8, 1))
acc_w <- sapply(w_grid, accuracy); ce_w <- sapply(w_grid, ce)
plot(w_grid, acc_w, type = "s", lwd = 5, col = "#e36414", xlab = "weight w", ylab = "accuracy", ylim = c(0.7, 1),
     main = "Accuracy: flat, with jumps", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8)
points(0, accuracy(0), pch = 19, cex = 2.5); text(0, accuracy(0) + 0.035, "start", cex = 1.6)
plot(w_grid, ce_w, type = "l", lwd = 5, col = "#003366", xlab = "weight w", ylab = "cross-entropy",
     main = "Cross-entropy: a slope everywhere", cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8)
points(0, ce(0), pch = 19, cex = 2.5); text(-0.1, ce(0), "start", cex = 1.6, pos = 2)
slope <- (ce(1e-5) - ce(-1e-5)) / 2e-5
arrows(0, ce(0), -0.8, ce(0) - 0.8 * slope, lwd = 5, col = "#FFCC00", length = 0.2)


# Forward Values, Then Backward Derivatives -----------------------------------

gx <- c(w = 0, x = 0, b = 1.5, u = 1.5, v = 3, a = 4.5, y = 4.5, r = 6, s = 7.5, q = 4.5, L = 9)
gy <- c(w = 2.1, x = 0.75, b = 0.05, u = 1.3, v = 1.0, a = 1.0, y = 0.0, r = 1.0, s = 1.0, q = 2.35, L = 1.75)
op <- c(w = "w", x = "x", b = "b", u = "u = w x", v = "v = u + b", a = "a = relu(v)", y = "y", r = "r = a - y",
        s = "s = r^2", q = "q = w^2 / 2", L = "L = s + q")
ed <- rbind(c("w", "u"), c("x", "u"), c("u", "v"), c("b", "v"), c("v", "a"), c("a", "r"), c("y", "r"),
            c("r", "s"), c("s", "L"), c("w", "q"), c("q", "L"))
draw_graph <- function(val, bar, now = NULL, arrows_now = NULL, title = "") {
  par(mar = c(0.2, 0.2, 2.8, 0.2))
  plot(NULL, xlim = c(-0.6, 9.7), ylim = c(-0.55, 2.95), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.65)
  key <- paste(ed[, 1], ed[, 2])
  hot <- key %in% names(arrows_now)
  x0 <- gx[ed[, 1]]; y0 <- gy[ed[, 1]]; x1 <- gx[ed[, 2]]; y1 <- gy[ed[, 2]]
  len <- sqrt((x1 - x0)^2 + (y1 - y0)^2); f <- 0.42 / len
  for (h in c(FALSE, TRUE)) if (any(hot == h)) {
    e <- hot == h
    arrows((x0 + f * (x1 - x0))[e], (y0 + f * (y1 - y0))[e], (x1 - f * (x1 - x0))[e], (y1 - f * (y1 - y0))[e],
           lwd = if (h) 6 else 3, col = if (h) "#e36414" else "grey70", length = 0.14, code = if (h) 1 else 2)
  }
  if (any(hot)) {
    mid <- cbind((x0 + x1) / 2, (y0 + y1) / 2)[hot, , drop = FALSE]
    text(mid[, 1], mid[, 2] + 0.17, paste("x", arrows_now[key[hot]]), cex = 1.7, col = "#e36414", font = 2)
  }
  nm <- names(gx); is_input <- nm %in% c("w", "b", "x", "y")
  bg <- ifelse(nm %in% now, "#FFCC00", ifelse(is_input, "#E0E0E0", "#A7D5E8"))
  points(gx, gy, pch = 21, bg = bg, cex = 9.5, lwd = 2)
  known <- nm %in% names(val)
  text(gx[known], gy[known], format(val[nm[known]], trim = TRUE, drop0trailing = TRUE), cex = 1.9, font = 2, col = "#003366")
  text(gx, gy + 0.36, op, cex = 1.35, col = "grey25")
  got <- nm %in% names(bar)
  if (any(got)) text(gx[got], gy[got] - 0.36, format(bar[nm[got]], trim = TRUE, drop0trailing = TRUE), cex = 1.9, font = 2, col = "#e36414")
}
val <- c(w = 1, x = 2, b = 1, y = 5)
draw_graph(val, NULL, title = "Inputs are known. Forward pass: compute the nodes from left to right.")
steps <- list(u = quote(w * x), v = quote(u + b), a = quote(max(v, 0)), r = quote(a - y), s = quote(r^2),
              q = quote(w^2 / 2), L = quote(s + q))
for (nm in names(steps)) {
  val[nm] <- eval(steps[[nm]], as.list(val))
  draw_graph(val, NULL, nm, title = sprintf("Forward: %s = %s", op[nm], format(val[[nm]])))
}
bar <- c(L = 1)
draw_graph(val, bar, "L", title = "Backward pass: start with dL/dL = 1 (orange numbers below the nodes)")
v <- as.list(val)
back <- list(
  list(from = "L", to = c("s", "q"), loc = c(1, 1), msg = "Addition passes the derivative on unchanged, to both inputs"),
  list(from = "s", to = "r", loc = 2 * v$r, msg = "Square: local derivative 2 r = -4"),
  list(from = "r", to = "a", loc = 1, msg = "Subtraction: factor 1 for a (y is data, we skip it)"),
  list(from = "a", to = "v", loc = as.numeric(v$v > 0), msg = "ReLU is on: factor 1. (If it were off: factor 0)"),
  list(from = "v", to = c("u", "b"), loc = c(1, 1), msg = "Addition again. The derivative for b is finished: -4"),
  list(from = "u", to = "w", loc = v$x, msg = "Multiplication: the factor is the OTHER input, x = 2. First path to w: -8"),
  list(from = "q", to = "w", loc = v$w, msg = "Second path to w: +1. ADD it: -8 + 1 = -7"))
for (st in back) {
  for (k in seq_along(st$to)) {
    old <- if (st$to[k] %in% names(bar)) bar[[st$to[k]]] else 0
    bar[st$to[k]] <- old + bar[[st$from]] * st$loc[k]
  }
  draw_graph(val, bar, st$from, setNames(st$loc, paste(st$to, st$from)), st$msg)
}
draw_graph(val, bar, c("w", "b"), title = sprintf("Done: dL/dw = %g and dL/db = %g, from one backward pass", bar["w"], bar["b"]))


# Count the Multiplications ---------------------------------------------------

p <- 1000; h1 <- 100; h2 <- 100; m <- 1
c(forward = h2 * h1 * p + m * h2 * p, reverse = m * h2 * h1 + m * h1 * p)

set.seed(6000)
J1 <- matrix(rnorm(h1 * p), h1, p)
J2 <- matrix(rnorm(h2 * h1), h2, h1)
J3 <- matrix(rnorm(m * h2), m, h2)
c(forward = system.time(for (r in 1:200) Jf <- J3 %*% (J2 %*% J1))[["elapsed"]],
  reverse = system.time(for (r in 1:200) Jr <- (J3 %*% J2) %*% J1)[["elapsed"]],
  max_diff = max(abs(Jf - Jr)))


# Every Number Remembers Where It Came From -----------------------------------

tape <- new.env()
node <- function(value, parents = list(), local = numeric(0)) {
  nd <- new.env()                          # an environment is changed in place
  nd$value <- value;     nd$grad  <- 0
  nd$parents <- parents; nd$local <- local
  class(nd) <- "node"
  tape$nodes[[length(tape$nodes) + 1]] <- nd
  nd
}
as_node <- function(x) if (inherits(x, "node")) x else node(x)


# Teach the Operators Their Local Rules ---------------------------------------

`+.node` <- function(a, b) {
  a <- as_node(a); b <- as_node(b)
  node(a$value + b$value, list(a, b), c(1, 1))
}
`*.node` <- function(a, b) {
  a <- as_node(a); b <- as_node(b)
  node(a$value * b$value, list(a, b), c(b$value, a$value))
}
`-.node` <- function(a, b) a + (-1) * b
`^.node` <- function(a, k) node(a$value^k, list(a), k * a$value^(k - 1))

relu <- function(a) node(max(a$value, 0), list(a), as.numeric(a$value > 0))
exp.node <- function(x) node(exp(x$value), list(x), exp(x$value))
log.node <- function(x, ...) node(log(x$value), list(x), 1 / x$value)


# The Backward Pass in Eight Lines --------------------------------------------

backward <- function(out) {
  for (nd in tape$nodes) nd$grad <- 0
  out$grad <- 1
  for (nd in rev(tape$nodes)) for (j in seq_along(nd$parents)) {
    parent <- nd$parents[[j]]
    parent$grad <- parent$grad + nd$grad * nd$local[j]        # add over the paths
  }
}

tape$nodes <- list()
w <- node(1); b <- node(1); x <- 2; y <- 5
L <- (relu(w * x + b) - y)^2 + 0.5 * w^2
backward(L)
c(L = L$value, dL_dw = w$grad, dL_db = b$grad)


# Checking the Activity With Code ---------------------------------------------

activity <- function(a, b, c) {
  tape$nodes <- list()
  a <- node(a); b <- node(b); c <- node(c)
  L <- relu(a * b + c) * (a - c)
  backward(L)
  data.frame(L = L$value, a_bar = a$grad, b_bar = b$grad, c_bar = c$grad)
}
rbind(activity(2, 3, -1), activity(2, 3.01, -1), activity(2, -2, -1))


# The Classic Bug: Overwrite Instead of Add -----------------------------------

backward_bug <- function(out) {
  for (nd in tape$nodes) nd$grad <- 0
  out$grad <- 1
  for (nd in rev(tape$nodes)) for (j in seq_along(nd$parents)) {
    parent <- nd$parents[[j]]
    parent$grad <- nd$grad * nd$local[j]             # forgot "parent$grad +"
  }
}

tape$nodes <- list(); w <- node(1); b <- node(1)
L <- (relu(w * 2 + b) - 5)^2 + 0.5 * w^2
rbind(right = {backward(L);     c(w = w$grad, b = b$grad)},
      wrong = {backward_bug(L); c(w = w$grad, b = b$grad)})


# Logistic Regression Without Deriving Anything -------------------------------

tape$nodes <- list()
beta <- list(b0 = node(0.5), b1 = node(-1), b2 = node(0.2))   # intercept and two slopes
loss <- 0
for (i in 1:50) {
  z <- beta[[1]] + X[i, 1] * beta[[2]] + X[i, 2] * beta[[3]]
  loss <- loss + (log(1 + exp(z)) - works[i] * z) * (1 / 50)
}
backward(loss)

Xd <- cbind(1, unname(X[1:50, ]))
prob <- 1 / (1 + exp(-Xd %*% c(0.5, -1, 0.2)))
rbind(tape    = sapply(beta, function(nd) nd$grad),
      formula = drop(crossprod(Xd, prob - works[1:50])) / 50)


# Into the Package: SciComp 0.0.25 --------------------------------------------

# (not run on the slide)
# test_that("softmax gives probabilities, ignores shifts and does not overflow", {
#   Z <- rbind(c(2, 1, -1), c(0, 0, 0))
#   P <- softmax(Z)
#   expect_equal(rowSums(P), c(1, 1))
#   expect_equal(softmax(Z + 100), P)
#   expect_equal(softmax(c(1000, 0)), matrix(c(1, 0), 1))
# })

