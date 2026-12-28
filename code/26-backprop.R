# MSSC 6000 Scientific Computing: Backpropagation
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/26-backprop.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 26: Backpropagation -------------------------------------------------

relu <- function(z) pmax(z, 0)
nn_init <- function(sizes, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  lapply(seq_len(length(sizes) - 1), function(l) {
    d_in <- sizes[l]; d_out <- sizes[l + 1]
    list(W = matrix(rnorm(d_in * d_out, sd = sqrt(2 / d_in)), d_in, d_out), b = numeric(d_out))
  })
}
nn_forward <- function(net, X) {
  n_layers <- length(net)
  A <- c(list(X), vector("list", n_layers)); Z <- vector("list", n_layers)
  for (l in 1:n_layers) {
    Z[[l]] <- A[[l]] %*% net[[l]]$W + rep(net[[l]]$b, each = nrow(X))
    A[[l + 1]] <- if (l < n_layers) relu(Z[[l]]) else Z[[l]]
  }
  list(output = A[[n_layers + 1]], cache = list(A = A, Z = Z))
}
softmax <- function(Z) {
  if (is.vector(Z)) Z <- matrix(Z, nrow = 1)
  E <- exp(Z - apply(Z, 1, max))
  E / rowSums(E)
}
cross_entropy_scores <- function(Z, y) {
  m <- apply(Z, 1, max)
  mean(m + log(rowSums(exp(Z - m))) - Z[cbind(seq_along(y), y)])
}


# Two Spirals, 354 Knobs ------------------------------------------------------

make_spirals <- function(n, sd = 0.06) {
  y <- rep(1:2, length.out = n)
  r <- sqrt(runif(n, 0.02, 1))
  angle <- 2.5 * pi * r + pi * (y - 1)
  X <- r * cbind(cos(angle), sin(angle))
  list(X = X + rnorm(2 * n, sd = sd), y = y)
}
set.seed(6026)
train <- make_spirals(300)
test  <- make_spirals(1000)

cls_col <- c("#003366", "#e36414")
par(mar = c(4.5, 4.8, 2.5, 1))
plot(train$X, col = cls_col[train$y], pch = c(19, 4)[train$y], cex = 1.4, lwd = 2.5, asp = 1, xlab = "x1", ylab = "x2",
     main = "Two classes, 300 cases", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)


# Where Does the Backward Pass Start? -----------------------------------------

P <- softmax(rbind(c(2, 1, -1), c(0, 0, 0)))
Y <- diag(3)[c(1, 3), ]                      # one-hot rows for the classes 1 and 3
round(P - Y, 3)


# The Only Part That Knows the Loss -------------------------------------------

loss_and_slope <- function(out, y, loss) {
  if (loss == "mse") {
    Y <- as.matrix(y)
    return(list(loss = mean((out - Y)^2), D = 2 * (out - Y) / length(Y)))
  }
  Y <- diag(ncol(out))[y, , drop = FALSE]                 # one-hot rows
  list(loss = cross_entropy_scores(out, y), D = (softmax(out) - Y) / nrow(out))
}


# Backpropagation in R --------------------------------------------------------

nn_backprop <- function(net, X, y, loss = "cross_entropy") {
  fwd <- nn_forward(net, X); A <- fwd$cache$A; Z <- fwd$cache$Z
  end <- loss_and_slope(fwd$output, y, loss)
  D   <- end$D; grads <- vector("list", length(net))       # A[[l]]: input of layer l
  for (l in rev(seq_along(net))) {
    grads[[l]] <- list(W = crossprod(A[[l]], D), b = colSums(D))
    if (l > 1) D <- tcrossprod(D, net[[l]]$W) * (Z[[l - 1]] > 0)
  }
  list(loss = end$loss, grads = grads)
}

xor_net <- list(list(W = matrix(1, 2, 2), b = c(0, -1)),
                list(W = matrix(c(1, -2), 2, 1), b = 0))
g <- nn_backprop(xor_net, rbind(c(1, 1)), y = 1, loss = "mse")$grads
cbind(W1 = g[[1]]$W, b1 = g[[1]]$b, W2 = drop(g[[2]]$W), b2 = c(g[[2]]$b, NA))


# Measure It ------------------------------------------------------------------

net_big <- nn_init(c(50, 200, 200, 10), seed = 6026)
X_big   <- matrix(rnorm(1000 * 50), 1000, 50)
y_big   <- sample(10, 1000, replace = TRUE)
sec <- function(f) system.time(for (r in 1:20) f())[["elapsed"]] / 20
t_fwd  <- sec(function() nn_forward(net_big, X_big))
t_grad <- sec(function() nn_backprop(net_big, X_big, y_big))
c(forward = t_fwd, gradient = t_grad, ratio = t_grad / t_fwd)

p_big <- length(unlist(net_big))
c(parameters = p_big, finite_difference_minutes = 2 * p_big * t_fwd / 60)


# Checking the Activity With Code ---------------------------------------------

tiny <- list(list(W = rbind(c(1, -1), c(0, 1)), b = c(1, 0)),
             list(W = rbind(1, 2), b = -1))
x <- rbind(c(2, 1))
g <- nn_backprop(tiny, x, y = 0, loss = "mse")
c(output = nn_forward(tiny, x)$output, loss = g$loss)
g1 <- g$grads[[1]]; g2 <- g$grads[[2]]
cbind(W1 = g1$W, b1 = g1$b, W2 = drop(g2$W), b2 = c(g2$b, NA))


# One Step Against the Gradient -----------------------------------------------

nn_update <- function(net, grads, step) {
  for (l in seq_along(net)) for (part in c("W", "b"))
    net[[l]][[part]] <- net[[l]][[part]] - step * grads[[l]][[part]]
  net
}
steps <- c(0, 0.01, 0.05, 0.1, 0.2)
loss_after <- function(s) nn_backprop(nn_update(tiny, g$grads, s), x, 0, "mse")$loss
rbind(step = steps, loss = sapply(steps, loss_after))


# Update Too Early, Pay Later -------------------------------------------------

step_mixed <- function(net, X, y, step) {               # WRONG on purpose
  fwd <- nn_forward(net, X); A <- fwd$cache$A; Z <- fwd$cache$Z
  D <- loss_and_slope(fwd$output, y, "cross_entropy")$D
  for (l in rev(seq_along(net))) {
    net[[l]]$W <- net[[l]]$W - step * crossprod(A[[l]], D)
    net[[l]]$b <- net[[l]]$b - step * colSums(D)
    if (l > 1) D <- tcrossprod(D, net[[l]]$W) * (Z[[l - 1]] > 0)    # already the new W
  }
  net
}

start <- nn_init(c(2, 16, 16, 2), seed = 6026)
after_500 <- function(step) {
  right <- wrong <- start
  for (i in 1:500) {
    right <- nn_update(right, nn_backprop(right, train$X, train$y)$grads, step)
    wrong <- step_mixed(wrong, train$X, train$y, step)
  }
  sapply(list(right = right, wrong = wrong), function(net) nn_backprop(net, train$X, train$y)$loss)
}
sapply(c(step_0.2 = 0.2, step_0.5 = 0.5, step_1 = 1), after_500)


# The Same Loop in R ----------------------------------------------------------

nn_fit <- function(net, X, y, step, n_steps) {
  loss <- numeric(n_steps)
  for (i in seq_len(n_steps)) {
    bp  <- nn_backprop(net, X, y)                  # forward, loss, backward
    net <- nn_update(net, bp$grads, step)          # all layers together
    loss[i] <- bp$loss
  }
  list(net = net, loss = loss)
}

start <- nn_init(c(2, 16, 16, 2), seed = 6026)
fit   <- nn_fit(start, train$X, train$y, step = 0.5, n_steps = 2000)
c(first = fit$loss[1], log_2 = log(2), last = fit$loss[2000])


# 354 Parameters, 2,000 Steps -------------------------------------------------

accuracy <- function(net, d) mean(max.col(nn_forward(net, d$X)$output) == d$y)
c(train = accuracy(fit$net, train), test = accuracy(fit$net, test))

par(mar = c(4.6, 5.4, 0.6, 1))
plot(fit$loss, type = "l", log = "y", lwd = 5, col = "#003366", xlab = "step", ylab = "training loss (log scale)",
     cex.lab = 1.5, cex.axis = 1.4)
abline(h = log(2), lty = 2, lwd = 3, col = "#e36414"); text(2000, log(2) * 0.6, "log 2: no knowledge", pos = 2, cex = 1.5, col = "#e36414")


# Watch the Boundary Learn ----------------------------------------------------

show_at <- c(0, 5, 10, 20, 35, 50, 75, 100, 130, 160, 200, 250, 300, 400, 600, 1000, 2000)
gx <- seq(-1.25, 1.25, length.out = 110); G <- as.matrix(expand.grid(gx, gx))
pal <- colorRampPalette(c("#6f8fb3", "#FFFFFF", "#f3b185"))(40)
net <- start; loss_so_far <- numeric(0)
for (i in 0:max(show_at)) {
  bp <- nn_backprop(net, train$X, train$y); loss_so_far[i + 1] <- bp$loss
  if (i %in% show_at) {
    layout(matrix(1:2, 1), widths = c(1, 1.25)); par(oma = c(0, 0, 2.6, 0), mar = c(4.5, 4.8, 0.5, 1))
    image(gx, gx, matrix(softmax(nn_forward(net, G)$output)[, 2], 110), col = pal, zlim = c(0, 1), asp = 1,
          xlab = "x1", ylab = "x2", cex.lab = 1.5, cex.axis = 1.3)
    contour(gx, gx, matrix(softmax(nn_forward(net, G)$output)[, 2], 110), levels = 0.5, add = TRUE, lwd = 5, drawlabels = FALSE)
    points(train$X, col = cls_col[train$y], pch = c(19, 4)[train$y], cex = 0.9, lwd = 2)
    plot(0:i, loss_so_far, type = if (i == 0) "p" else "l", pch = 19, log = "y", lwd = 5, col = "#003366", xlim = c(0, max(20, i)),
         ylim = c(0.001, 1), xlab = "step", ylab = "training loss (log scale)", cex.lab = 1.5, cex.axis = 1.3)
    points(i, bp$loss, pch = 19, cex = 2.5, col = "#e36414")
    n_wrong <- sum(max.col(nn_forward(net, train$X)$output) != train$y)
    phase <- if (i == 0) "Random weights" else if (n_wrong > 60) "First it finds a rough line" else if (n_wrong > 0) "Then it bends" else "All cases correct, now more confident"
    mtext(sprintf("%s. Step %d: loss %.3f, %d of 300 wrong", phase, i, bp$loss, n_wrong), outer = TRUE, cex = 1.7, font = 2, line = 0.5)
  }
  net <- nn_update(net, bp$grads, 0.5)
}


# What Did It Learn? New Coordinates ------------------------------------------

linear_view <- function(net) {
  A2 <- nn_forward(net, train$X)$cache$A[[3]]
  lm.fit(cbind(1, A2), ifelse(train$y == 2, 1, -1))$fitted.values      # sign = class
}
views <- cbind(before = linear_view(start), after = linear_view(fit$net))
colMeans((views > 0) == (train$y == 2))

par(mfrow = c(1, 2), mar = c(4.6, 4.8, 2.8, 1))
r_train <- sqrt(rowSums(train$X^2))
for (k in 1:2) {
  plot(views[, k], r_train, col = cls_col[train$y], pch = c(19, 4)[train$y], cex = 1.4, lwd = 2.5, xlab = "best linear rule in A2",
       ylab = "radius", main = c("Before training", "After training")[k], cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.7)
  abline(v = 0, lwd = 4, col = "#FFCC00")
}


# When the Signal Dies --------------------------------------------------------

layers <- c(1, 5, 10, 20)
signif(0.25^layers, 2)

n_dead <- function(step) {
  net <- nn_fit(start, train$X, train$y,
                step, n_steps = 1)$net
  Z <- nn_forward(net, train$X)$cache$Z
  sum(colSums(Z[[1]] > 0) == 0)
}
sapply(c(step_0.5 = 0.5, step_100 = 100),
       n_dead)


# Into the Package: SciComp 0.0.26 --------------------------------------------

# (not run on the slide)
# test_that("one case through the XOR network matches the hand computation", {
#   g <- nn_backprop(xor_net, rbind(c(1, 1)), 1, loss = "mse")
#   expect_equal(g$grads[[1]]$W, rbind(c(-2, 4), c(-2, 4)))
#   expect_equal(g$grads[[2]]$W, matrix(c(-4, -2), 2, 1))
# })
# test_that("with no hidden layer the gradient is zero at the least squares fit", {
#   fit <- lm(dist ~ speed, data = cars)
#   net <- list(list(W = matrix(coef(fit)[[2]]), b = coef(fit)[[1]]))
#   g <- nn_backprop(net, as.matrix(cars["speed"]), cars$dist, loss = "mse")
#   expect_equal(unlist(g$grads, use.names = FALSE), c(0, 0), tolerance = 1e-8)
# })

