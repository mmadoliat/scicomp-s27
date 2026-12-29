# MSSC 6000 Scientific Computing: Checking and Training
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/27-gradient-check.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 27: Checking and Training -------------------------------------------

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
  E <- exp(Z - Z[cbind(seq_len(nrow(Z)), max.col(Z, "first"))])
  E / rowSums(E)
}
cross_entropy_scores <- function(Z, y) {
  m <- Z[cbind(seq_len(nrow(Z)), max.col(Z, "first"))]
  mean(m + log(rowSums(exp(Z - m))) - Z[cbind(seq_along(y), y)])
}
# nn_backprop() of Lecture 26, with a switch that plants a bug
make_backprop <- function(bug = "none") function(net, X, y) {
  fwd <- nn_forward(net, X); A <- fwd$cache$A; Z <- fwd$cache$Z; out <- fwd$output
  Y <- diag(ncol(out))[y, , drop = FALSE]
  D <- (softmax(out) - Y) / (if (bug == "no 1/n") 1 else nrow(X))
  grads <- vector("list", length(net))
  for (l in rev(seq_along(net))) {
    db <- if (bug == "colMeans") colMeans(D) else if (bug == "b1 forgotten" && l == 1) 0 * colSums(D) else colSums(D)
    grads[[l]] <- list(W = crossprod(A[[l]], D), b = db)
    if (l > 1) D <- tcrossprod(D, net[[l]]$W) * (if (bug == "gate" && l == 3) 1 else Z[[l - 1]] > 0)
  }
  list(loss = cross_entropy_scores(out, y), grads = grads)
}
nn_backprop <- make_backprop()
nn_update <- function(net, grads, step) {
  for (l in seq_along(net)) for (part in c("W", "b"))
    net[[l]][[part]] <- net[[l]][[part]] - step * grads[[l]][[part]]
  net
}
make_spirals <- function(n, sd = 0.06) {
  y <- rep(1:2, length.out = n)
  r <- sqrt(runif(n, 0.02, 1))
  angle <- 2.5 * pi * r + pi * (y - 1)
  list(X = r * cbind(cos(angle), sin(angle)) + rnorm(2 * n, sd = sd), y = y)
}
accuracy <- function(net, d) mean(max.col(nn_forward(net, d$X)$output) == d$y)


# One of These Programs Is Wrong ----------------------------------------------

set.seed(6026)
train <- make_spirals(300)
programs <- list(A = make_backprop("gate"), B = make_backprop("none"))
start <- nn_init(c(2, 16, 16, 2), seed = 6027)
run <- lapply(programs, function(bp) {
  net <- start; loss <- numeric(1500)
  for (i in 1:1500) { g <- bp(net, train$X, train$y); loss[i] <- g$loss; net <- nn_update(net, g$grads, 0.2) }
  list(net = net, loss = loss)
})

par(mar = c(4.6, 5.4, 0.8, 1))
matplot(cbind(run$A$loss, run$B$loss), type = "l", lty = 1, lwd = 6, log = "y", col = c("#e36414", "#003366"),
        xlab = "step", ylab = "training loss (log scale)", cex.lab = 1.6, cex.axis = 1.4)
legend("topright", c("program A", "program B"), lwd = 6, col = c("#e36414", "#003366"), cex = 1.7, bty = "n")

round(sapply(run, function(r) c(final_loss = r$loss[1500], accuracy = accuracy(r$net, train))), 4)


# An Independent Referee ------------------------------------------------------

loss_of   <- function(net, X, y) cross_entropy_scores(nn_forward(net, X)$output, y)
num_block <- function(net, X, y, l, part, h) {        # e.g. l = 2, part = "W"
  g <- net[[l]][[part]]                               # right shape, wrong values
  for (i in seq_along(g)) {
    up <- down <- net
    up[[l]][[part]][i]   <- up[[l]][[part]][i] + h
    down[[l]][[part]][i] <- down[[l]][[part]][i] - h
    g[i] <- (loss_of(up, X, y) - loss_of(down, X, y)) / (2 * h)
  }
  g
}


# The Gradient Check ----------------------------------------------------------

rel_error <- function(g, g_num) {
  norm2 <- function(v) sqrt(sum(v^2))
  norm2(g - g_num) / max(norm2(g) + norm2(g_num), 1e-300)          # 0 if both are zero
}

grad_check <- function(net, X, y, h = 1e-5, backprop = nn_backprop) {
  g <- backprop(net, X, y)$grads
  report <- c()
  for (l in seq_along(net)) for (part in c("W", "b"))
    report[paste0(part, l)] <-
      rel_error(g[[l]][[part]], num_block(net, X, y, l, part, h))
  report
}


# A First Report --------------------------------------------------------------

set.seed(4)
X8 <- matrix(rnorm(24), 8, 3); y8 <- c(1, 2, 3, 1, 2, 3, 1, 2)
small <- nn_init(c(3, 6, 5, 3), seed = 5)
for (l in 1:3) small[[l]]$b <- rnorm(length(small[[l]]$b), sd = 0.1)
signif(grad_check(small, X8, y8), 2)


# The Verdict on Programs A and B ---------------------------------------------

downhill <- local({                      # does program A move against the true gradient?
  net <- start; positive <- logical(1500)
  for (i in 1:1500) {
    a <- programs$A(net, train$X, train$y)$grads; b <- programs$B(net, train$X, train$y)$grads
    positive[i] <- sum(unlist(a) * unlist(b)) > 0
    net <- nn_update(net, a, 0.2)
  }
  mean(positive)
})

signif(sapply(programs, function(bp) grad_check(small, X8, y8, backprop = bp)), 2)


# Choosing h: Not Too Small ---------------------------------------------------

one_sided <- function(net, X, y, h) {
  g <- nn_backprop(net, X, y)$grads; base <- loss_of(net, X, y); r <- c()
  for (l in seq_along(net)) for (part in c("W", "b")) {
    num <- net[[l]][[part]]
    for (i in seq_along(num)) { up <- net; up[[l]][[part]][i] <- up[[l]][[part]][i] + h; num[i] <- (loss_of(up, X, y) - base) / h }
    r[paste0(part, l)] <- rel_error(g[[l]][[part]], num)
  }
  max(r)
}
hs <- 10^seq(-1, -14, by = -0.5)
e_central <- sapply(hs, function(h) max(grad_check(small, X8, y8, h = h)))
e_one     <- sapply(hs, function(h) one_sided(small, X8, y8, h))
par(mar = c(4.8, 5.6, 0.8, 1))
matplot(hs, cbind(e_central, e_one), log = "xy", type = "b", pch = 19, lty = 1, lwd = 5, cex = 1.4, col = c("#003366", "#e36414"),
        xlab = "step h", ylab = "largest relative error", cex.lab = 1.7, cex.axis = 1.4, xlim = rev(range(hs)))
abline(v = c(.Machine$double.eps^(1 / 3), sqrt(.Machine$double.eps)), lty = 2, lwd = 3, col = c("#003366", "#e36414"))
legend("bottomleft", c("central", "one-sided"), col = c("#003366", "#e36414"), lwd = 5, pch = 19, cex = 1.6, bty = "n")
text(1e-4, 1e-3, "truncation", cex = 1.5); text(1e-11, 1e-8, "rounding", cex = 1.5)


# Sometimes the Referee Is Wrong ----------------------------------------------

fresh <- nn_init(c(3, 6, 5, 3), seed = 5)
signif(grad_check(fresh, X8, y8), 2)
A1 <- nn_forward(fresh, X8)$cache$A[[2]]
which(rowSums(A1) == 0)                        # cases that switch off all of layer 1


# Group Activity: Four Reports, Four Diagnoses --------------------------------

reports <- rbind(
  P = grad_check(small, X8, y8, backprop = make_backprop("no 1/n")),
  Q = grad_check(small, X8, y8, backprop = make_backprop("colMeans")),
  R = grad_check(small, X8, y8, backprop = make_backprop("b1 forgotten")),
  S = grad_check(small, X8, y8, h = 1e-13))

knitr::kable(apply(reports, 2, function(v) formatC(v, format = "g", digits = 2)), align = "c")


# Checking the Activity With Code ---------------------------------------------

r <- reports["P", "W1"]
c(r = r, c = (1 + r) / (1 - r))                    # P: too large by a factor n = 8

g_Q <- make_backprop("colMeans")(small, X8, y8)$grads[[2]]$b
round(g_Q / num_block(small, X8, y8, 2, "b", 1e-5), 4)       # Q: too small, factor 1/8
g_R <- make_backprop("b1 forgotten")(small, X8, y8)$grads[[1]]$b
g_R                                                # R: zero, not a wrong sign
signif(grad_check(small, X8, y8, h = 1e-5), 2)     # S: same gradient, better h


# Noise and Cost, Measured ----------------------------------------------------

set.seed(6027)
big <- make_spirals(2048)
net_mid <- nn_init(c(2, 16, 16, 2), seed = 6027)
for (i in 1:30) net_mid <- nn_update(net_mid, nn_backprop(net_mid, big$X, big$y)$grads, 0.5)

grad_vec <- function(i)
  unlist(nn_backprop(net_mid, big$X[i, , drop = FALSE], big$y[i])$grads)
g_full <- grad_vec(1:2048)
noise <- function(m) {                                 # typical size of the error
  err2 <- replicate(200, sum((grad_vec(sample(2048, m)) - g_full)^2))
  sqrt(mean(err2) / sum(g_full^2))
}
millis <- function(m) system.time(for (r in 1:200) grad_vec(1:m))[["elapsed"]] * 5
m <- 4^(0:5)
measured <- rbind(batch = m, error = sapply(m, noise), millis = sapply(m, millis))
round(measured, 2)


# Half the Noise for Four Times the Work? -------------------------------------

par(mfrow = c(1, 2), mar = c(4.8, 5.2, 0.8, 1))
plot(m, measured[2, ], log = "xy", type = "b", pch = 19, lwd = 5, cex = 1.6, col = "#003366", xlab = "batch size m", ylab = "relative error",
     cex.lab = 1.7, cex.axis = 1.4)
lines(m, measured[2, 1] / sqrt(m), lty = 2, lwd = 4, col = "#e36414"); legend("bottomleft", "slope -1/2", lty = 2, lwd = 4, col = "#e36414", cex = 1.6, bty = "n")
plot(m, measured[3, ], log = "x", type = "b", pch = 19, lwd = 5, cex = 1.6, col = "#003366", xlab = "batch size m", ylab = "ms per gradient",
     cex.lab = 1.7, cex.axis = 1.4, ylim = c(0, max(measured[3, ])))


# Epochs, Batches and Shuffling -----------------------------------------------

make_batches <- function(n, batch_size)
  split(sample(n), ceiling(seq_len(n) / batch_size))       # shuffle, then cut
set.seed(6027)
batches <- make_batches(10, 4)
str(batches)
identical(sort(unlist(batches, use.names = FALSE)), 1:10)  # every case exactly once


# Mini-Batch Training in R ----------------------------------------------------

nn_train <- function(net, X, y, step, epochs, batch_size, seed, decay = 0) {
  set.seed(seed); value <- numeric(epochs)
  for (e in seq_len(epochs)) {
    for (i in make_batches(nrow(X), batch_size)) {
      g   <- nn_backprop(net, X[i, , drop = FALSE], y[i])$grads
      net <- nn_update(net, g, step / (1 + decay * (e - 1)))
    }
    value[e] <- loss_of(net, X, y)                             # loss on all cases
  }
  list(net = net, trace = data.frame(iter = seq_len(epochs), value = value))
}

fit <- nn_train(start, train$X, train$y, 0.3, epochs = 100, batch_size = 25, seed = 1)
c(loss = fit$trace$value[100], accuracy = accuracy(fit$net, train))

full <- start; full_passes <- 0
while (loss_of(full, train$X, train$y) > fit$trace$value[100] && full_passes < 5000) {
  full <- nn_update(full, nn_backprop(full, train$X, train$y)$grads, 0.3)
  full_passes <- full_passes + 1
}


# Same Data Passes, Three Batch Sizes -----------------------------------------

set.seed(6027)
n2 <- 200
U <- matrix(rnorm(2 * n2), n2, 2) %*% matrix(c(1, 0.6, 0, 0.8), 2, 2)
v <- rbinom(n2, 1, plogis(U %*% c(2, -1)))
f2 <- function(b) { s <- U %*% b; mean(log1p(exp(s)) - v * s) }
g2 <- function(b, i) { u <- U[i, , drop = FALSE]; drop(crossprod(u, plogis(u %*% b) - v[i])) / length(i) }
best <- optim(c(0, 0), f2, function(b) g2(b, 1:n2), method = "BFGS")
sgd_path <- function(m, step, epochs, seed, decay = 0) {
  set.seed(seed); b <- c(-2, 2); P <- matrix(b, 1)
  for (e in seq_len(epochs)) for (i in make_batches(n2, m)) { b <- b - step / (1 + decay * (e - 1)) * g2(b, i); P <- rbind(P, b) }
  P
}
paths <- list(sgd_path(200, 0.8, 5, 1), sgd_path(20, 0.8, 5, 1), sgd_path(1, 0.8, 5, 1))
sizes2 <- c(200, 20, 1); names2 <- c("full batch (200)", "mini-batch (20)", "single case (1)")
b1 <- seq(-2.8, 4, length.out = 90); b2 <- seq(-3, 2.9, length.out = 90)
surf <- outer(b1, b2, Vectorize(function(p, q) f2(c(p, q))))
for (pass in seq(0, 5, by = 0.25)) {
  par(mfrow = c(1, 3), oma = c(0, 0, 3, 0), mar = c(4.6, 4.8, 3.6, 0.8))
  for (k in 1:3) {
    done <- 1 + floor(pass * n2 / sizes2[k]); P <- paths[[k]][seq_len(done), , drop = FALSE]
    contour(b1, b2, surf, levels = f2(best$par) + c(0.01, 0.05, 0.12, 0.25, 0.45, 0.7, 1, 1.4, 1.9, 2.5), drawlabels = FALSE, col = "grey70", lwd = 2,
            xlab = expression(theta[1]), ylab = expression(theta[2]), cex.lab = 1.9, cex.axis = 1.6,
            main = sprintf("%s\n%d updates, loss %.3f", names2[k], done - 1, f2(P[done, ])), cex.main = 1.9)
    lines(P, col = c("#003366", "#e36414", "#F26BAA")[k], lwd = 3); points(P, pch = 19, cex = if (k == 3) 0.6 else 1.4, col = c("#003366", "#e36414", "#F26BAA")[k])
    points(P[done, 1], P[done, 2], pch = 21, bg = "#FFCC00", cex = 3, lwd = 2)
    points(best$par[1], best$par[2], pch = 4, cex = 3, lwd = 6)
  }
  msg <- if (pass == 0) "Same start, same step size, same loss surface" else if (pass < 1) "The full batch is still computing its first gradient" else
    if (pass < 5) "Few exact steps, many noisy steps" else "Equal work: too slow, about right, fast but never at rest"
  mtext(sprintf("After %.2f passes over the data. %s", pass, msg), outer = TRUE, cex = 1.6, font = 2, line = 0.6)
}


# Step Size and Decay ---------------------------------------------------------

par(mfrow = c(1, 2), mar = c(4.8, 5.4, 2.8, 1))
cols <- c("#A7D5E8", "#003366", "#e36414")
curves <- sapply(c(0.005, 0.3, 3), function(s) nn_train(start, train$X, train$y, s, 60, 25, 6027)$trace$value)
matplot(curves, type = "l", lty = 1, lwd = 5, log = "y", ylim = c(0.003, 1), col = cols, xlab = "epoch", ylab = "training loss", main = "Network on the spirals, batches of 25",
        cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.6)
legend("bottomleft", c("step 0.005", "step 0.3", "step 3"), lwd = 5, col = cols, cex = 1.5, bty = "n")
excess <- function(decay) rowMeans(sapply(1:6, function(s) {
  P <- sgd_path(1, 0.8, 30, s, decay); apply(P[1 + n2 * (1:30), ], 1, f2) - f2(best$par) }))
ex <- cbind(excess(0), excess(1))
matplot(ex, type = "l", lty = 1, lwd = 5, log = "y", ylim = c(5e-6, 0.1), col = c("#F26BAA", "#003366"), xlab = "epoch", ylab = "loss above the minimum",
        main = "Single-case descent, two parameters", cex.lab = 1.7, cex.axis = 1.4, cex.main = 1.6)
legend("bottomleft", c("constant step 0.8", "step 0.8 / epoch"), lwd = 5, col = c("#F26BAA", "#003366"), cex = 1.5, bty = "n")


# Batch Size in Practice ------------------------------------------------------

trial <- function(m) {
  tm  <- system.time(a <- nn_train(start, big$X, big$y, 0.05, 5, m, 6027))[["elapsed"]]
  b   <- nn_train(start, big$X, big$y, 0.5, 5, m, 6027)
  mem <- as.numeric(object.size(nn_forward(start, big$X[seq_len(m), , drop = FALSE])$cache)) / 1e6
  c("updates per epoch" = ceiling(2048 / m), "seconds per epoch" = tm / 5, "cache (MB)" = mem,
    "loss, step 0.05" = a$trace$value[5], "loss, step 0.5" = b$trace$value[5])
}
tab <- t(sapply(c(1, 16, 128, 2048), trial))
show_tab <- sapply(seq_len(ncol(tab)), function(j) vapply(if (j == 1) tab[, 1] else signif(tab[, j], 2), function(v)
  format(v, scientific = FALSE, drop0trailing = TRUE), character(1)))
colnames(show_tab) <- colnames(tab)
knitr::kable(cbind("batch size" = c(1, 16, 128, 2048), show_tab), align = "c", row.names = FALSE)


# Same Code, Other Seeds ------------------------------------------------------

final <- function(seed) {
  net <- nn_init(c(2, 16, 16, 2), seed = seed)
  nn_train(net, train$X, train$y, 0.3, epochs = 40, 25, seed)$trace$value[40]
}
runs <- sapply(1:10, final)
signif(range(runs), 2)
final(1) == final(1)

zero <- lapply(start, function(layer) lapply(layer, function(p) 0 * p))
nn_train(zero, train$X, train$y, 0.3, 40, 25, seed = 1)$trace$value[40]


# Cheap Tests Before a Long Run -----------------------------------------------

ten <- nn_train(start, train$X[1:10, ], train$y[1:10], step = 0.3, epochs = 500,
                batch_size = 10, seed = 1)
c(log_K        = log(2),
  first_loss   = loss_of(start, train$X, train$y),
  worst_block  = max(grad_check(small, X8, y8)),
  loss_ten     = ten$trace$value[500])


# An AI Shuffled the Data -----------------------------------------------------

ai_runs <- sapply(1:10, function(seed) {
  set.seed(seed); net <- start; X <- train$X; y <- train$y; n <- nrow(X)
  for (e in 1:100) {
    X <- X[sample(nrow(X)), ]
    y <- y[sample(length(y))]
    for (i in split(seq_len(n), ceiling(seq_len(n) / 25)))
      net <- nn_update(net, nn_backprop(net, X[i, ], y[i])$grads, 0.3)
  }
  c(loss = loss_of(net, train$X, train$y), accuracy = 100 * accuracy(net, train))
})


# Into the Package: SciComp 0.0.27 --------------------------------------------

# (not run on the slide)
# test_that("grad_check accepts the correct gradient and finds a planted bug", {
#   expect_lt(grad_check(net, X, y), 1e-6)
#   no_bias <- function(net, X, y, loss) {
#     out <- nn_backprop(net, X, y, loss)
#     out$grads[[1]]$b <- 0 * out$grads[[1]]$b
#     out
#   }
#   expect_equal(grad_check(net, X, y, by_block = TRUE, backprop = no_bias)[["b1"]], 1)
# })

