# MSSC 6000 Scientific Computing: Sparse Computation
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/20-sparse.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# A Million Pages, Ten Links Each ---------------------------------------------

n <- 1e6; links <- 10 * n
c(dense_GB  = 8 * n^2 / 1e9,
  sparse_GB = 12 * links / 1e9)

par(mar = c(4.5, 5, 2.5, 1))
nn <- 10^seq(3, 8, length.out = 100)
plot(nn, 8 * nn^2 / 1e9, type = "l", log = "xy", lwd = 5, col = "#e36414", ylim = c(1e-4, 1e8),
     xlab = "number of pages n", ylab = "storage (GB)", main = "Same matrix, two representations",
     cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5)
lines(nn, 12 * 10 * nn / 1e9, lwd = 5, col = "#003366")
abline(h = 16, lty = 2, lwd = 2, col = "grey40")
text(1e3, 45, "16 GB laptop", pos = 4, cex = 1.4, col = "grey30")
text(1.5e6, 2e6, "dense", cex = 1.7, font = 2, col = "#e36414")
text(1.2e8, 0.02, "sparse, 10 links per page", pos = 2, cex = 1.5, font = 2, col = "#003366")


# Triplets: Row, Column, Value ------------------------------------------------

library(Matrix)
from <- c(1, 1, 2, 3, 3); to <- c(2, 3, 3, 1, 4)     # links 1 -> 2, 1 -> 3, 2 -> 3, ...
A <- sparseMatrix(i = to, j = from, x = 1, dims = c(4, 4))
A


# Compressed Columns: What R Really Stores ------------------------------------

A@x        # the values
A@i        # their rows, from 0
A@p        # where each column starts

par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(-1.3, 5.9), ylim = c(-0.4, 5.1), axes = FALSE, xlab = "", ylab = "")
cols <- c("#003366", "#e36414", "#FFCC00", "#E0E0E0"); own <- rep(1:4, diff(A@p))
text(-0.95, c(4.4, 3.2, 1.0), c("x", "i", "p"), cex = 2.2, font = 2, family = "mono")
for (k in 1:5) {
  rect(k - 1, 4, k, 4.8, col = cols[own[k]], border = "white", lwd = 3)
  rect(k - 1, 2.8, k, 3.6, col = cols[own[k]], border = "white", lwd = 3)
  tc <- if (own[k] == 3) "black" else "white"
  text(k - 0.5, c(4.4, 3.2), c(A@x[k], A@i[k]), cex = 2, font = 2, col = tc)
}
for (j in 1:5) {
  rect(j - 1, 0.6, j, 1.4, col = if (j < 5) cols[j] else "white", border = if (j < 5) "white" else "grey50", lwd = 3)
  text(j - 0.5, 1.0, A@p[j], cex = 2, font = 2, col = if (j %in% 1:2) "white" else "black")
  if (j < 5) text(j - 0.5, 0.25, paste("page", j), cex = 1.4)
  arrows(j - 0.5, 1.5, A@p[j], 2.72, length = 0.12, lwd = 2, col = "grey40")
}
text(4.5, 0.25, "end", cex = 1.4)


# Real Sizes, Measured --------------------------------------------------------

set.seed(6000)
measure <- function(density, n = 1000) {
  S <- rsparsematrix(n, n, density = density)
  c(density = density, dense_MB = as.numeric(object.size(as.matrix(S))) / 1e6,
    sparse_MB = as.numeric(object.size(S)) / 1e6)
}
t(sapply(c(0.001, 0.01, 0.1, 0.8), measure))


# A Product That Skips the Zeros ----------------------------------------------

csc_times <- function(A, x) {
  y <- numeric(nrow(A))
  for (j in seq_len(ncol(A))) {
    stored <- seq_len(A@p[j + 1] - A@p[j]) + A@p[j]      # positions of column j
    rows   <- A@i[stored] + 1
    y[rows] <- y[rows] + A@x[stored] * x[j]
  }
  y
}
rbind(ours = csc_times(A, 1:4), Matrix = as.vector(A %*% 1:4))


# Does It Pay Off? ------------------------------------------------------------

set.seed(6000); n <- 4000
from <- rep(1:n, each = 20); to <- sample(n, 20 * n, replace = TRUE)
S <- sparseMatrix(i = to, j = from, x = 1, dims = c(n, n))
D <- as.matrix(S); x <- runif(n)
ms <- function(M) system.time(for (r in 1:40) M %*% x)[["elapsed"]] / 40 * 1000
time <- c(dense = ms(D), sparse = ms(S)); round(time, 2)


# Fill-In: Sparse In, Dense Out -----------------------------------------------

m <- 40
H <- diag(m + 1, m); H[1, ] <- H[, 1] <- 1; H[1, 1] <- m + 1
first <- as(H, "CsparseMatrix"); last <- first[m:1, m:1]
fac <- function(M) chol(forceSymmetric(M))
show_pattern <- function(M, title) {
  M <- as.matrix(M) != 0
  image(1:m, 1:m, t(M[m:1, ]) * 1, col = c("white", "#003366"), axes = FALSE, xlab = "", ylab = "",
        main = sprintf("%s: %d nonzeros", title, sum(M)), cex.main = 2.4, asp = 1)
  rect(0.5, 0.5, m + 0.5, m + 0.5, border = "grey50")
}
par(mfrow = c(1, 3), mar = c(1, 1, 3.5, 1))
show_pattern(first, "Hub first")
show_pattern(fac(first), "Its factor")
show_pattern(fac(last), "Factor, hub last")


# The Random Surfer -----------------------------------------------------------

web8 <- rbind(c(1,2), c(1,3), c(2,3), c(3,1), c(3,4), c(4,3), c(4,8), c(5,3), c(5,6), c(6,5), c(7,1), c(7,3))
A8 <- sparseMatrix(i = web8[, 2], j = web8[, 1], x = 1, dims = c(8, 8))
xy8 <- cbind(c(2, 0.6, 4, 6.4, 5.4, 8, 1.6, 8.8), c(5.2, 3.2, 3, 4.9, 0.7, 0.9, 0.7, 4.9))
draw_web <- function(links, xy, r = rep(1 / nrow(xy), nrow(xy)), title = "", scale = 1.4, value = TRUE,
                     label = seq_len(nrow(xy)), col = NULL, cex = 1.5) {
  rad <- sqrt(0.36^2 + scale^2 * r)
  if (is.null(col)) col <- colorRampPalette(c("#A7D5E8", "#003366"))(100)[pmin(100, 1 + floor(220 * r))]
  plot(NULL, xlim = range(xy[, 1]) + c(-1, 1), ylim = range(xy[, 2]) + if (value) c(-1.6, 1.3) else c(-0.8, 0.8), asp = 1, axes = FALSE,
       xlab = "", ylab = "", main = title, cex.main = 1.6)
  for (e in seq_len(nrow(links))) {
    a <- xy[links[e, 1], ]; b <- xy[links[e, 2], ]; u <- (b - a) / sqrt(sum((b - a)^2)); w <- c(-u[2], u[1]) * 0.13
    p <- a + u * rad[links[e, 1]] + w; q <- b - u * (rad[links[e, 2]] + 0.06) + w
    arrows(p[1], p[2], q[1], q[2], length = 0.13, lwd = 2.5, col = "grey45")
  }
  symbols(xy[, 1], xy[, 2], circles = rad, inches = FALSE, add = TRUE, bg = col, fg = "white", lwd = 2)
  dark <- colSums(col2rgb(col) * c(0.3, 0.6, 0.1)) < 130
  text(xy[, 1], xy[, 2], label, cex = cex, font = 2, col = ifelse(dark, "white", "black"))
  up <- ifelse(xy[, 2] > 2.5, 1, -1)
  if (value) text(xy[, 1], xy[, 2] + up * (rad + 0.28), sprintf("%.0f%%", 100 * r), cex = cex * 0.8, col = "#e36414", font = 2)
}
par(mar = c(0, 0, 2.5, 0))
draw_web(web8, xy8, value = FALSE, title = "A web with eight pages", col = rep(c("#A7D5E8", "#FFCC00"), c(7, 1)), cex = 2)


# Two Ways to Break the Surfer ------------------------------------------------

out <- colSums(A8)               # m_j
w   <- ifelse(out > 0, 1 / out, 0)
P   <- A8 %*% Diagonal(x = w)
r   <- rep(1 / 8, 8); left <- 1
for (k in 1:30) {
  r <- as.vector(P %*% r)
  left[k + 1] <- sum(r)
}
round(left[c(1, 6, 11, 21, 31)], 3)

# 1 -> 2 -> 3 -> 1   and   4 <-> 5
B <- sparseMatrix(i = c(2, 3, 1, 5, 4),
                  j = 1:5, x = 1)
r1 <- c(1, 1, 1, 0, 0) / 3
r2 <- c(0, 0, 0, 1, 1) / 2
c(max(abs(B %*% r1 - r1)),
  max(abs(B %*% r2 - r2)))


# The Rank-One Trick: Never Form G --------------------------------------------

google_step <- function(P, r, d) {
  y <- d * as.vector(P %*% r)          # follow links: O(nnz)
  y + (1 - sum(y)) / length(y)         # dangling pages and random jumps: O(n)
}


# PageRank in Ten Lines -------------------------------------------------------

pagerank <- function(A, d = 0.85, tol = 1e-10, max_iter = 1000) {
  out <- colSums(A)                                   # links leaving each page
  P   <- A %*% Diagonal(x = ifelse(out > 0, 1 / out, 0))
  r   <- rep(1 / nrow(A), nrow(A)); change <- numeric(0)
  for (k in seq_len(max_iter)) {
    r_new <- google_step(P, r, d)
    change[k] <- sum(abs(r_new - r)); r <- r_new
    if (change[k] < tol) break
  }
  list(solution = r, value = change[k], evals = k, trace = change)
}

fit <- pagerank(A8); round(fit$solution, 3)
c(best = which.max(fit$solution), iterations = fit$evals)


# Watching the Rank Flow ------------------------------------------------------

P8 <- A8 %*% Diagonal(x = ifelse(colSums(A8) > 0, 1 / colSums(A8), 0))
r <- as.numeric(1:8 == 7); chg <- numeric(0); K <- 14
for (k in 0:K) {
  if (k > 0) { new <- google_step(P8, r, 0.85); chg[k] <- sum(abs(new - r)); r <- new }
  layout(matrix(1:2, 1), widths = c(1.75, 1)); par(mar = c(0, 0, 3, 0))
  lead <- which(r > max(r) - 1e-9)
  draw_web(web8, xy8, r, title = if (k == 0) "Start: every surfer is on page 7" else
    sprintf("Iteration %d: total change %.4f. %s %s", k, chg[k], if (length(lead) > 1) "Leaders: pages" else "Leader: page", paste(lead, collapse = " and ")), scale = 1.25, cex = 1.7)
  par(mar = c(5, 5, 3, 1))
  plot(NULL, xlim = c(1, K), ylim = c(1e-4, 2.5), log = "y", xlab = "iteration", ylab = "change", yaxt = "n",
       cex.lab = 1.6, cex.axis = 1.4, main = "Change per iteration", cex.main = 1.5)
  axis(2, 10^(-4:0), c("0.0001", "0.001", "0.01", "0.1", "1"), cex.axis = 1.3)
  lines(1:K, 2 * 0.85^(0:(K - 1)), lty = 2, lwd = 3, col = "#e36414")
  text(K, 1.3, expression("bound " * 2 %.% 0.85^{k - 1}), cex = 1.5, col = "#e36414", pos = 2)
  if (k > 0) lines(seq_len(k), chg, type = "b", pch = 19, lwd = 3, cex = 1.4, col = "#003366")
}


# Validate Against a Dense Oracle ---------------------------------------------

google_matrix <- function(A, d = 0.85) {
  A <- as.matrix(A); n <- nrow(A); out <- colSums(A)
  P <- sapply(1:n, function(j) if (out[j] > 0) A[, j] / out[j] else rep(1 / n, n))
  d * P + (1 - d) / n
}

oracle <- function(A) { v <- Re(eigen(google_matrix(A))$vectors[, 1]); v / sum(v) }
set.seed(6000)
error <- replicate(100, {
  W <- matrix(rbinom(50^2, 1, 0.03), 50)               # about 1 page in 5 is dangling
  max(abs(oracle(W) - pagerank(W)$solution))
})
max(error)


# Group Activity: Two Iterations by Hand --------------------------------------

web4 <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 1), c(3, 4))
par(mar = c(0, 0, 0, 0))
draw_web(web4, cbind(c(0, 0, 3.4, 3.4), c(3.4, 0, 3.4, 0)), value = FALSE, scale = 1.3,
         col = rep(c("#A7D5E8", "#FFCC00"), c(3, 1)), cex = 2.6)


# Checking the Activity With Code ---------------------------------------------

A4 <- sparseMatrix(i = c(2, 3, 3, 1, 4), j = c(1, 1, 2, 3, 3), x = 1, dims = c(4, 4))
P4 <- A4 %*% Diagonal(x = c(1/2, 1, 1/2, 0))
r0 <- rep(25, 4)
step_right <- function(r) { y <- 0.8 * as.vector(P4 %*% r); y + (100 - sum(y)) / 4 }
step_wrong <- function(r) 0.8 * as.vector(P4 %*% r) + 5     # page 4 is forgotten
rbind(right_1 = step_right(r0), right_2 = step_right(step_right(r0)),
      wrong_1 = step_wrong(r0), wrong_2 = step_wrong(step_wrong(r0)))


# Why the Error Shrinks by the Factor d or More -------------------------------

d <- c(0.5, 0.85, 0.95, 0.99)
data.frame(d, iterations = ceiling(log(1e-10 / 2) / log(d)))


# The Bound and Two Real Traces -----------------------------------------------

set.seed(6000); g <- rep(1:2, each = 30)
two <- matrix(rbinom(3600, 1, 0.2), 60) * outer(g, g, "=="); two[45, 3] <- two[50, 9] <- 1
f1 <- pagerank(A8); f2 <- pagerank(two)
rate <- function(f) { x <- f$trace; k <- length(x); (x[k] / x[k - 10])^(1 / 10) }
par(mfrow = c(1, 2), mar = c(5, 5.5, 3, 1))
plot(NULL, xlim = c(1, 140), ylim = c(1e-10, 5), log = "y", xlab = "iteration", ylab = "change", yaxt = "n",
     cex.lab = 1.7, cex.axis = 1.5, main = "Damping 0.85, two different webs", cex.main = 1.7)
axis(2, 10^c(-10, -5, 0), expression(10^-10, 10^-5, 1), cex.axis = 1.5)
lines(1:140, 2 * 0.85^(0:139), lty = 2, lwd = 4, col = "#e36414")
lines(f1$trace, lwd = 5, col = "#003366"); lines(f2$trace, lwd = 5, col = "#F26BAA")
legend("topright", c("bound", "two almost closed groups", "eight pages"), lwd = 4, lty = c(2, 1, 1),
       col = c("#e36414", "#F26BAA", "#003366"), cex = 1.5, bty = "n")
dd <- c(0.5, 0.85, 0.95); cl <- c("#A7D5E8", "#F26BAA", "#003366")
plot(NULL, xlim = c(1, 420), ylim = c(1e-10, 5), log = "y", xlab = "iteration", ylab = "change", yaxt = "n",
     cex.lab = 1.7, cex.axis = 1.5, main = "Two almost closed groups", cex.main = 1.7)
axis(2, 10^c(-10, -5, 0), expression(10^-10, 10^-5, 1), cex.axis = 1.5)
for (i in 1:3) lines(pagerank(two, d = dd[i])$trace, lwd = 5, col = cl[i])
legend("topright", paste("d =", dd), lwd = 5, col = cl, cex = 1.5, bty = "n")


# A Large Random Web ----------------------------------------------------------

set.seed(6000); n <- 1e6; m <- 1e7                       # pages and links
from <- sample.int(0.95 * n, m, replace = TRUE)
site <- 100 * ((from - 1) %/% 100)                       # site of the page
to   <- ifelse(runif(m) < 0.8, site + ceiling(100 * runif(m)^2), ceiling(n * runif(m)^3))
web  <- sparseMatrix(i = to, j = from, x = 1, dims = c(n, n))
time <- system.time(big <- pagerank(web))[["elapsed"]]
c(GB = as.numeric(object.size(web)) / 1e9, iterations = big$evals, seconds = time)

P <- web %*% Diagonal(x = 1 / pmax(colSums(web), 1)); r <- big$solution
c(sum = sum(r), smallest = min(r) * n / 0.15,
  residual = sum(abs(google_step(P, r, 0.85) - r)))


# The Same Trick for Principal Components -------------------------------------

set.seed(6000)
X <- rsparsematrix(1e5, 5000, density = 0.002)         # 100,000 documents, 5,000 words
xbar <- colMeans(X); v <- rnorm(5000)
centered_times <- function(X, xbar, v) as.vector(X %*% v) - sum(xbar * v)
sub <- 1:500                                           # check on 500 documents
check <- as.vector(sweep(as.matrix(X[sub, ]), 2, xbar) %*% v)
c(sparse_MB = as.numeric(object.size(X)) / 1e6, dense_MB = 8 * 1e5 * 5000 / 1e6,
  error = max(abs(check - centered_times(X[sub, ], xbar, v))))


# Into the Package: SciComp 0.0.20 --------------------------------------------

# (not run on the slide)
# test_that("sparse PageRank agrees with the dense eigenvector", {
#   set.seed(20)
#   for (i in 1:20) {
#     A <- matrix(rbinom(400, 1, 0.08), 20)                   # some pages are dangling
#     v <- Re(eigen(google_matrix(A))$vectors[, 1])
#     expect_equal(pagerank(A)$solution, v / sum(v), tolerance = 1e-8)
#   }
# })

