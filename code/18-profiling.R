# MSSC 6000 Scientific Computing: Vectorization and Profiling
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/18-profiling.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window
nrow_raw <- 900; nrow_raw


# A Report That Takes Too Long ------------------------------------------------

report <- function(raw) {
  X <- clean(raw)                      # drop sites with an extreme reading
  D <- distances(X)                    # distance between every pair of sites
  N <- neighbors(D, k = 5)             # distances to the 5 nearest neighbors
  bootstrap(rowMeans(N), B = 4000)     # standard error of the mean neighbor distance
}


# Here Is the Code. Vote Again. -----------------------------------------------

clean <- function(raw) {
  out <- NULL
  for (i in 1:nrow(raw)) if (all(abs(raw[i, ]) < 3.5)) out <- rbind(out, raw[i, ])
  as.matrix(out)
}
distances <- function(X) {
  n <- nrow(X); D <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) D[i, j] <- sqrt(sum((X[i, ] - X[j, ])^2))
  D
}

neighbors <- function(D, k) t(apply(D, 1, function(d) sort(d)[2:(k + 1)]))
bootstrap <- function(x, B) {
  m <- c()
  for (b in 1:B) m <- c(m, mean(sample(x, replace = TRUE)))
  sd(m)
}


# One Timing Is Not a Benchmark -----------------------------------------------

set.seed(6018)
raw <- as.data.frame(matrix(rnorm(nrow_raw * 5), ncol = 5))
X200 <- as.matrix(raw)[1:200, ]
round(replicate(8, system.time(distances(X200))[["elapsed"]]), 3)    # 8 equal calls

library(bench)
use_dist <- function(X) unname(as.matrix(dist(X)))           # base R, written in C
mark(distances(X200), use_dist(X200))[, c("expression", "min", "median", "mem_alloc")]


# Ask R Where the Time Goes ---------------------------------------------------

prof <- tempfile()
Rprof(prof, interval = 0.01)
se <- report(raw)
Rprof(NULL)
p <- summaryRprof(prof)
steps <- c("clean", "distances", "neighbors", "bootstrap")
p$by.total[sprintf('"%s"', c("report", steps)), c("total.time", "total.pct")]


# Self Time and Total Time ----------------------------------------------------

head(p$by.self[, 1:2], 7)


# Amdahl's Law ----------------------------------------------------------------

amdahl <- function(f, s)
  1 / ((1 - f) + f / s)
f <- p$by.total['"distances"',
                "total.pct"] / 100
amdahl(f, s = c(10, 100, Inf))

s <- 10^seq(0, 3, length.out = 200); fs <- c(0.99, 0.95, 0.8, 0.5)
cols <- c("#003366", "#e36414", "#F26BAA", "#7aa9bd")
par(mar = c(5, 5, 1, 1))
plot(NULL, xlim = c(1, 1000), ylim = c(1, 100), log = "xy", xlab = "speedup s of the improved part",
     ylab = "speedup S of the whole program", cex.lab = 1.7, cex.axis = 1.5)
abline(h = c(1, 2, 5, 10, 20, 50, 100), col = "grey90")
for (i in 1:4) { lines(s, amdahl(fs[i], s), lwd = 6, col = cols[i])
                 text(900, amdahl(fs[i], 900) * 1.18, sprintf("f = %g", fs[i]), pos = 2, cex = 1.6, font = 2, col = cols[i]) }


# Four Fixes ------------------------------------------------------------------

clean2 <- function(raw) { M <- as.matrix(raw); M[rowSums(abs(M) >= 3.5) == 0, ] }
distances2 <- function(X) {
  s <- rowSums(X^2)
  sqrt(pmax(outer(s, s, "+") - 2 * tcrossprod(X), 0))      # explained later today
}
neighbors2 <- function(D, k)
  t(apply(D, 1, function(d) sort(d, partial = 1:(k + 1))[2:(k + 1)]))
bootstrap2 <- function(x, B)
  sd(colMeans(matrix(sample(x, length(x) * B, replace = TRUE), ncol = B)))

X <- clean(raw); D <- distances(X); N <- neighbors(D, 5); r <- rowMeans(N)
c(clean = all.equal(X, clean2(raw), check.attributes = FALSE),
  distances = all.equal(D, distances2(X), check.attributes = FALSE),
  neighbors = all.equal(N, neighbors2(D, 5)),
  bootstrap = all.equal(bootstrap(r, 4000), bootstrap2(r, 4000), tolerance = 0.05))


# Profile, Fix, Repeat --------------------------------------------------------

best_of <- function(expr_fun, reps = 3) min(replicate(reps, system.time(expr_fun())[["elapsed"]]))
r5 <- rowMeans(N)
t_old <- c(clean = best_of(function() clean(raw)), distances = best_of(function() distances(X)),
           neighbors = best_of(function() neighbors(D, 5)), bootstrap = best_of(function() bootstrap(r5, 4000)))
t_new <- c(clean = best_of(function() clean2(raw)), distances = best_of(function() distances2(X)),
           neighbors = best_of(function() neighbors2(D, 5)), bootstrap = best_of(function() bootstrap2(r5, 4000)))
step_col <- c(clean = "#FFCC00", distances = "#003366", neighbors = "#F26BAA", bootstrap = "#A7D5E8")
draw_rounds <- function(H, title, mark = NULL) {
  par(mar = c(4.5, 8.5, 3, 1))
  plot(NULL, xlim = c(0, sum(t_old) * 1.08), ylim = c(5.6, 0.3), yaxt = "n", ylab = "", xlab = "seconds (measured)",
       main = title, cex.main = 1.6, cex.lab = 1.5, cex.axis = 1.4, bty = "n")
  axis(2, at = 1:5, labels = c("original", paste("after fix", 1:4)), las = 1, tick = FALSE, cex.axis = 1.4)
  for (r in seq_len(nrow(H))) {
    e <- cumsum(H[r, ]); b <- c(0, head(e, -1))
    rect(b, r - 0.36, e, r + 0.36, col = step_col, border = "white", lwd = 2)
    if (r == nrow(H) && !is.null(mark)) rect(b[mark], r - 0.4, e[mark], r + 0.4, border = "#e36414", lwd = 7)
    text(e[4], r, sprintf("%.2f s", e[4]), pos = 4, cex = 1.5, font = 2, xpd = NA)
  }
  legend("bottomright", names(step_col), fill = step_col, cex = 1.5, bty = "n", inset = c(0.02, 0.04))
}
H <- rbind(t_old); fixed <- rep(FALSE, 4)
draw_rounds(H, "The original report: which block is the largest?")
for (r in 1:4) {
  now <- H[nrow(H), ]; k <- which.max(ifelse(fixed, -1, now))
  draw_rounds(H, sprintf(if (k == which.max(now)) "Round %d: the largest step is %s(), %.0f%% of the time. Replace it." else
    "Round %d: the largest step not yet replaced is %s(), %.0f%% of the time.", r, names(now)[k], 100 * now[k] / sum(now)), mark = k)
  now[k] <- t_new[k]; fixed[k] <- TRUE; H <- rbind(H, now)
  draw_rounds(H, sprintf("New %s(): %.2f s -> %s s. Whole report: %.1f times faster than at the start.",
                         names(now)[k], t_old[k], if (t_new[k] < 0.01) "below 0.01" else sprintf("%.2f", t_new[k]),
                         sum(t_old) / sum(now)))
}


# Checking the Activity With Code ---------------------------------------------

job <- data.frame(row.names = c("read", "interpolate", "solve", "maps"),
                  time = c(30, 110, 40, 20), faster = c(6, 20, 4, 10),
                  hours = c(4, 40, 1, 8))
job$saved    <- job$time - job$time / job$faster
job$speedup  <- 200 / (200 - job$saved)
job$per_hour <- job$saved / job$hours
job$runs_to_pay_back <- 3600 * job$hours / job$saved
round(job[order(-job$per_hour), ], 2)


# Growing a Vector Copies Everything ------------------------------------------

grow   <- function(n) { x <- c();         for (i in 1:n) x <- c(x, i^2); x }
fill   <- function(n) { x <- numeric(n);  for (i in 1:n) x[i] <- i^2;    x }
n <- c(1e4, 2e4, 4e4)
seconds <- function(f) sapply(n, function(m)
  min(replicate(2, system.time(f(m))[["elapsed"]])))
data.frame(n, grow = seconds(grow), fill = seconds(fill), copied_GB = 4 * n^2 / 1e9)


# Copy on Modify --------------------------------------------------------------

address <- function(v) { a <- tracemem(v); untracemem(v); a }
x <- runif(1e6)
y <- x
address(y) == address(x)              # one object with two names, no copy
y[1] <- 0
address(y) == address(x)              # now y has its own copy: 8 MB
before <- address(y); y[2] <- 0
address(y) == before                  # only one name: changed in place


# What Vectorization Is, and Is Not -------------------------------------------

set.seed(6018); u <- runif(1e5, -1, 1); v <- runif(1e5, -1, 1)
inside <- function(i) u[i]^2 + v[i]^2 < 1
with_loop   <- function() { k <- 0L; for (i in 1:1e5) if (inside(i)) k <- k + 1L; k }
with_vapply <- function() sum(vapply(1:1e5, inside, logical(1)))
vectorized  <- function() sum(u^2 + v^2 < 1)
mark(with_loop(), with_vapply(), vectorized())[, c("expression", "median", "mem_alloc")]


# From Two Loops to One Formula -----------------------------------------------

dist_vectorized <- function(X) {
  s  <- rowSums(X^2)
  D2 <- outer(s, s, "+") - 2 * tcrossprod(X)
  sqrt(pmax(D2, 0))
}


# Same Arithmetic, Different Speed --------------------------------------------

sizes  <- c(50, 100, 200, 400)
median_time <- function(f, Z) as.numeric(mark(f(Z), min_time = 0.2)$median)
timing <- sapply(sizes, function(n) {
  Z <- matrix(rnorm(n * 5), n)
  sapply(list(distances, use_dist, dist_vectorized), median_time, Z = Z)
})

par(mar = c(4.5, 6, 0.5, 1)); cols <- c("#e36414", "#003366", "#F26BAA")
matplot(sizes, t(timing) * 1000, log = "xy", type = "b", pch = 19, lty = 1, lwd = 5, cex = 1.6, col = cols, xaxt = "n",
        yaxt = "n", xlab = "number of points n", ylab = "milliseconds (median)", cex.lab = 1.6)
axis(1, at = sizes, cex.axis = 1.5); axis(2, at = 10^(-2:3), labels = c("0.01", "0.1", "1", "10", "100", "1000"), las = 1, cex.axis = 1.4)
legend("topleft", c("two R loops", "dist(), in C", "linear algebra"), col = cols, lwd = 5, cex = 1.5, bty = "n")


# The Price: Cancellation -----------------------------------------------------

set.seed(6018)
P <- matrix(rnorm(200 * 3, sd = 0.01), 200) + 1e4      # small cloud, far from the origin
s <- rowSums(P^2); D2 <- outer(s, s, "+") - 2 * tcrossprod(P)
data.frame(smallest_square = min(D2), negative = sum(D2 < 0))

exact <- use_dist(P)
rel_error <- function(D) max(abs(D - exact)) / max(exact)
Pc <- scale(P, scale = FALSE)                          # subtract the column means
c(raw = rel_error(dist_vectorized(P)), centered = rel_error(dist_vectorized(Pc)))


# Will It Fit in Memory? ------------------------------------------------------

n <- 10^(3:6)
data.frame(n = format(n, big.mark = ",", scientific = FALSE),
           gigabytes = format(8 * n^2 / 1e9, scientific = FALSE, drop0trailing = TRUE))


# Work in Blocks --------------------------------------------------------------

nearest_blocked <- function(X, block = 500) {
  n <- nrow(X); s <- rowSums(X^2); nn <- integer(n)
  for (start in seq(1, n, by = block)) {
    i  <- start:min(start + block - 1, n)
    D2 <- outer(s[i], s, "+") - 2 * tcrossprod(X[i, , drop = FALSE], X)
    D2[cbind(seq_along(i), i)] <- Inf               # a point is not its own neighbor
    nn[i] <- max.col(-D2, ties.method = "first")    # column of the smallest value
  }
  nn
}

D <- dist_vectorized(X); diag(D) <- Inf
identical(nearest_blocked(X, block = 64), unname(apply(D, 1, which.min)))


# How Large Should a Block Be? ------------------------------------------------

big     <- matrix(rnorm(4000 * 5), 4000)
blocks  <- c(1, 10, 100, 1000, 4000)
seconds <- sapply(blocks, function(b)
  min(replicate(5, system.time(nearest_blocked(big, b))[["elapsed"]])))
data.frame(block = blocks, seconds, one_block_MB = 8 * blocks * 4000 / 1e6)


# Into the Package: SciComp 0.0.18 --------------------------------------------

# (not run on the slide)
# test_that("both methods agree with each other and with stats::dist", {
#   set.seed(18)
#   for (shift in c(0, 1e4)) {                          # easy and difficult data
#     X <- matrix(rnorm(60), 20) + shift
#     slow <- pairwise_dist(X, "loop")
#     expect_equal(pairwise_dist(X, "vectorized"), slow, tolerance = 1e-10)
#     expect_equal(slow, unname(as.matrix(dist(X))))
#   }
# })

