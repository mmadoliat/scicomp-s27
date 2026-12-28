# MSSC 6000 Scientific Computing: Divide and Conquer
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/08-divide-conquer.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Do Two Risk Models Agree? ---------------------------------------------------

set.seed(6008)
kendall_time <- function(n) {
  x <- rnorm(n); y <- x + rnorm(n)                    # two related scores
  min(replicate(5, system.time(cor(x, y, method = "kendall"))[["user.self"]]))
}
sec <- sapply(c("n=2000" = 2000, "n=4000" = 4000), kendall_time)
c(sec, ratio = sec[[2]] / sec[[1]])                   # CPU seconds, doubling ratio


# Warm-Up: Binary Search ------------------------------------------------------

binary_search <- function(x, target) {
  lo <- 1; hi <- length(x); steps <- 0
  while (lo <= hi) {
    mid <- (lo + hi) %/% 2; steps <- steps + 1
    if (x[mid] == target) return(c(position = mid, steps = steps))
    if (x[mid] < target) lo <- mid + 1 else hi <- mid - 1
  }
  c(position = NA, steps = steps)
}
x <- seq(2, 2e6, by = 2)                              # one million sorted values
rbind(found = binary_search(x, 1234568), missing = binary_search(x, 7))


# How Do You Merge Two Sorted Vectors? ----------------------------------------

merge_two <- function(left, right) {
  out <- numeric(length(left) + length(right)); i <- j <- 1
  for (k in seq_along(out)) {
    take_left <- j > length(right) || (i <= length(left) && left[i] <= right[j])
    if (take_left) { out[k] <- left[i];  i <- i + 1 }
    else           { out[k] <- right[j]; j <- j + 1 }
  }
  out
}
merge_two(c(2, 5, 8, 9), c(1, 3, 4, 7))


# Merging, One Comparison at a Time -------------------------------------------

L <- c(2, 5, 8, 9); R <- c(1, 3, 4, 7)
draw_merge <- function(i, j, out, title, cmp) {
  par(mar = c(0.5, 0.5, 3, 0.5)); plot(NULL, xlim = c(0, 12.4), ylim = c(0, 6.2), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.8)
  tile <- function(x, y, lab, col, tc = "black") { rect(x - .45, y - .5, x + .45, y + .5, col = col, border = "white", lwd = 2); text(x, y, lab, cex = 2.2, font = 2, col = tc) }
  side <- function(v, p, y, name) {
    text(1.9, y, name, cex = 1.8, pos = 2)
    for (k in 1:4) tile(1.9 + k, y, v[k], if (k < p) "#E0E0E0" else if (k == p) "#FFCC00" else "#A7D5E8", if (k < p) "grey65" else "black")
    if (p <= 4) text(1.9 + p, y - .85, "front", cex = 1.4, col = "#e36414", font = 2)
  }
  side(L, i, 5.2, "left"); side(R, j, 3.1, "right"); text(1.9, .9, "output", cex = 1.8, pos = 2)
  rect(2.45 + 0:7, .4, 3.35 + 0:7, 1.4, border = "grey70", lwd = 2)
  for (k in seq_along(out)) tile(1.9 + k, .9, out[k], "#003366", "white")
  text(9.7, 5.2, "comparisons", cex = 1.8); text(9.7, 4.1, cmp, cex = 4, font = 2, col = "#e36414")
}
i <- j <- 1; out <- c(); cmp <- 0
draw_merge(i, j, out, "Two sorted vectors. Only the two front values matter.", cmp)
for (k in 1:8) {
  both <- i <= 4 && j <= 4; cmp <- cmp + both
  left_wins <- j > 4 || (i <= 4 && L[i] <= R[j])
  txt <- if (both) sprintf("Compared %g and %g: %g moved to the output.", L[i], R[j], min(L[i], R[j])) else sprintf("One vector is empty: copied %g, no comparison.", c(L[i], R[j])[2 - left_wins])
  if (left_wins) { out <- c(out, L[i]); i <- i + 1 } else { out <- c(out, R[j]); j <- j + 1 }
  draw_merge(i, j, out, txt, cmp)
}


# Merge Sort ------------------------------------------------------------------

merge_sort <- function(x) {
  n <- length(x)
  if (n <= 1) return(x)                               # base case: already sorted
  m     <- n %/% 2                                    # divide
  left  <- merge_sort(x[1:m])                         # conquer
  right <- merge_sort(x[(m + 1):n])
  merge_two(left, right)                              # combine
}
merge_sort(c(8, 3, 2, 9, 7, 1, 5, 4))

set.seed(6008)
all(replicate(300, { x <- sample(-20:20, sample(0:40, 1), replace = TRUE)   # with ties
                     all(merge_sort(x) == sort(x)) }))


# Level by Level --------------------------------------------------------------

set.seed(6025); v <- sample(16)
count_merge <- function(a, b) { i <- j <- 1; n <- 0; while (i <= length(a) && j <= length(b)) { n <- n + 1; if (a[i] <= b[j]) i <- i + 1 else j <- j + 1 }; n }
draw_bars <- function(v, size, active, total, title) {
  par(mar = c(1, 1, 3, 1)); plot(NULL, xlim = c(0.2, 20.5), ylim = c(-1.6, 17), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.7)
  col <- ifelse(seq_along(v) %in% active, "#FFCC00", "#A7D5E8"); if (size == 16) col[] <- "#003366"
  rect(1:16 - .42, 0, 1:16 + .42, v, col = col, border = NA); text(1:16, v + .6, v, cex = 1.3)
  st <- seq(1, 16, by = size); segments(st - .35, -.7, st + size - 1 + .35, -.7, lwd = 6, col = "#003366")
  text(18.6, 12, "comparisons", cex = 1.6); text(18.6, 9.6, total, cex = 3.6, font = 2, col = "#e36414")
}
total <- 0; draw_bars(v, 1, 0, 0, "Sixteen values: sixteen sorted blocks of length 1")
for (size in c(1, 2, 4, 8)) for (s in seq(1, 16, by = 2 * size)) {
  a <- v[s:(s + size - 1)]; b <- v[(s + size):(s + 2 * size - 1)]; k <- count_merge(a, b); total <- total + k
  v[s:(s + 2 * size - 1)] <- sort(c(a, b))
  done <- s + 2 * size > 16
  draw_bars(v, if (done) 2 * size else size, s:(s + 2 * size - 1), total,
            sprintf("Merged two blocks of %d: %d comparison%s.%s", size, k, if (k > 1) "s" else "", if (!done) "" else if (size == 8) " Everything is sorted." else sprintf(" Now every block of %d is sorted.", 2 * size)))
}


# What Is T(8)? ---------------------------------------------------------------

T_rec <- function(n) if (n == 1) 0 else 2 * T_rec(n / 2) + n
n <- 2^(0:10)
rbind(n = n, T = sapply(n, T_rec), n_log2_n = n * log2(n))[, c(2, 3, 4, 5, 8, 11)]


# The Recursion Tree ----------------------------------------------------------

par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(-1.6, 21.5), ylim = c(0.5, 5), axes = FALSE, xlab = "", ylab = "")
ys <- c(4, 3, 2, 1); cen <- lapply(0:3, function(l) (seq_len(2^l) - .5) * 16 / 2^l)
for (l in 1:3) segments(cen[[l + 1]], ys[l + 1] + .3, rep(cen[[l]], each = 2), ys[l] - .3, col = "grey60", lwd = 2)
for (l in 0:3) { w <- c(3.2, 2.2, 1.4, .8)[l + 1]; k <- 2^(3 - l)
  rect(cen[[l + 1]] - w / 2, ys[l + 1] - .3, cen[[l + 1]] + w / 2, ys[l + 1] + .3, col = c("#003366", "#003366", "#003366", "#A7D5E8")[l + 1], border = "white")
  text(cen[[l + 1]], ys[l + 1], k, col = if (l == 3) "black" else "white", cex = 2, font = 2)
  text(-1.5, ys[l + 1], paste("level", l), cex = 1.7, adj = 0)
  text(18.3, ys[l + 1], c("1 x 8 = 8", "2 x 4 = 8", "4 x 2 = 8", "8 x T(1) = 0")[l + 1], cex = 1.8, adj = 0.5) }
text(18.3, 4.75, "work per level", cex = 1.7, font = 2); text(8, 4.75, "size of each subproblem", cex = 1.7, font = 2)


# Three Shapes of Trees -------------------------------------------------------

par(mfrow = c(1, 3), mar = c(4.5, 6, 3.5, 1), las = 1)
for (a in c(1, 2, 4)) { w <- a^(0:6) * 64 / 2^(0:6)
  barplot(w, names.arg = 0:6, col = c("#A7D5E8", "#FFCC00", "#003366")[match(a, c(1, 2, 4))], border = "white", xlab = "level", ylab = "", cex.lab = 1.9, cex.axis = 1.6, cex.names = 1.6,
          main = c("a = 1: the root dominates", "a = 2: all levels are equal", "a = 4: the leaves dominate")[match(a, c(1, 2, 4))], cex.main = 1.9) }


# Checking the Activity With Code ---------------------------------------------

max_run <- function(x) {
  n <- length(x); m <- n %/% 2
  if (n == 1) return(x)
  crossing <- max(cumsum(x[m:1])) + max(cumsum(x[(m + 1):n]))    # left part + right part
  max(max_run(x[1:m]), max_run(x[(m + 1):n]), crossing)
}
max_run(c(3, -5, 4, -1, 2, 1, -6, 5))

max_run_brute <- function(x) {
  S <- c(0, cumsum(x)); D <- outer(S, S, "-")            # D[j+1, i] = x[i] + ... + x[j]
  max(D[lower.tri(D)])
}
set.seed(6008)
all(replicate(500, { x <- sample(-9:9, sample(1:12, 1), replace = TRUE)
                     max_run(x) == max_run_brute(x) }))


# Disagreements Are Inversions ------------------------------------------------

A <- c(1.2, 0.3, 2.2, 1.9, 0.8); B <- c(0.7, 0.1, 1.5, 3.0, 0.9)
(z <- B[order(A)])                                              # B's scores in A's order

inversions_brute <- function(z) sum(outer(z, z, ">") & upper.tri(diag(length(z))))
I <- inversions_brute(z)
c(I = I, formula = 1 - 4 * I / (5 * 4), cor = cor(A, B, method = "kendall"))


# Count While You Merge -------------------------------------------------------

sort_count <- function(x) {
  n <- length(x); if (n <= 1) return(list(x = x, inv = 0))
  m <- n %/% 2; L <- sort_count(x[1:m]); R <- sort_count(x[(m + 1):n])
  out <- numeric(n); inv <- L$inv + R$inv; i <- j <- 1
  for (k in 1:n) {
    if (j > n - m || (i <= m && L$x[i] <= R$x[j])) { out[k] <- L$x[i]; i <- i + 1 }
    else { out[k] <- R$x[j]; j <- j + 1; inv <- inv + (m - i + 1) }      # the jump
  }
  list(x = out, inv = inv)
}

z <- c(8, 3, 2, 9, 7, 1, 5, 4)
c(fast = sort_count(z)$inv, brute = inversions_brute(z))


# A Hundred Thousand Patients -------------------------------------------------

kendall_fast <- function(x, y) {
  n <- length(x)
  1 - 4 * sort_count(y[order(x)])$inv / (n * (n - 1))
}
set.seed(6008); x <- rnorm(3000); y <- x + rnorm(3000)
all.equal(kendall_fast(x, y), cor(x, y, method = "kendall"))

n <- 1e5; x <- rnorm(n); y <- x + rnorm(n)
fast <- system.time(tau <- kendall_fast(x, y))[["user.self"]]
c(tau = tau, seconds = fast, cor_predicted = sec[["n=4000"]] * (n / 4000)^2)


# Closest Pair: Which Two Points Almost Collide? ------------------------------

set.seed(6020); spread <- function(k, lo, gap) { P <- cbind(runif(1, lo, lo + .5), runif(1))          # k points, no two closer than gap
  while (nrow(P) < k) { p <- cbind(runif(1, lo, lo + .5), runif(1)); if (min(sqrt(colSums((t(P) - c(p))^2))) > gap) P <- rbind(P, p) }; P }
X <- rbind(spread(14, 0, .115), spread(14, .5, .115)); X <- X[order(X[, 1]), ]; m <- 14; mid <- (X[m, 1] + X[m + 1, 1]) / 2
near <- function(id) { D <- as.matrix(dist(X[id, ])); diag(D) <- Inf; w <- which(D == min(D), arr.ind = TRUE)[1, ]; c(id[w], min(D)) }
l <- near(1:m); r <- near((m + 1):28); d <- min(l[3], r[3]); ins <- abs(X[, 1] - mid) < d
par(mar = c(1, 1, 1, 1)); plot(X, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1.06), asp = 1)
rect(mid - d, -.03, mid + d, 1.03, col = "#FFCC0055", border = NA); abline(v = mid, lty = 2, lwd = 3, col = "grey40")
for (p in list(l, r)) segments(X[p[1], 1], X[p[1], 2], X[p[2], 1], X[p[2], 2], lwd = 5, col = "#e36414")
D <- as.matrix(dist(X))[1:m, (m + 1):28]; w <- which(D == min(D), arr.ind = TRUE)[1, ]; segments(X[w[1], 1], X[w[1], 2], X[m + w[2], 1], X[m + w[2], 2], lwd = 5, col = "#F26BAA")
points(X, pch = 21, cex = 2.6, bg = ifelse(ins, "#FFCC00", ifelse(seq_len(28) <= m, "#003366", "#A7D5E8")), lwd = 1.5)
arrows(mid, 1.05, mid + d, 1.05, code = 3, length = .1, lwd = 2, xpd = NA); text(mid + d / 2, 1.09, expression(delta), cex = 2, xpd = NA)


# Seven Neighbors Are Enough --------------------------------------------------

par(mar = c(1, 1, 1, 1)); plot(NULL, xlim = c(-1.35, 1.35), ylim = c(-.55, 1.6), asp = 1, axes = FALSE, xlab = "", ylab = "")
rect(-1, -.5, 1, 1.5, col = "#FFCC0033", border = NA); rect(rep(seq(-1, .5, .5), 2), rep(c(0, .5), each = 4), rep(seq(-.5, 1, .5), 2), rep(c(.5, 1), each = 4), col = "#A7D5E8", border = "white", lwd = 4)
segments(0, -.5, 0, 1.5, lty = 2, lwd = 3, col = "grey40")
pts <- rbind(c(-.35, 0), c(-.8, .32), c(.2, .4), c(.75, .15), c(-.25, .85), c(.6, .8)); points(pts, pch = 21, cex = 3, bg = c("#e36414", rep("#003366", 5)), lwd = 1.5)
text(-.35, -.14, "p", cex = 2.2, font = 2)
arrows(-1, -.3, 0, -.3, code = 3, length = .1, lwd = 2); text(-.75, -.42, expression(delta), cex = 2); arrows(1.12, 0, 1.12, 1, code = 3, length = .1, lwd = 2); text(1.25, .5, expression(delta), cex = 2)


# Closest Pair in Ten Lines ---------------------------------------------------

closest <- function(X) {                                # rows sorted by x
  n <- nrow(X); m <- n %/% 2
  if (n <= 3) return(min(dist(X)))
  d <- min(closest(X[1:m, ]), closest(X[(m + 1):n, ]))
  S <- X[abs(X[, 1] - X[m, 1]) < d, , drop = FALSE]     # the strip
  S <- S[order(S[, 2]), , drop = FALSE]                 # sorted by y
  for (k in seq_len(min(7, max(nrow(S) - 1, 0))))       # k-th next neighbor
    d <- min(d, sqrt(rowSums(diff(S, lag = k)^2)))
  d
}

set.seed(6008); by_x <- function(X) X[order(X[, 1]), ]
all(replicate(100, { X <- matrix(runif(100), ncol = 2)
                     all.equal(closest(by_x(X)), min(dist(X))) }))

X <- matrix(runif(1e5), ncol = 2); sec_cp <- system.time(closest(by_x(X)))[["user.self"]]


# When Divide and Conquer Does Not Help ---------------------------------------

calls <- function(n) if (n < 2) 1 else 1 + calls(n - 1) + calls(n - 2)
n <- c(10, 20, 25)
rbind(n = n, function_calls = sapply(n, calls), different_problems = n + 1)


# Recursion Meets Reality in R ------------------------------------------------

depth <- function(n) if (n == 0) 0 else 1 + depth(n - 1)
tryCatch(depth(1e4), error = conditionMessage)
ceiling(log2(1e6))                       # depth of merge sort for a million values

set.seed(6008); x <- runif(5e4)
ours <- system.time(merge_sort(x))[["user.self"]]
base <- system.time(for (i in 1:50) sort(x))[["user.self"]] / 50
data.frame(ours, base, times_slower = round(ours / base))     # CPU seconds


# Into the Package: SciComp 0.0.8 ---------------------------------------------

# (not run on the slide)
# test_that("count_inversions gives Kendall's tau", {
#   set.seed(6008)
#   x <- rnorm(60); y <- x + rnorm(60)
#   tau <- 1 - 4 * count_inversions(y[order(x)]) / (60 * 59)
#   expect_equal(tau, cor(x, y, method = "kendall"))
# })

