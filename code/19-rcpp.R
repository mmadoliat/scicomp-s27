# MSSC 6000 Scientific Computing: Compiled Code With Rcpp
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/19-rcpp.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
library(Rcpp)
library(bench)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# How Large a Battery? --------------------------------------------------------

battery_r <- function(net, capacity) {
  b <- 0; missing <- 0
  for (e in net) {
    b <- b + e
    if (b > capacity) b <- capacity                      # full: the rest is lost
    if (b < 0) { missing <- missing - b; b <- 0 }        # empty: buy from the grid
  }
  missing
}


# The First C++ Function ------------------------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
double battery_cpp(NumericVector net, double capacity) {
  double b = 0, missing = 0;
  for (int t = 0; t < net.size(); ++t) {
    b += net[t];                                  // b += e means b = b + e
    if (b > capacity) b = capacity;
    if (b < 0) { missing -= b; b = 0; }
  }
  return missing;
}
)---")


# Same Answer, Different Time -------------------------------------------------

set.seed(6019)
hour <- (1:(365 * 1440)) / 60
sun  <- pmax(sin(2 * pi * (hour / 24 - 0.25)), 0) * rep(rbeta(365, 2, 2), each = 1440)
net  <- (6 * sun - 0.9) / 60                 # kWh per minute: panels minus use

all.equal(battery_r(net, 10),
          battery_cpp(net, 10))
bm <- mark(battery_r(net, 10),
           battery_cpp(net, 10))
bm[, c("expression", "median")]

size <- seq(0, 40, by = 2)
need <- sapply(size, battery_cpp, net = net)
par(mar = c(5, 5.5, 2.5, 1))
plot(size, need, type = "b", pch = 19, lwd = 5, cex = 1.6, col = "#003366", ylim = c(0, max(need)), xlab = "battery size (kWh)",
     ylab = "bought from the grid (kWh per year)", main = "The question we wanted to answer", cex.lab = 1.6, cex.axis = 1.5, cex.main = 1.6)
grid()


# Types at the Border ---------------------------------------------------------

cppFunction("double middle(int a, int b) {
  return (a + b) / 2;
}")
middle(1, 2)            # integer division
middle(2.9, 4)          # 2.9 becomes 2
middle(NA, 1)           # NA becomes a number


# Your Function Can Change My Data --------------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericVector double_fast(NumericVector v) {
  for (int i = 0; i < v.size(); ++i) v[i] = 2 * v[i];
  return v;
}
)---")

x <- c(1, 2, 3); y <- x
z <- double_fast(x)
rbind(x, y, z)                                   # x AND y have changed


# Copy or Share? Step by Step -------------------------------------------------

draw_block <- function(y, val, changed) {
  rect(6 + 0:2, y - 0.4, 7 + 0:2, y + 0.4, col = ifelse(changed, "#FFCC00", "#A7D5E8"), border = "#003366", lwd = 3)
  text(6.5 + 0:2, y, val, cex = 2, font = 2)
}
draw_panel <- function(head, v_to = NA, A = 1:3, B = NULL, Blab = "copy", vname = "v") {
  plot(NULL, xlim = c(0, 9.6), ylim = c(0, 5.6), axes = FALSE, xlab = "", ylab = ""); title(head, cex.main = 1.7, line = 0.2)
  name_box <- function(y, lab, to, col = "white") {
    rect(1.2, y - 0.33, 2.6, y + 0.33, border = "#003366", col = col, lwd = 3); text(1.9, y, lab, cex = 1.9, font = 2)
    if (!is.na(to)) arrows(2.7, y, 5.9, to, lwd = 4, length = 0.14, col = "#e36414") }
  text(0.1, 5.15, "caller", pos = 4, cex = 1.5, col = "grey40"); text(0.1, 2.25, "function", pos = 4, cex = 1.5, col = "grey40")
  abline(h = 2.65, lty = 3, col = "grey60")
  name_box(4.5, "x", 4); name_box(3.4, "y", 4); if (!is.na(v_to)) name_box(1.3, vname, v_to, "#fff9e5")
  draw_block(4, A, A != 1:3)
  if (!is.null(B)) { draw_block(1.3, B, B != 1:3); text(7.5, 0.6, Blab, cex = 1.5, col = "grey30") }
}
frame <- function(main, left, right) {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2.5, 0.5), oma = c(0, 0, 2.5, 0))
  do.call(draw_panel, left); do.call(draw_panel, right); mtext(main, outer = TRUE, cex = 1.75, font = 2, line = 0.6)
}
R <- "R function"; C <- "C++ function"
frame("Before the call: x and y are two names for one block of memory", list(R), list(C))
frame("The call: the argument v points to the same block. Nothing is copied yet", list(R, 4), list(C, 4))
frame("Before the first write: R sees that the block is shared and copies it. C++ does not look", list(R, 1.3, B = 1:3), list(C, 4))
for (i in 1:3) { new <- 1:3; new[1:i] <- 2 * new[1:i]
  frame(sprintf("Write element %d (in C++: v[%d]). R changes the copy, C++ changes the caller's data", i, i - 1),
        list(R, 1.3, B = new), list(C, 4, A = new)) }
frame("After the call: in R, x and y are untouched. In C++, both have changed", list(R, NA, B = new, Blab = "returned as z"), list(C, NA, A = new))
frame("The repair: w = clone(v) makes the copy explicitly, and we write only to w", list(R, 1.3, B = new), list("C++ with clone()", 1.3, B = new, vname = "w"))


# The Repair: Write Only to Your Own Memory -----------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericVector double_safe(NumericVector v) {
  NumericVector w = clone(v);                     // a real copy
  for (int i = 0; i < w.size(); ++i) w[i] = 2 * w[i];
  return w;
}
)---")

x <- c(1, 2, 3); y <- x
z <- double_safe(x)
rbind(x, y, z)


# Distances in C++ ------------------------------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericMatrix dist_cpp(NumericMatrix X) {
  int n = X.nrow(), p = X.ncol();
  NumericMatrix D(n, n);
  for (int j = 0; j < n; ++j)
    for (int i = j + 1; i < n; ++i) {
      double s = 0, d;
      for (int k = 0; k < p; ++k) {
        d = X(i, k) - X(j, k); s += d * d;
      }
      D(i, j) = D(j, i) = std::sqrt(s);
    }
  return D;
}
)---")

dist_vectorized <- function(X) { X <- sweep(X, 2, colMeans(X)); s <- rowSums(X^2)
  D2 <- outer(s, s, "+") - 2 * tcrossprod(X); D2[D2 < 0] <- 0; diag(D2) <- 0; sqrt(D2) }
ps <- c(5, 20, 100, 400)
ms <- sapply(ps, function(p) { Z <- matrix(rnorm(800 * p), 800)
  stopifnot(isTRUE(all.equal(dist_cpp(Z), dist_vectorized(Z))))
  # the minimum of 15 runs: the least disturbed by other programs
  best <- function(f) 1000 * min(replicate(15, system.time(f(Z))[["elapsed"]]))
  c(best(dist_cpp), best(dist_vectorized)) })

data.frame(p = ps, cpp_ms = round(ms[1, ]), algebra_ms = round(ms[2, ]))


# A Table That Is Hard to Vectorize -------------------------------------------

edit_r <- function(a, b) {
  a <- utf8ToInt(a); b <- utf8ToInt(b); m <- length(a); n <- length(b)
  D <- matrix(0, m + 1, n + 1); D[, 1] <- 0:m; D[1, ] <- 0:n
  for (i in seq_len(m)) for (j in seq_len(n))
    D[i + 1, j + 1] <- min(D[i, j + 1] + 1, D[i + 1, j] + 1, D[i, j] + (a[i] != b[j]))
  D[m + 1, n + 1]
}
dna <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
set.seed(6019); s1 <- dna(600); s2 <- dna(600)
system.time(edit_r(s1, s2))[["elapsed"]]


# The Same Table With One Row of Memory ---------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
int edit_core(IntegerVector a, IntegerVector b) {
  int m = a.size(), n = b.size();
  std::vector<int> row(n + 1);                  // the current row of the table
  for (int j = 0; j <= n; ++j) row[j] = j;
  for (int i = 1; i <= m; ++i) {
    int diag = row[0]; row[0] = i;              // diag is D(i-1, j-1)
    for (int j = 1; j <= n; ++j) {
      int up = row[j];                          // D(i-1, j), before we overwrite it
      row[j] = std::min(std::min(up, row[j - 1]) + 1, diag + (a[i - 1] != b[j - 1]));
      diag = up;
  } }
  return row[n];
}
)---")


# Test First ------------------------------------------------------------------

edit_distance_cpp <- function(a, b) edit_core(utf8ToInt(a), utf8ToInt(b))
set.seed(6019)
same <- replicate(300, {
  a <- dna(sample(0:12, 1)); b <- dna(sample(0:12, 1))        # length 0 is included
  d <- edit_distance_cpp(a, b)
  d == edit_r(a, b) && d == adist(a, b)[1, 1]
})
c(agree = sum(same), out_of = length(same))


# Then Time -------------------------------------------------------------------

bm <- mark(edit_r(s1, s2), edit_distance_cpp(s1, s2), adist(s1, s2)[1, 1])
bm[, c("expression", "median", "mem_alloc")]


# Checking the Activity With Code ---------------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericVector trail_mean(NumericVector x, int k) {
  int n = x.size();
  double sum = 0;
  NumericVector out(n, NA_REAL);
  for (int i = 0; i < n; ++i) {
    sum += x[i];
    if (i >= k) sum -= x[i - k];
    if (i >= k - 1) out[i] = sum / k;
  }
  return out;
}
)---")

x <- c(2, 4, 9, 3)
trail_mean(x, 2)
x                     # unchanged?

set.seed(6019)
all(replicate(200, {
  x <- rnorm(sample(5:30, 1)); before <- x + 0; k <- sample(1:5, 1)
  ref <- as.numeric(stats::filter(x, rep(1 / k, k), sides = 1))
  isTRUE(all.equal(trail_mean(x, k), ref)) && identical(x, before)
}))


# A Compiled Bad Algorithm ----------------------------------------------------

Rcpp::sourceCpp(code = r"---(
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
double inversions_cpp(NumericVector x) {
  double count = 0; int n = x.size();
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) count += x[i] > x[j];
  return count;
}
)---")

set.seed(6019); n <- c(8000, 16000, 32000)
best_time <- function(x) min(replicate(3, system.time(inversions_cpp(x))[[3]]))
seconds <- sapply(n, function(m) best_time(rnorm(m)))
data.frame(n, pairs = n * (n - 1) / 2, seconds)


# The Better Algorithm in Plain R ---------------------------------------------

inversions_r <- function(x) {
  n <- length(x)
  if (n <= 64)                                                # small: all pairs
    return(list(k = sum(outer(x, x, ">")[upper.tri(diag(n))]), x = sort(x)))
  L <- inversions_r(x[1:(n %/% 2)]); R <- inversions_r(x[(n %/% 2 + 1):n])
  cross <- sum(length(L$x) - findInterval(R$x, L$x))
  list(k = L$k + R$k + cross, x = sort(c(L$x, R$x)))
}
x <- rnorm(3000)
c(cpp = inversions_cpp(x), r = inversions_r(x)$k)


# The Crossover ---------------------------------------------------------------

n <- 2^(9:16); set.seed(6019)
best <- function(f, x) { reps <- if (length(x) < 5000) 9 else 2; as.numeric(mark(f(x), iterations = reps, filter_gc = FALSE, memory = FALSE)$min) }
tt <- sapply(n, function(m) { x <- rnorm(m); c(cpp = best(inversions_cpp, x), r = best(inversions_r, x)) })
par(mar = c(4.8, 7, 0.8, 1))
matplot(n, t(tt), log = "xy", type = "b", pch = 19, lty = 1, lwd = 6, cex = 1.8, col = c("#e36414", "#003366"), xaxt = "n", yaxt = "n",
        xlab = "length of x", ylab = "", cex.lab = 1.7)
axis(1, at = n, labels = format(n, big.mark = ",", trim = TRUE), cex.axis = 1.4)
axis(2, at = 10^(-4:1), labels = c("0.1 ms", "1 ms", "10 ms", "0.1 s", "1 s", "10 s"), las = 1, cex.axis = 1.4)
cross <- n[which(tt["r", ] < tt["cpp", ])[1]]; abline(v = cross, lty = 2, lwd = 3, col = "grey50")
legend("topleft", c("C++, all pairs: O(n^2)", "R, divide and conquer: O(n log n)"), col = c("#e36414", "#003366"), lwd = 6, pch = 19, cex = 1.6, bty = "n")


# Compiled Code in a Package --------------------------------------------------

# (not run on the slide)
# usethis::use_rcpp()               # creates src/ and edits DESCRIPTION, once
# Rcpp::compileAttributes()         # after every change of an exported C++ signature
# devtools::load_all()              # compiles and loads (also runs compileAttributes)


# Into the Package: SciComp 0.0.19 --------------------------------------------

# (not run on the slide)
# test_that("edit_distance_cpp agrees with utils::adist", {
#   set.seed(19)
#   word <- function() paste(sample(letters[1:4], sample(0:10, 1), TRUE), collapse = "")
#   for (i in 1:200) {
#     a <- word(); b <- word()
#     expect_equal(edit_distance_cpp(a, b), adist(a, b)[1, 1])
#   }
# })

