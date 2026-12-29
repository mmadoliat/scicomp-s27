# MSSC 6000 Scientific Computing: Floating-Point Computation
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/15-floating-point.html
# Run it from top to bottom in a fresh session.

library(knitr)
library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# A Standard Deviation of NaN -------------------------------------------------

set.seed(6009)
clock <- 1.8e9 + cumsum(rexp(12, 5))
par(mar = c(4.2, 1, 0.5, 1))
plot(clock - 1.8e9, rep(1, 12), pch = "|", cex = 3, col = "#003366", yaxt = "n", ylab = "", bty = "n",
     xlab = "seconds after 1,800,000,000", xlim = c(0, max(clock - 1.8e9) * 1.05), cex.lab = 1.5, cex.axis = 1.4)
abline(h = 1, col = "grey70")

textbook_var <- function(x) { n <- length(x); (sum(x^2) - n * mean(x)^2) / (n - 1) }
v <- textbook_var(clock)
c(variance = v, sd = sqrt(v), R_says = var(clock))


# Fractions in Binary ---------------------------------------------------------

frac_bits <- function(x, k) {
  bits <- integer(k)
  for (i in 1:k) { x <- 2 * x; bits[i] <- floor(x); x <- x - bits[i] }
  paste(bits, collapse = "")
}
c(frac_bits(0.625, 24), frac_bits(0.1, 24))


# Sign, Exponent, Fraction ----------------------------------------------------

float_bits <- function(x) {
  b <- paste(as.integer(rev(numToBits(x))), collapse = "")
  c(sign = substr(b, 1, 1), exponent = substr(b, 2, 12), fraction = substr(b, 13, 64))
}

draw_bits <- function(x, y, lab) {
  b <- as.integer(strsplit(paste(float_bits(x), collapse = ""), "")[[1]])
  col <- c("#e36414", rep("#FFCC00", 11), rep("#A7D5E8", 52))
  rect(0:63, y - .38, 1:64, y + .38, col = col, border = "white", lwd = 2)
  text(0:63 + .5, y, b, cex = 1.35, font = 2)
  text(-0.5, y, lab, pos = 2, cex = 1.6, xpd = NA)
}
par(mar = c(0, 5, 1.5, 0))
plot(NULL, xlim = c(0, 64), ylim = c(0.5, 2.6), axes = FALSE, xlab = "", ylab = "")
draw_bits(-6.25, 2, "-6.25"); draw_bits(0.1, 1, "0.1")
text(c(-0.5, 6.8, 38), 2.62, c("sign", "exponent E (11 bits)", "fraction (52 bits)"), cex = 1.4, font = 2, xpd = NA)


# A Toy Computer With Three Significant Bits ----------------------------------

toy <- c(outer(c(1, 1.25, 1.5, 1.75), 2^(-1:3)), 16)
toy_axis <- function(ylim = c(0.7, 1.5), main = "") {
  par(mar = c(3.5, 1, 2.5, 1))
  plot(NULL, xlim = c(0, 16), ylim = ylim, axes = FALSE, xlab = "", ylab = "", main = main, cex.main = 1.6)
  abline(h = 1, col = "grey60", lwd = 2)
  segments(toy, 0.92, toy, 1.08, lwd = 3, col = "#003366")
  axis(1, at = c(0, 2^(0:4)), cex.axis = 1.6, lwd = 0)
  axis(1, at = 0.5, labels = "0.5", cex.axis = 1.6, lwd = 0)
}
toy_axis()
pw <- 2^(-1:3)
text(pw * 1.5, 1.35, sprintf("gap %s", pw / 4), cex = ifelse(pw < 1, 0.0001, 1.4), col = "#e36414", font = 2)
arrows(pw[-1], 1.22, 2 * pw[-1], 1.22, code = 3, length = 0.08, col = "#e36414", lwd = 2)


# Adding on the Toy Computer, Step by Step ------------------------------------

round_toy <- function(x, p = 3) { gap <- 2^(floor(log2(x)) - p + 1); round(x / gap) * gap }
s <- 0
for (k in 0:15) {
  exact_step <- s + 0.625
  new <- round_toy(exact_step)
  what <- if (k == 0) "Add 0.625 again and again. Orange: exact total. Blue: the toy computer." else
    sprintf("Step %d: %g + 0.625 = %g%s", k, s, exact_step,
            if (new == exact_step) ", representable, no error" else
              if (new == s) sprintf(", rounded back to %g. Stuck!", new) else sprintf(", rounded to %g", new))
  toy_axis(ylim = c(0.55, 1.6), main = what)
  if (k > 0) {
    arrows(s, 1.12, exact_step, 1.3, length = 0.12, lwd = 3, col = "grey50")
    if (new != exact_step) arrows(exact_step + 0.04, 1.3, if (new == s) new + 0.28 else new, 1.12, length = 0.12, lwd = 3, lty = 2, col = "#e36414")
    s <- new
  }
  if (s > 0) points(s, 1, pch = 19, cex = 4, col = "#003366")
  points(k * 0.625, 0.72, pch = 18, cex = 4, col = "#e36414")
  text(16, c(1.5, 0.66), c(sprintf("computed %g", s), sprintf("exact %g", k * 0.625)), pos = 2, cex = 1.6,
       col = c("#003366", "#e36414"), font = 2)
}


# Spacing and Machine Epsilon -------------------------------------------------

gap <- function(x) {
  2^(floor(log2(abs(x))) - 52)
}
x <- c(1, 1000, 1e6, 1.8e9, 1e16)
data.frame(x, gap = gap(x))
c(1e16 + 1 == 1e16,
  gap(1) == .Machine$double.eps)
gap(sum(clock^2))


# Integers Have Limits Too ----------------------------------------------------

.Machine$integer.max                          # R integers use 32 bits
.Machine$integer.max + 1L                     # overflow: NA, with a warning
2^53 + 1 == 2^53                              # doubles count exactly only up to 2^53
sprintf("%.0f", 12345678901234567)            # a 17-digit ID, read as a number


# Two Real Incidents ----------------------------------------------------------

tenth <- floor(0.1 * 2^23) / 2^23
err   <- 0.1 - tenth
ticks <- 100 * 3600 * 10    # 100 hours
c(per_tick = err, drift = err * ticks)


# Comparing Computed Numbers --------------------------------------------------

sprintf("%.17f", 0.1 + 0.2)
0.1 + 0.2 == 0.3
isTRUE(all.equal(0.1 + 0.2, 0.3))

is_close <- function(a, b, rtol = 1e-8,
                     atol = 1e-12) {
  size <- pmax(abs(a), abs(b))
  abs(a - b) <= pmax(atol, rtol * size)
}
is_close(1e10, 1e10 + 1)
is_close(1e-10, 2e-10)
is_close(0, 1e-15)


# Underflow: Probabilities That Vanish ----------------------------------------

loglik <- c(-1210, -1212, -1215)
exp(loglik) / sum(exp(loglik))
c(exp(-745), exp(-746), exp(709), exp(710))


# The Log-Sum-Exp Trick -------------------------------------------------------

log_sum_exp <- function(l) { m <- max(l); m + log(sum(exp(l - m))) }
round(exp(loglik - log_sum_exp(loglik)), 4)


# Digits That Disappear -------------------------------------------------------

a <- 1.2345681; b <- 1.2341174
a6 <- signif(a, 6); b6 <- signif(b, 6)
data.frame(exact = c(a, a - b), stored = c(a6, a6 - b6), row.names = c("a", "a - b"),
           rel_error = c(abs(a6 / a - 1), abs((a6 - b6) / (a - b) - 1)))


# A Positive Number That Becomes Zero -----------------------------------------

f1 <- function(x) sqrt(x + 1) - sqrt(x)
f2 <- function(x) {
  1 / (sqrt(x + 1) + sqrt(x))
}
c(f1(1e16), f2(1e16))

xx <- 10^seq(0, 17, by = 0.05)
re <- abs(f1(xx) / f2(xx) - 1)
par(mar = c(5, 5, 3, 1))
plot(xx, pmax(re, 1e-17), log = "xy", pch = 19, cex = 0.8, col = "#e36414", xlab = "x", yaxt = "n",
     ylab = "relative error of the subtraction", main = "One digit is lost for each factor of 10 in x",
     cex.lab = 1.6, cex.axis = 1.5, cex.main = 1.5)
axis(2, at = 10^c(-16, -12, -8, -4, 0), labels = expression(10^-16, 10^-12, 10^-8, 10^-4, 1), cex.axis = 1.4)
lines(xx, pmin(2^-53 * 4 * xx, 1), col = "#003366", lwd = 3, lty = 2)
legend("bottomright", c("measured", "amplification x u"), col = c("#e36414", "#003366"), pch = c(19, NA),
       lty = c(NA, 2), lwd = 3, cex = 1.5, bty = "n")


# Rewrite Before You Compute --------------------------------------------------

x <- 1e-8; y <- 1e-12
tab <- data.frame(
  Goal    = c("$1-\\cos x$", "$\\log(1+x)$", "$e^x-1$", "$\\mathrm{P}(Z>z)$", "$x^2-y^2$"),
  At      = c("$x=10^{-8}$", "$x=10^{-12}$", "$x=10^{-12}$", "$z=9$", "$x=10^8+1,\\; y=10^8$"),
  Direct  = c("`1 - cos(x)`", "`log(1 + x)`", "`exp(x) - 1`", "`1 - pnorm(z)`", "`x^2 - y^2`"),
  r1      = c(format(1 - cos(x), digits = 7), format(log(1 + y), digits = 7), format(exp(y) - 1, digits = 7),
              format(1 - pnorm(9), digits = 4), format((1e8 + 1)^2 - 1e8^2, scientific = FALSE)),
  Better  = c("`2 * sin(x / 2)^2`", "`log1p(x)`", "`expm1(x)`", "`pnorm(-z)`", "`(x - y) * (x + y)`"),
  r2      = c(format(2 * sin(x / 2)^2, digits = 7), format(log1p(y), digits = 7), format(expm1(y), digits = 7),
              format(pnorm(9, lower.tail = FALSE), digits = 4), format((1e8 + 1 - 1e8) * (2e8 + 1), digits = 10)))
names(tab) <- c("Goal", "At", "Direct", "Result", "Better", "Result")
kable(tab, align = "llllll")


# Checking the Activity With Code ---------------------------------------------

r3 <- function(x) signif(x, 3)          # our computer: round after each operation
add_all <- function(v) Reduce(function(a, b) r3(a + b), v)
x <- c(10.1, 10.2, 10.3); n <- 3
m <- r3(add_all(x) / n)
A <- r3(r3(add_all(r3(x^2)) - r3(n * r3(m^2))) / (n - 1))
B <- r3(add_all(r3(r3(x - m)^2)) / (n - 1))
c(A = A, B = B, exact = var(x))

x <- 56; exact <- 1 / x - 1 / (x + 1)
v <- c(direct = r3(r3(1 / x) - r3(1 / (x + 1))), better = r3(1 / r3(x * (x + 1))))
rbind(value = v, rel_error = abs(v / exact - 1))


# The Order of Additions Matters ----------------------------------------------

c((1e16 + 1) - 1e16, (1e16 - 1e16) + 1)     # addition is not associative
sum_loop <- function(x) { s <- 0; for (v in x) s <- s + v; s }
x <- 1 / (1:1e6)^2
c(large_first = sum_loop(x), small_first = sum_loop(rev(x))) - sum(x)


# Kahan's Idea: Keep the Change -----------------------------------------------

sum_kahan <- function(x) {
  s <- 0; lost <- 0
  for (v in x) {
    y    <- v + lost          # the new term plus the change from last time
    t    <- s + y             # large + small: the low digits of y are rounded away
    lost <- y - (t - s)       # t - s is what was really added
    s    <- t
  }
  s
}


# Kahan Summation, Step by Step -----------------------------------------------

draw_kahan <- function(tab, naive, exact, s, exact_t = NA, title = "") {
  par(mar = c(3.5, 1, 3, 1))
  plot(NULL, xlim = c(99, 103), ylim = c(0, 3.6), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.6)
  axis(1, at = 100:103, cex.axis = 1.7, lwd = 3, col = "#003366", line = 0)
  abline(v = 100:103, col = "grey85", lwd = 2)
  y <- c(2.9, 2.0, 1.1); col <- c("#e36414", "#8a8a8a", "#003366"); val <- c(exact, naive, s)
  segments(99.95, y, 103, y, col = "grey85"); points(val, y, pch = c(18, 19, 19), cex = c(5, 4.5, 4.5), col = col)
  text(99.85, y, c(sprintf("exact %.1f", exact), sprintf("ordinary %g", naive), sprintf("Kahan %g", s)),
       pos = 2, cex = 1.7, font = 2, col = col)
  if (!is.na(exact_t)) { arrows(exact_t, 1.55, s, 1.25, lwd = 3, length = 0.12, col = "#003366")
                         text(exact_t, 1.68, sprintf("%.1f", exact_t), cex = 1.5, col = "#003366") }
  text(101.5, 0.35, tab, cex = 1.75, family = "mono")
}
r3 <- function(x) signif(x, 3)
s <- 100; lost <- 0; naive <- 100; exact <- 100
draw_kahan("s = 100    lost = 0", naive, exact, s, title = "Three-digit decimal computer: start at 100 and add 0.4 five times")
for (k in 1:5) {
  y <- r3(0.4 + lost); full <- s + y; tt <- r3(full); exact <- exact + 0.4; naive <- r3(naive + 0.4)
  draw_kahan(sprintf("y = v + lost = 0.4 + (%g) = %g", lost, y), naive, exact, s,
             title = sprintf("Term %d: add the change from last time to the new term", k))
  new_lost <- r3(y - r3(tt - s))
  draw_kahan(sprintf("s + y = %.1f -> %g      lost = %g - (%g) = %g", full, tt, y, tt - s, new_lost), naive, exact, tt,
             exact_t = full, title = if (abs(full - tt) < 1e-9) sprintf("Term %d: %g fits, so nothing is lost", k, tt) else
               sprintf("Term %d: %.1f is rounded to %g, and we remember the difference", k, full, tt))
  s <- tt; lost <- new_lost
}


# Ten Million Additions -------------------------------------------------------

n <- 10^(3:7)
err <- sapply(n, function(m) {
  x <- rep(0.1, m)
  c(loop = sum_loop(x), kahan = sum_kahan(x), sum = sum(x)) - m * 0.1
})
colnames(err) <- format(n, scientific = TRUE)
signif(err, 2)


# Welford: The Variance in One Pass -------------------------------------------

var_welford <- function(x) {
  m <- 0; S <- 0; k <- 0
  for (v in x) {
    k <- k + 1; d <- v - m     # deviation from the old mean
    m <- m + d / k; S <- S + d * (v - m)
  }
  S / (k - 1)
}
c(textbook = textbook_var(clock), welford = var_welford(clock), R = var(clock))


# Which Variance Can You Trust? -----------------------------------------------

z <- as.numeric(1:1000 %% 7); vz <- var(z)
two_pass <- function(x) sum((x - mean(x))^2) / (length(x) - 1)
offs <- 10^seq(0, 12, by = 0.25)
E <- sapply(offs, function(o) { x <- z + round(o)
  abs(c(textbook_var(x), var_welford(x), two_pass(x)) / vz - 1) })
E <- pmax(E, 1e-16); E <- pmin(E, 1e4)
par(mar = c(5, 7, 1, 1))
matplot(offs, t(E), log = "xy", type = "b", pch = 19, lty = 1, lwd = 3, col = c("#e36414", "#003366", "#F26BAA"),
        xlab = "offset added to every observation", ylab = "", xaxt = "n", yaxt = "n", cex.lab = 1.6)
axis(1, at = 10^seq(0, 12, 3), labels = expression(1, 10^3, 10^6, 10^9, 10^12), cex.axis = 1.5)
axis(2, at = 10^c(-16, -12, -8, -4, 0, 4), labels = expression(10^-16, 10^-12, 10^-8, 10^-4, 1, 10^4), las = 1, cex.axis = 1.4)
abline(h = 1, lty = 2, col = "grey50"); mtext("relative error", side = 2, line = 4.8, cex = 1.6)
legend("topleft", c("textbook formula", "Welford", "two passes"), col = c("#e36414", "#003366", "#F26BAA"),
       lwd = 4, pch = 19, cex = 1.6, bty = "n")


# Into the Package: SciComp 0.0.15 --------------------------------------------

# (not run on the slide)
# test_that("the variance does not change when the data are shifted", {
#   z <- as.numeric(1:1000 %% 7)                    # whole numbers: the shift is exact
#   for (offset in c(0, 1e3, 1e6, 1e9)) {
#     expect_equal(var_welford(z + offset), var(z), tolerance = 1e-7)
#   }
# })

