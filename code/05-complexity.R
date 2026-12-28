# MSSC 6000 Scientific Computing: Complexity and Scaling
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/05-complexity.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Is Anybody in the Registry Twice? -------------------------------------------

has_dup_pairs <- function(x) {
  n <- length(x)
  for (i in seq_len(n - 1))
    for (j in (i + 1):n)
      if (x[i] == x[j]) return(TRUE)      # found a duplicate: stop
  FALSE
}

set.seed(6000)
id <- sample(2000)                        # 2,000 different IDs, no duplicate
system.time(answer <- has_dup_pairs(id))[["elapsed"]]          # seconds


# Counting a Nested Loop ------------------------------------------------------

pairs   <- function(n) n * (n - 1) / 2
seconds <- system.time(has_dup_pairs(id))[["elapsed"]]
(more   <- pairs(2e6) / pairs(2e3))       # how many times more work?
seconds * more / 3600                     # predicted hours


# Every Cell Is One Comparison ------------------------------------------------

draw_count <- function(n, i, title) {
  layout(matrix(1:2, 1), widths = c(1, 1)); cx <- if (n > 12) 1.0 else 1.4
  done <- if (i == 0) 0 else sum(n - seq_len(min(i, n)))
  par(mar = c(1, 2, 5.5, 1))
  plot(NULL, xlim = c(0.4, n + 0.6), ylim = c(n + 0.6, 0.4), axes = FALSE, xlab = "", ylab = "", asp = 1)
  mtext(sprintf("nested loop: %d comparisons", done), cex = 1.7, line = 0.3, font = 2, col = "#003366")
  mtext(title, cex = 1.6, line = 3.3, font = 2, adj = 0, at = 0)
  for (r in 1:n) for (k in 1:n) {
    col <- if (k <= r) "grey95" else if (r < i) "#A7D5E8" else if (r == i) "#FFCC00" else "white"
    rect(k - .5, r - .5, k + .5, r + .5, col = col, border = "grey75")
  }
  text(1:n, 1:n, 1:n, cex = cx, col = "grey40")
  plot(NULL, xlim = c(0.4, n + 0.6), ylim = c(n + 0.6, 0.4), axes = FALSE, xlab = "", ylab = "", asp = 1)
  mtext(sprintf("single pass: %d look-ups", min(i, n)), cex = 1.7, line = 0.3, font = 2, col = "#003366")
  m <- (n + 1) / 2
  rect(1:n - .5, m - .5, 1:n + .5, m + .5, border = "grey75",
       col = ifelse(1:n < i, "#A7D5E8", ifelse(1:n == i, "#FFCC00", "white")))
  text(1:n, m, 1:n, cex = cx)
}
n <- 10
draw_count(n, 0, "Ten records. Nothing compared yet.")
for (i in 1:n) draw_count(n, i, if (i < n) sprintf("Record %d: compare with the %d record%s after it, or look it up once.", i, n - i, if (n - i == 1) "" else "s") else
  "Record 10: nothing left to compare.")
draw_count(20, 21, sprintf("Twice as many records: %.1f times the comparisons, 2 times the look-ups.", pairs(20) / pairs(10)))


# A Witness You Can See -------------------------------------------------------

Tn <- function(n) 3 * n^2 + 20 * n + 50
min(which(Tn(1:100) <= 4 * (1:100)^2))            # first n where the bound holds

par(mar = c(4.2, 5.5, 0.2, 1))
curve(Tn, 0, 45, lwd = 4, col = "#003366", xlab = "n", ylab = "operations", cex.lab = 1.6, cex.axis = 1.4, bty = "n", ylim = c(0, 8200))
curve(4 * x^2, add = TRUE, lwd = 4, col = "#e36414"); curve(3 * x^2, add = TRUE, lwd = 4, col = "#A7D5E8")
abline(v = 23, lty = 2, lwd = 2, col = "grey40"); text(23, 7600, expression(n[0] == 23), cex = 1.7, pos = 2)
legend("bottomright", c(expression(4 * n^2), expression(T(n)), expression(3 * n^2)), col = c("#e36414", "#003366", "#A7D5E8"), lwd = 4, bty = "n", cex = 1.6)


# How Fast Do the Common Rates Grow? ------------------------------------------

human <- function(s) {
  if (s < 1e-6) return("&lt; 1 &micro;s"); if (s < 1e-3) return(sprintf("%.0f &micro;s", s * 1e6))
  if (s < 0.95) return(sprintf("%.0f ms", s * 1e3)); if (s < 120) return(sprintf("%.0f s", s))
  if (s < 7200) return(sprintf("%.0f min", s / 60)); if (s < 2 * 86400) return(sprintf("%.0f hours", s / 3600))
  y <- s / (365.25 * 86400); if (y < 2) return(sprintf("%.0f days", s / 86400)); if (y < 1e6) return(sprintf("%s years", format(round(y), big.mark = ",")))
  "&gt; age of the universe"
}
rates <- list(log2, identity, function(n) n * log2(n), function(n) n^2, function(n) n^3, function(n) 2^n)
sizes <- c(50, 1000, 1e6)
tab <- t(sapply(rates, function(g) sapply(sizes, function(n) human(g(n) / 1e9))))
tab <- cbind(c("$\\log_2 n$", "$n$", "$n\\log_2 n$", "$n^2$", "$n^3$", "$2^n$"),
             c("+1", "$\\times 2$", "a bit over $\\times 2$", "$\\times 4$", "$\\times 8$", "squared"), tab)
knitr::kable(tab, col.names = c("work", "if $n$ doubles", "$n=50$", "$n=1{,}000$", "$n=1{,}000{,}000$"), align = "llrrr")


# Best, Worst and Expected Case -----------------------------------------------

set.seed(6000); n <- 1000
steps <- replicate(1e4, match(sample(n, 1), 1:n))   # position found = comparisons made
c(simulated = mean(steps), formula = (n + 1) / 2)


# The Same Question, Organized Differently ------------------------------------

has_dup_sort <- function(x) { s <- sort(x); any(s[-1] == s[-length(s)]) }

has_dup_hash <- function(x) {
  seen <- new.env(hash = TRUE)                           # a hash table
  for (key in as.character(x)) {
    if (exists(key, envir = seen, inherits = FALSE)) return(TRUE)
    assign(key, TRUE, envir = seen)                      # remember this ID
  }
  FALSE
}


# How Can a Look-Up Cost O(1)? ------------------------------------------------

bucket <- function(key)
  sum(utf8ToInt(key)) %% 8 + 1
keys <- c("P17", "P30", "P99",
          "P23", "P71")
sapply(keys, bucket)

b <- sapply(keys, bucket); y <- 8:1
par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 10), ylim = c(0.3, 8.7), axes = FALSE, xlab = "", ylab = "")
rect(4.2, y - .42, 5.4, y + .42, col = "#003366", border = "white"); text(4.8, y, 1:8, col = "white", cex = 1.9, font = 2)
ky <- seq(7.6, 1.4, length.out = 5); rect(0.2, ky - .42, 1.8, ky + .42, col = "#FFCC00", border = NA); text(1, ky, keys, cex = 1.8, font = 2)
arrows(1.9, ky, 4.1, y[b], length = 0.12, lwd = 2.5, col = "grey50")
slot <- ave(seq_along(b), b, FUN = seq_along)
rect(5.7 + 1.9 * (slot - 1), y[b] - .38, 7.4 + 1.9 * (slot - 1), y[b] + .38, col = "#A7D5E8", border = "white"); text(6.55 + 1.9 * (slot - 1), y[b], keys, cex = 1.7)


# Correct First, Fast Second --------------------------------------------------

set.seed(6005)
agree <- replicate(500, {
  x <- sample(200, sample(2:20, 1), replace = TRUE)    # with or without duplicates
  truth <- anyDuplicated(x) > 0                        # base R is the judge
  c(truth = truth, pairs = has_dup_pairs(x) == truth,
    sort = has_dup_sort(x) == truth, hash = has_dup_hash(x) == truth)
})
rowMeans(agree)


# The Doubling Experiment -----------------------------------------------------

time_scaling <- function(f, sizes, make_input = identity, reps = 3) {
  one_run <- function(input)
    sum(system.time(f(input))[1:2])            # CPU seconds of this program
  seconds <- sapply(sizes, function(n) {
    input <- make_input(n)                     # build the input outside the clock
    min(replicate(reps, one_run(input)))       # keep the least disturbed run
  })
  data.frame(n = sizes, seconds = seconds)
}


# Double and Divide -----------------------------------------------------------

set.seed(6000)
tm <- time_scaling(has_dup_pairs, sizes = 1000 * 2^(0:3), make_input = sample, reps = 5)
tm$ratio <- c(NA, tm$seconds[-1] / tm$seconds[-4])
tm$p_hat <- log2(tm$ratio)
print(tm, digits = 2)

scaling_exponent <- function(x) unname(coef(lm(log(seconds) ~ log(n), data = x))[2])
scaling_exponent(tm)


# Three Algorithms on Log-Log Paper -------------------------------------------

set.seed(6000)
grid <- 2^(3:15)
funs <- list(pairs = has_dup_pairs, sort = has_dup_sort, hash = has_dup_hash)
sizes_of <- list(pairs = grid[grid <= 2048], sort = grid, hash = grid)
# CPU time per call: repeat the call inside the clock until 40 ms are used, so other programs matter less
cpu_time <- function(f, n) {
  x <- sample(n); calls <- 1
  repeat {
    s <- proc.time(); for (k in seq_len(calls)) f(x); used <- sum((proc.time() - s)[1:2])
    if (used >= 0.04) return(used / calls)
    calls <- calls * if (used < 0.004) 8 else 2
  }
}
# several interleaved passes, best time of each size: a busy moment then spoils only one pass
quiet_scaling <- function(fs, sizes, passes = 4) {
  res <- replicate(passes, lapply(names(fs), function(f) sapply(sizes[[f]], cpu_time, f = fs[[f]])), simplify = FALSE)
  out <- lapply(seq_along(fs), function(i) data.frame(n = sizes[[i]], seconds = do.call(pmin, lapply(res, `[[`, i))))
  setNames(out, names(fs))
}
runs <- quiet_scaling(funs, sizes_of); cols <- c(pairs = "#e36414", sort = "#003366", hash = "#F26BAA")
invisible(for (k in 4:length(grid)) {
  par(mar = c(4.5, 6.5, 3, 20), las = 1)
  plot(NULL, xlim = range(grid), ylim = range(sapply(runs, function(r) range(r$seconds))) * c(.7, 1.4), log = "xy", axes = FALSE,
       xlab = "n (log scale)", ylab = "", cex.lab = 1.5, cex.axis = 1.3)
  p_sort <- scaling_exponent(tail(runs$sort[runs$sort$n <= grid[k], ], 4))
  mtext(sprintf("Up to n = %s: %s", format(grid[k], big.mark = ","),
                if (p_sort < 0.3) "the sort line is flat, we time the call and not the sorting"
                else if (p_sort < 0.8) "now the work of sort() begins to show"
                else "in all three the work dominates, so the slopes mean something"), 3, line = 0.8, adj = 0, las = 0, cex = 1.6, font = 2)
  axis(1, 10^(1:4), c("10", "100", "1,000", "10,000"), cex.axis = 1.3); box()
  axis(2, 10^(-6:0), c("0.001 ms", "0.01 ms", "0.1 ms", "1 ms", "10 ms", "100 ms", "1 s"), cex.axis = 1.3)
  mtext("CPU time per call (log scale)", 2, line = 5, las = 0, cex = 1.5); abline(h = 10^(-6:0), v = 10^(1:4), col = "grey88")
  lab <- character(0)
  for (f in names(funs)) {
    r <- runs[[f]][runs[[f]]$n <= grid[k], ]; last <- tail(r, 4); p <- scaling_exponent(last)
    points(r$n, r$seconds, pch = 19, cex = 1.7, col = cols[f])
    b0 <- mean(log(last$seconds)) - p * mean(log(last$n)); xx <- range(last$n) * c(.8, 1.25)
    lines(xx, exp(b0 + p * log(xx)), col = cols[f], lwd = 4)
    lab <- c(lab, sprintf("%s: slope %.1f%s", f, round(p, 1) + 0, if (max(r$n) < grid[k]) " (stopped)" else ""))
  }
  legend(x = 10^(par("usr")[2] + 0.05), y = 10^par("usr")[4], lab, col = cols, lwd = 4, pch = 19, bty = "n", xpd = NA, cex = 1.5)
  text(10^(par("usr")[2] + 0.08), 10^(par("usr")[3] + 0.45 * diff(par("usr")[3:4])), "slope: fitted to the\nlast four sizes", xpd = NA, adj = 0, cex = 1.3, col = "grey40")
})


# Reading the Slopes ----------------------------------------------------------

large <- lapply(runs, function(r) tail(r, 4))
round(sapply(large, scaling_exponent), 2)


# Group Activity: Three Mystery Functions -------------------------------------

mystery <- data.frame(f = rep(c("f1", "f2", "f3"), each = 4), n = c(1e4 * 2^(0:3), 1e6 * 2^(0:3), 100 * 2^(0:3)),
                      seconds = c(0.090, 0.284, 1.377, 5.597, 0.032, 0.065, 0.130, 0.260, 0.007, 0.053, 0.417, 3.294))
rows <- lapply(split(mystery, mystery$f), function(d) c(paste0("**", d$f[1], "**"), sprintf("n = %s <br> %.3f s", format(d$n, big.mark = ",", trim = TRUE, scientific = FALSE), d$seconds)))
knitr::kable(do.call(rbind, rows), row.names = FALSE, col.names = c("function", "first size", "doubled", "doubled again", "and again"), align = "lrrrr")


# Checking the Activity With Code ---------------------------------------------

by_f <- split(mystery, mystery$f)
p <- sapply(by_f, scaling_exponent)
biggest <- sapply(by_f, function(d) tail(d$seconds, 1))
round(rbind(exponent = p, predicted_4x = biggest * 4^round(p)), 2)

# no clock: count the operations of the suspects exactly
steps_A <- function(n) sum(sapply(1:n, function(i) sum(n - (i:n) + 1)))
steps_B <- function(n) { s <- 0; while (n >= 1) { s <- s + n; n <- n %/% 2 }; s }
steps_C <- function(n) sum(1:n)
sapply(c(A = steps_A, B = steps_B, C = steps_C), function(f) f(800) / f(400))


# Small n Tells a Different Story ---------------------------------------------

at <- c(8, 32, 128, 512, 2048)
micro <- sapply(runs, function(r) round(1e6 * r$seconds[match(at, r$n)], 1))
rownames(micro) <- paste("n =", at)
micro


# Vectorizing Changes the Constant --------------------------------------------

has_dup_outer <- function(x)
  sum(outer(x, x, "==")) > length(x)

set.seed(6000)
vec <- quiet_scaling(list(outer = has_dup_outer), list(outer = 128 * 2^(0:4)))$outer
lp  <- runs$pairs[runs$pairs$n %in% vec$n, ]

c(loop = scaling_exponent(lp),
  outer = scaling_exponent(vec))

hs <- runs$hash[runs$hash$n %in% vec$n, ]
par(mar = c(4.5, 6, 0.5, 0.5), las = 1)
plot(lp$n, lp$seconds, log = "xy", type = "b", pch = 19, lwd = 4, cex = 1.8, col = "#e36414", xlab = "n", ylab = "",
     ylim = range(lp$seconds, vec$seconds, hs$seconds), cex.lab = 1.7, cex.axis = 1.4)
mtext("seconds", 2, line = 4.4, las = 0, cex = 1.7); lines(vec$n, vec$seconds, type = "b", pch = 19, lwd = 4, cex = 1.8, col = "#003366")
lines(hs$n, hs$seconds, type = "b", pch = 19, lwd = 4, cex = 1.8, col = "#F26BAA")
legend("topleft", c("loop over pairs", "outer()", "hash loop"), col = c("#e36414", "#003366", "#F26BAA"), lwd = 4, pch = 19, bty = "n", cex = 1.7)


# What the Clock Also Measures ------------------------------------------------

set.seed(6000); x <- rnorm(1e5)
ms <- replicate(400, {
  start <- Sys.time(); sum(x * x + x)
  1000 * as.numeric(Sys.time() - start)
})
range(ms) / median(ms)

par(mar = c(4.5, 5, 0.5, 0.5)); plot(ms, log = "y", pch = 19, col = ifelse(ms > 1.5 * median(ms), "#e36414", "#00336699"), cex = 1.2,
     xlab = "run number", ylab = "milliseconds (log)", cex.lab = 1.6, cex.axis = 1.3)


# Memory Has a Growth Rate Too ------------------------------------------------

n <- c(1e3, 1e4, 1e5, 1e6)
GB <- cbind(full_matrix = 8 * n^2, dist = 8 * n * (n - 1) / 2) / 1e9
rownames(GB) <- paste("n =", format(n, big.mark = ",", scientific = FALSE))
print(format(round(GB, 3), scientific = FALSE), quote = FALSE, right = TRUE)


# Into the Package: SciComp 0.0.5 ---------------------------------------------

# (not run on the slide)
# test_that("scaling_exponent recovers a known power", {
#   n <- 100 * 2^(0:5)
#   expect_equal(scaling_exponent(data.frame(n = n, seconds = 3e-6 * n^2)), 2)
#   expect_equal(scaling_exponent(data.frame(n = n, seconds = 0.5 * n)), 1)
# })

