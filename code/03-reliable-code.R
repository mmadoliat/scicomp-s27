# MSSC 6000 Scientific Computing: Reliable Code
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/03-reliable-code.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
library(testthat)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# One Function, Four Reports --------------------------------------------------

rmse <- function(observed, predicted) sqrt(mean((observed - predicted)^2))

obs <- c(2, 4, 6, 8)
c(lab_1 = rmse(obs, c(2, 4, 6, 9)), lab_2 = rmse(obs, c(2, 4)),
  lab_3 = rmse(obs, 5), lab_4 = rmse(numeric(0), numeric(0)))


# Check at the Door -----------------------------------------------------------

check_numeric <- function(x, name = deparse(substitute(x))) {
  if (!is.numeric(x) || anyNA(x))
    stop("`", name, "` must be numeric without missing values.", call. = FALSE)
  invisible(x)
}
rmse <- function(observed, predicted) {
  check_numeric(observed); check_numeric(predicted)
  if (length(observed) != length(predicted))
    stop("`observed` and `predicted` must have the same length.", call. = FALSE)
  sqrt(mean((observed - predicted)^2))
}

try(rmse(obs, c(2, 4)))


# What a Good Message Says ----------------------------------------------------

bad <- c("2.1", "3.9", "6.2", "8.0")
message_of <- function(expr) tryCatch(expr, error = conditionMessage)
message_of(sqrt(mean((obs - bad)^2)))                 # no check
message_of(rmse(obs, bad))                            # with check


# Equal Is Not == -------------------------------------------------------------

c(0.1 + 0.2 == 0.3, seq(0, 1, by = 0.1)[4] == 0.3)
isTRUE(all.equal(0.1 + 0.2, 0.3))


# A Tolerance Is a Claim ------------------------------------------------------

var_n <- function(x) mean((x - mean(x))^2)            # divides by n, not n - 1
set.seed(6000); x <- rnorm(200)
tol <- c(1e-1, 1e-2, 1e-3, 1.5e-8)
passes <- sapply(tol, function(t) isTRUE(all.equal(var(x), var_n(x), tolerance = t)))
setNames(passes, tol)                                 # one test per tolerance


# testthat in Two Minutes -----------------------------------------------------

library(testthat)
test_that("rmse reproduces a hand calculation", {
  expect_equal(rmse(c(1, 2, 3), c(1, 2, 5)), sqrt(4 / 3))
  expect_error(rmse(obs, c(2, 4)), "same length")
})

try(test_that("rounded by hand", expect_equal(rmse(c(1, 2, 3), c(1, 2, 5)), 1.2)))


# A Function Worth Testing ----------------------------------------------------

first_bad <- function(is_bad, n) {
  lo <- 0                                    # "version 0" counts as good
  hi <- n + 1                                # "version n + 1" counts as bad
  while (hi - lo > 1) {
    mid <- (lo + hi) %/% 2
    if (is_bad(mid)) hi <- mid else lo <- mid
  }
  hi                                         # n + 1 means: never bad
}


# Bisection, Step by Step -----------------------------------------------------

n_v <- 32; culprit <- 23
draw_versions <- function(lo, hi, mid = NA, title = "", checks = 0) {
  par(mar = c(0.5, 0.5, 3.4, 0.5))
  plot(NULL, xlim = c(-0.6, 33.6), ylim = c(-2.3, 1.5), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.65)
  v <- 0:(n_v + 1)
  col <- ifelse(v <= lo, "#003366", ifelse(v >= hi, "#e36414", "#E0E0E0"))
  if (!is.na(mid)) col[v == mid] <- "#FFCC00"
  lty <- ifelse(v %in% c(0, n_v + 1), 3, 1)
  rect(v - .45, -.55, v + .45, .55, col = col, border = ifelse(lty == 3, "black", "white"), lty = lty, lwd = 1.5)
  text(v, 0, v, cex = 1.15, font = 2, col = ifelse(col %in% c("#003366", "#e36414"), "white", "black"))
  arrows(c(lo, hi), -1.35, c(lo, hi), -.65, lwd = 4, length = .12, col = c("#003366", "#e36414"))
  text(c(lo, hi), -1.65, c("lo", "hi"), cex = 1.7, font = 2, col = c("#003366", "#e36414"))
  if (!is.na(mid)) { arrows(mid, 1.35, mid, .65, lwd = 4, length = .12); text(mid, 1.5, "mid", cex = 1.6, font = 2, xpd = NA) }
  text(16.5, -2.15, sprintf("checks so far: %d  (%d minutes)      candidates left: %d", checks, 20 * checks, hi - lo), cex = 1.5)
}
lo <- 0; hi <- n_v + 1; checks <- 0
draw_versions(lo, hi, title = "Blue: known good. Orange: known bad. Grey: unknown. 0 and 33 are only assumptions.")
while (hi - lo > 1) {
  mid <- (lo + hi) %/% 2
  draw_versions(lo, hi, mid, sprintf("Check the middle: version %d", mid), checks)
  checks <- checks + 1
  bad_mid <- mid >= culprit
  if (bad_mid) hi <- mid else lo <- mid
  draw_versions(lo, hi, NA, sprintf(if (bad_mid) "Version %d is bad, so everything after it is bad too"
                                    else "Version %d is good, so everything before it is good too", mid), checks)
}
draw_versions(lo, hi, NA, sprintf("Neighbors: %d is good, %d is bad. Version %d broke it.", lo, hi, hi), checks)


# Which Tests Would You Write? ------------------------------------------------

at <- function(k) function(v) v >= k              # versions k, k + 1, ... are bad

tests <- list(
  known = function(f) f(at(5), 8) == 5,           # known answer, solved by hand
  first = function(f) f(at(1), 8) == 1,           # edge: broken from the start
  last  = function(f) f(at(8), 8) == 8,           # edge: only the last one is bad
  never = function(f) f(at(Inf), 8) == 9,         # edge: nothing is bad
  empty = function(f) f(at(1), 0) == 1)           # edge: no versions at all
sapply(tests, function(test) test(first_bad))


# The Oracle: Slow, Simple, Independent ---------------------------------------

first_bad_slow <- function(is_bad, n) {            # look at every version in turn
  for (v in seq_len(n)) if (is_bad(v)) return(v)
  n + 1
}
cases <- subset(expand.grid(k = 1:21, n = 0:20), k <= n + 1)
fast  <- mapply(function(k, n) first_bad(at(k), n), cases$k, cases$n)
slow  <- mapply(function(k, n) first_bad_slow(at(k), n), cases$k, cases$n)
c(cases = nrow(cases), mismatches = sum(fast != slow))

tests$oracle <- function(f)
  all(mapply(function(k, n) f(at(k), n), cases$k, cases$n) == slow)


# Would Your Tests Notice a Bug? ----------------------------------------------

mutate <- function(from, to)                       # change one piece of the source code
  eval(parse(text = sub(from, to, deparse(first_bad), fixed = TRUE)))

broken <- mutate("hi <- mid", "hi <- mid - 1")    # looks harmless
sapply(tests, function(test) test(broken))

mutants <- rbind(c("lo <- 0", "lo <- 1"), c("hi <- n + 1", "hi <- n"), c("> 1", "> 2"), c("> 1", "> 0"),
                 c("if (is_bad", "if (!is_bad"), c("lo <- mid", "lo <- mid + 1"), c("hi <- mid", "hi <- mid - 1"),
                 c("(lo + hi)%/%2", "lo + 1"))
guard <- function(f, limit = 5000) function(is_bad, n) {      # an endless loop counts as caught
  calls <- 0
  f(function(v) { calls <<- calls + 1; if (calls > limit) stop("endless loop"); is_bad(v) }, n)
}
count_calls <- function(f, n, k) { calls <- 0; f(function(v) { calls <<- calls + 1; v >= k }, n); calls }
tests$cost <- function(f) count_calls(f, 1000, 1000) <= 10
passes <- function(test, f) isTRUE(tryCatch(test(guard(f)), error = function(e) FALSE))
kill <- sapply(seq_len(nrow(mutants)), function(m) {
  f <- mutate(mutants[m, 1], mutants[m, 2])
  !sapply(tests, passes, f = f)
})
stopifnot(all(sapply(tests, passes, f = first_bad)))


# Eight Planted Bugs, One Test at a Time --------------------------------------

test_label <- c(known = "known answer", first = "edge: first", last = "edge: last", never = "edge: never",
                empty = "edge: empty", oracle = "oracle", cost = "cost <= 10 calls")
draw_kill <- function(r, title) {
  par(mar = c(0.4, 11.5, 6.2, 0.4))
  nm <- ncol(kill); nt <- nrow(kill)
  plot(NULL, xlim = c(0.5, nm + 0.5), ylim = c(nt + 1.75, 0.5), axes = FALSE, xlab = "", ylab = "")
  title(main = title, line = 4.6, cex.main = 1.65)
  old <- mutants[, 1]; old[nm] <- "the middle"
  text(seq_len(nm), -0.22, old, xpd = NA, cex = 1.2, col = "grey40")
  text(seq_len(nm), 0.28, mutants[, 2], xpd = NA, cex = 1.2, font = 2, col = "#e36414")
  mtext(c("original", "planted"), side = 2, at = c(-0.22, 0.28), las = 1, line = 0.6, cex = 1.15, col = c("grey40", "#e36414"))
  if (r > 0) for (i in 1:r) {
    rect(1:nm - .47, i - .42, 1:nm + .47, i + .42, border = NA, col = ifelse(kill[i, ], "#003366", "#EDEDED"))
    text(1:nm, i, ifelse(kill[i, ], "caught", "missed"), cex = 1.25, col = ifelse(kill[i, ], "white", "grey45"), font = ifelse(kill[i, ], 2, 1))
    mtext(test_label[i], side = 2, at = i, las = 1, line = 0.6, cex = 1.35, font = if (i == r) 2 else 1)
  }
  alive <- if (r == 0) rep(TRUE, nm) else colSums(kill[1:r, , drop = FALSE]) == 0
  rect(1:nm - .47, nt + .75, 1:nm + .47, nt + 1.65, border = NA, col = ifelse(alive, "#e36414", "#A7D5E8"))
  text(1:nm, nt + 1.2, ifelse(alive, "ALIVE", "dead"), cex = 1.4, font = 2, col = ifelse(alive, "white", "black"))
  mtext("so far", side = 2, at = nt + 1.2, las = 1, line = 0.6, cex = 1.35, font = 2)
  sum(alive)
}
invisible(draw_kill(0, "Eight altered versions of first_bad(). No tests yet: all of them would be shipped."))
for (r in seq_len(nrow(kill))) {
  before <- if (r == 1) rep(TRUE, ncol(kill)) else colSums(kill[seq_len(r - 1), , drop = FALSE]) == 0
  new <- sum(before & kill[r, ]); left <- sum(before) - new
  draw_kill(r, sprintf("Add '%s': %s. Still alive: %d", test_label[r],
                       if (new == 0) "nothing new" else sprintf("%d new %s", new, if (new == 1) "bug caught" else "bugs caught"), left))
}


# The Mutant That Gives Correct Answers ---------------------------------------

creep <- mutate("(lo + hi)%/%2", "lo + 1")       # deparse() prints %/% without spaces
count_calls <- function(f, n, k) {
  calls <- 0
  f(function(v) { calls <<- calls + 1; v >= k }, n)
  calls
}
worst <- function(f) max(sapply(1:1001, function(k) count_calls(f, 1000, k)))
c(middle = worst(first_bad), creep = worst(creep), promised = ceiling(log2(1001)))


# Read the Traceback ----------------------------------------------------------

rep_file <- file.path(tempdir(), "report.R")
writeLines(c(
  "options(error = quote({ traceback(2); q(status = 1) }))",
  "errors <- function(o, p) o - p",
  "rmse   <- function(o, p) sqrt(mean(errors(o, p)^2))",
  "report <- function(d) round(rmse(d$observed, d$predicted), 2)",
  "d <- data.frame(observed = 1:3, predicted = c('1.1', '2.0', '2.7'))",
  "report(d)"), rep_file)

cat(readLines(rep_file)[-1], sep = "\n")

cat(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", rep_file), stdout = TRUE, stderr = TRUE), sep = "\n")


# Stop the Program and Look Around --------------------------------------------

# (not run on the slide)
# debugonce(first_bad)      # stop at the
# first_bad(at(3), 8)       # first line
# 
# first_bad <- function(is_bad, n) {
#   ...
#   if (mid == lo) browser()  # stop only
#   ...                       # in that case
# }
# options(error = recover)  # stop where
#                           # it failed


# Shrink the Failing Input ----------------------------------------------------

my_rank <- function(x) order(order(x))
fails   <- function(x) !identical(my_rank(x), rank(x, ties.method = "min"))
shrink <- function(x, fails) {
  i <- 1
  while (i <= length(x))
    if (fails(x[-i])) x <- x[-i] else i <- i + 1     # still fails without x[i]? drop it
  x
}
set.seed(6000); x <- sample(1:40, 30, replace = TRUE)
fails(x)                                             # all 30 numbers
shrink(x, fails)


# Checking the Lawyer: A Hole in the Contract ---------------------------------

trim_mean <- function(x, k) { x <- sort(x); n <- length(x); mean(x[(k + 1):(n - k)]) }

trim_mean(c(1, 2, 10, 100), k = 3)               # should be an error
(3 + 1):(4 - 3)                                  # a:b counts DOWN without complaint

try(trim_mean <- function(x, k) {
  check_numeric(x); check_numeric(k)
  if (k < 0 || 2 * k >= length(x))
    stop("`k` must satisfy 0 <= 2k < length(x).", call. = FALSE)
  mean(sort(x)[(k + 1):(length(x) - k)])
})
try(trim_mean(c(1, 2, 10, 100), k = 3))


# Checking the Saboteur -------------------------------------------------------

near <- function(a, b) isTRUE(all.equal(a, b)); x <- c(3, 100, 5, 4, -50, 6)
sabotage <- list(
  no_sort  = function(x, k) mean(x[(k + 1):(length(x) - k)]),
  one_side = function(x, k) mean(sort(x)[(k + 1):length(x)]),
  off_by_1 = function(x, k) mean(sort(x)[k:(length(x) - k)]),
  median   = function(x, k) median(x))
sapply(sabotage, function(f) !c(
  known = near(f(x, 1), 4.5), k_zero = near(f(c(1, 2, 6), 0), 3),
  shift = near(f(x + 10, 1), f(x, 1) + 10),
  order = near(f(x[c(2, 1, 3:6)], 1), f(x, 1))))


# An AI Wrote This. Is It Right? ----------------------------------------------

longest_rain <- function(rain) max(rle(rain)$lengths)
longest_rain(c(TRUE, TRUE, TRUE, FALSE, TRUE))      # 3 is correct


# Into the Package: SciComp 0.0.3 ---------------------------------------------

check_count <- function(n, name = deparse(substitute(n))) {
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0 || n != round(n))
    stop("`", name, "` must be a single non-negative whole number.", call. = FALSE)
  invisible(n)
}
sapply(list(3, 2.5, -1, "3", c(1, 2)),
       function(n) !inherits(try(check_count(n), silent = TRUE), "try-error"))

