# MSSC 6000 Scientific Computing: Reusable Scientific Tools
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/22-scientific-tools.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# It Worked Yesterday ---------------------------------------------------------

lo <- -10; hi <- 10; tol <- 0.001
find_q90 <- function() {
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (0.7 * pnorm(mid) + 0.3 * pnorm(mid, 4) < 0.9) lo <<- mid else hi <<- mid
  }
  cat("The answer is", round(mid, 3), "\n")
}
answer <- find_q90()
answer                                  # what did we store?
try(find_q90())                         # run the same line again


# The Algorithm Behind the Contract -------------------------------------------

bisect <- function(f, lower, upper, tol = 1e-8, max_iter = 200) {
  stopifnot(lower < upper); f_lo <- f(lower); width <- numeric(0)
  if (f_lo * f(upper) > 0) stop("no sign change on [lower, upper]", call. = FALSE)
  for (k in seq_len(max_iter)) {
    mid <- (lower + upper) / 2
    if (f(mid) * f_lo > 0) lower <- mid else upper <- mid
    width[k] <- upper - lower; if (width[k] < tol) break
  }
  list(solution = mid, value = f(mid), evals = k + 3,
       trace = data.frame(iter = seq_len(k), value = width))
}

mix <- function(x) 0.7 * pnorm(x) + 0.3 * pnorm(x, 4) - 0.9
bisect(mix, -10, 10)$solution


# The Worst Error Is No Error -------------------------------------------------

silent <- bisect
body(silent)[[5]] <- NULL                      # remove the sign check

silent(cos, 0, 1)$solution                    # same code without that check
cos(1)                                        # not even close to a root
try(bisect(cos, 0, 1))


# No Surprises, No Side Effects -----------------------------------------------

pick <- function(v) sample(v, 1)
set.seed(6000)
table(replicate(1000, pick(c(7, 9))))
table(replicate(1000, pick(9)))

noise <- function(n) {
  set.seed(1)          # "reproducible"
  mean(rnorm(n))
}
replicate(4, { noise(10); runif(1) })


# Twenty Lectures of Plain Lists ----------------------------------------------

r <- bisect(mix, -10, 10)

cat("...", tail(capture.output(print(r)), 8), sep = "\n")


# One Constructor -------------------------------------------------------------

new_scicomp_result <- function(solution, value, method, evals = NA_integer_,
                               trace = NULL, ...) {
  if (length(value) != 1L) stop("`value` must be a single number.", call. = FALSE)
  if (!is.null(trace) && !all(c("iter", "value") %in% names(trace)))
    stop("`trace` needs the columns `iter` and `value`.", call. = FALSE)
  structure(list(solution = solution, value = value, method = method,
                 evals = evals, trace = trace, ...), class = "scicomp_result")
}
b <- new_scicomp_result(r$solution, r$value, "bisection", r$evals, r$trace)

c(is.list(b), inherits(b, "scicomp_result"), b$solution == r$solution)


# print(): What Does the Reader Need First? -----------------------------------

print.scicomp_result <- function(x, digits = 4, ...) {
  cat("<scicomp_result> ", x$method, "\n", sep = "")
  cat("  value:    ", format(x$value, digits = digits), "\n", sep = "")
  cat("  evals:    ", x$evals, "\n", sep = "")
  cat("  solution: "); utils::str(x$solution, digits.d = digits)
  if (!is.null(x$trace)) cat("  trace:   ", nrow(x$trace), "steps, see plot()\n")
  invisible(x)
}
b


# summary() and plot() --------------------------------------------------------

summary.scicomp_result <- function(object, ...) {
  v <- object$trace$value
  c(steps = length(v), first = v[1],
    last = v[length(v)], best = min(v))
}
summary(b)

plot.scicomp_result <- function(x, log = "", ...) {
  if (is.null(x$trace)) stop("No trace to plot.")
  plot(x$trace$iter, x$trace$value, log = log,
       type = "l", lwd = 4, col = "#003366",
       xlab = "iteration", ylab = "value",
       main = x$method, ...)
  invisible(x)
}

par(mar = c(4.5, 5, 2.5, 1))
plot(b, log = "y", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.5)


# A Subclass Adds Its Own Line ------------------------------------------------

class(b) <- c("root_result", class(b))        # now "root_result", "scicomp_result"
print.root_result <- function(x, ...) {
  cat("Sign change near", format(x$solution, digits = 6), "\n")
  NextMethod()                                # continue with the next class
}
b


# How R Finds the Method ------------------------------------------------------

has  <- function(g, cl) !is.null(getS3method(g, cl, optional = TRUE))
cont <- function(g, cl) has(g, cl) && "NextMethod" %in% all.names(body(getS3method(g, cl)))
frame <- function(g, cand, state, title, out = NULL) {
  col <- c(open = "#E0E0E0", now = "#FFCC00", missing = "white", ran = "#003366")
  layout(matrix(1:2, 1), widths = c(1, 1.02)); par(mar = c(0, 0, 3.2, 0))
  plot(NULL, xlim = c(0, 10), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
  title(main = title, outer = TRUE, line = -2, cex.main = 1.7)
  text(0.3, 9.2, if (g == "head") "head(b, 2)" else sprintf("%s(b)", g), pos = 4, cex = 2, font = 2, family = "mono", col = "#e36414")
  y <- 7.4 - 2.6 * (seq_along(cand) - 1)
  for (i in seq_along(cand)) {
    rect(0.5, y[i] - 0.85, 9.6, y[i] + 0.85, col = col[state[i]], border = "#003366", lwd = 2, lty = if (state[i] == "missing") 2 else 1)
    text(0.8, y[i], paste0(g, ".", cand[i]), pos = 4, cex = 1.65, family = "mono",
         col = if (state[i] == "ran") "white" else if (state[i] == "missing") "grey60" else "black")
    lab <- c(open = "", now = "?", missing = "none", ran = "runs")[state[i]]
    text(9.4, y[i], lab, pos = 2, cex = 1.5, font = 2, col = if (state[i] == "ran") "#FFCC00" else "#e36414")
    if (i < length(cand)) arrows(5, y[i] - 0.9, 5, y[i + 1] + 0.95, length = 0.12, lwd = 2, col = "grey50")
  }
  plot(NULL, xlim = c(0, 10), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
  text(0.2, 9.2, "Console", pos = 4, cex = 1.6, font = 2)
  rect(0.2, 1.2, 9.9, 8.4, col = "#f6f6f6", border = "grey70")
  if (length(out)) text(0.3, 7.7 - 1.05 * (seq_along(out) - 1), substr(out, 1, 42), pos = 4, cex = 1.45, family = "mono")
}
quiet <- function(e) capture.output(invisible(e))
walk <- function(g, x, out_of) {
  cand <- c(class(x), "default"); state <- rep("open", length(cand)); out <- character(0)
  frame(g, cand, state, sprintf("The call %s(b): read the class vector of b, from left to right", g))
  for (i in seq_along(cand)) {
    st <- state; st[i] <- "now"
    if (!has(g, cand[i])) {
      state[i] <- "missing"
      frame(g, cand, state, sprintf("Is there a %s.%s()? No. %s", g, cand[i], if (cand[i] == "default") "The list is finished" else "Try the next one"), out)
      next
    }
    frame(g, cand, st, sprintf("Is there a %s.%s()? Yes", g, cand[i]), out)
    state[i] <- "ran"; out <- c(out, out_of(cand[i]))
    if (!cont(g, cand[i])) {
      frame(g, cand, state, "It runs and does not call NextMethod(). The search is over", out); return(invisible())
    }
    frame(g, cand, state, "It runs, then calls NextMethod(): continue to the right", out)
  }
  msg <- strwrap(conditionMessage(tryCatch(get(g)(x), error = identity)), 38)
  frame(g, cand, state, "Nothing found, not even a default: this is an error", c("Error in UseMethod(\"predict\") :", msg))
}
full <- quiet(print(b))
walk("print", b, function(cl) if (cl == "root_result") full[1] else full[-1])
walk("summary", b, function(cl) capture.output(summary(b)))
walk("head", b, function(cl) capture.output(str(head(b, 2))))
walk("predict", b, function(cl) NULL)


# One Possible Redesign -------------------------------------------------------

boot_ci <- function(x, stat = mean, level = 0.95, reps = 2000) {
  if (!is.numeric(x) || anyNA(x) || length(x) < 2)
    stop("`x` must be numeric, without missing values, length >= 2.", call. = FALSE)
  if (level <= 0 || level >= 1)
    stop("`level` must be between 0 and 1, for example 0.95.", call. = FALSE)
  draws <- replicate(reps, stat(x[sample.int(length(x), replace = TRUE)]))
  ci <- quantile(draws, c(1 - level, 1 + level) / 2, names = FALSE)
  new_scicomp_result(ci, stat(x), "percentile bootstrap", evals = reps, draws = draws)
}

set.seed(6000)                                         # the caller owns the seed
(ci <- boot_ci(faithful$eruptions))
try(boot_ci(faithful$eruptions, level = 95))


# Examples, Tests and Vignettes -----------------------------------------------

library(testthat)
test_that("bisect() keeps its contract", {
  r <- bisect(cos, 0, 3)
  expect_equal(r$solution, pi / 2, tolerance = 1e-7)          # a known answer
  expect_true(all(diff(r$trace$value) < 0))                   # an invariant
  expect_error(bisect(cos, 0, 1), "sign change")              # errors are part of it
})


# The Smallest Package That Installs ------------------------------------------

pkg <- file.path(tempdir(), "rootfinder"); lib <- file.path(tempdir(), "lib")
dir.create(file.path(pkg, "R"), recursive = TRUE); dir.create(lib)
writeLines(c("Package: rootfinder", "Version: 0.0.1", "Title: Roots by Bisection",
             "License: GPL-3"), file.path(pkg, "DESCRIPTION"))
writeLines("export(bisect)", file.path(pkg, "NAMESPACE"))
dump("bisect", file.path(pkg, "R", "bisect.R"))
install.packages(pkg, lib = lib, repos = NULL, type = "source", quiet = TRUE)
loadNamespace("rootfinder", lib.loc = lib)

rootfinder::bisect(cos, 0, 3)$solution


# Version Numbers Are Promises ------------------------------------------------

c(text = "0.0.9" < "0.0.10", version = package_version("0.0.9") < "0.0.10")


# Dependency Discipline -------------------------------------------------------

db   <- installed.packages()
base <- rownames(db)[db[, "Priority"] %in% "base"]
needs <- function(p) {
  all <- tools::package_dependencies(p, db = db, recursive = TRUE)[[1]]
  length(setdiff(all, base))
}
sapply(c("Rcpp", "Matrix", "ggplot2", "shiny", "devtools"), needs)


# Into the Package: SciComp 0.0.22 --------------------------------------------

# (not run on the slide)
# test_that("old code that treats the result as a list still works", {
#   r <- new_scicomp_result(pi / 2, 0, "bisection", evals = 23)
#   expect_true(is.list(r))
#   expect_equal(r$solution, pi / 2)
#   expect_named(r, c("solution", "value", "method", "evals", "trace"))
# })

