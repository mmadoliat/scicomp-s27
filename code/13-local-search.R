# MSSC 6000 Scientific Computing: Local Search
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/13-local-search.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# One Drone, Forty Sensors ----------------------------------------------------

set.seed(6000)
n  <- 40
xy <- cbind(x = runif(n, 0, 10), y = runif(n, 0, 6))
D  <- unname(as.matrix(dist(xy)))
tour_length <- function(tour, D) sum(D[cbind(tour, c(tour[-1], tour[1]))])
draw_tour <- function(tour, title = "", new = NULL, old = NULL, cex = 2) {
  par(mar = c(0.5, 0.5, 2.5, 0.5))
  plot(xy, asp = 1, axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.5, type = "n")
  t2 <- c(tour[-1], tour[1])
  if (length(tour) > 1) segments(xy[tour, 1], xy[tour, 2], xy[t2, 1], xy[t2, 2], col = "#003366", lwd = 2.5)
  if (!is.null(old)) segments(xy[old[, 1], 1], xy[old[, 1], 2], xy[old[, 2], 1], xy[old[, 2], 2], col = "#F26BAA", lwd = 2.5, lty = 3)
  if (!is.null(new)) segments(xy[new[, 1], 1], xy[new[, 1], 2], xy[new[, 2], 1], xy[new[, 2], 2], col = "#e36414", lwd = 5)
  points(xy, pch = 21, bg = "#FFCC00", col = "#003366", cex = cex, lwd = 1.5)
}

factorial(39) / 2   # tours

set.seed(6013); start <- sample(n)
draw_tour(start, sprintf("A random tour: %.0f km", tour_length(start, D)))


# Hill Climbing in Eleven Lines -----------------------------------------------

hill_climb <- function(init, score, tweak, max_iter = 1000, maximize = FALSE, ...) {
  s <- if (maximize) -1 else 1;  current <- init;  value <- score(init, ...)
  trace <- c(value, numeric(max_iter))
  for (i in seq_len(max_iter)) {
    candidate <- tweak(current)                         # propose a neighbor
    new_value <- score(candidate, ...)                  # score it
    if (s * new_value <= s * value) { current <- candidate; value <- new_value }
    trace[i + 1] <- value
  }
  list(solution = current, value = value, evals = max_iter + 1, trace = trace)
}


# The Drone, Ready to Climb ---------------------------------------------------

tour_length  <- function(tour, D) sum(D[cbind(tour, c(tour[-1], tour[1]))])
two_opt_move <- function(tour) {
  ij <- sample.int(length(tour), 2)           # two random positions
  s  <- ij[1]:ij[2]
  tour[s] <- tour[rev(s)]                     # reverse everything between them
  tour
}
set.seed(6013)
start <- sample(40)
fit   <- hill_climb(start, tour_length, two_opt_move, max_iter = 5000, D = D)
c(start = fit$trace[1], final = fit$value, evals = fit$evals)


# Why Reversing a Piece Is the Right Tweak ------------------------------------

par(mfrow = c(1, 2), mar = c(0, 1, 2.5, 1))
P <- rbind(A = c(0, 0), B = c(4, 2), C = c(4, 0), E = c(0, 2))
four <- function(title, e1, e2, col, lty) {
  plot(NULL, xlim = c(-1.4, 5.4), ylim = c(-0.35, 2.4), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.6)
  curve_x <- seq(0, 1, length.out = 50)
  lines(4 + 1.1 * sin(pi * curve_x), 2 * curve_x, col = "#A7D5E8", lwd = 5)
  lines(-1.1 * sin(pi * curve_x), 2 * curve_x, col = "#A7D5E8", lwd = 5)
  for (e in list(e1, e2)) segments(P[e[1], 1], P[e[1], 2], P[e[2], 1], P[e[2], 2], col = col, lwd = 6, lty = lty)
  points(P, pch = 21, cex = 5, bg = "#FFCC00", col = "#003366", lwd = 2)
  text(P, c("a", "b", "c", "d"), cex = 1.7, font = 2)
}
four("Before: edges a-b and c-d cross at p", c("A", "B"), c("C", "E"), "#F26BAA", 1)
points(2, 1, pch = 19, cex = 1.6); text(2, 1.32, "p", cex = 1.7, font = 2)
four("After: edges a-c and b-d", c("A", "C"), c("B", "E"), "#e36414", 1)


# Two-Opt, Step by Step -------------------------------------------------------

flip  <- function(tour, i, j) { tour[i:j] <- tour[j:i]; tour }
pairs <- t(combn(n, 2))
steepest_two_opt <- function(tour, D) {
  value <- tour_length(tour, D); evals <- 1
  log <- list(list(tour = tour, value = value, evals = 1))
  repeat {
    all_values <- apply(pairs, 1, function(p) tour_length(flip(tour, p[1], p[2]), D))
    evals <- evals + nrow(pairs)
    if (min(all_values) >= value - 1e-9) break
    p <- pairs[which.min(all_values), ]
    before <- tour[(p[1] - 2) %% n + 1]; after <- tour[p[2] %% n + 1]
    old <- rbind(c(before, tour[p[1]]), c(tour[p[2]], after))
    new <- rbind(c(before, tour[p[2]]), c(tour[p[1]], after))
    tour <- flip(tour, p[1], p[2]); value <- min(all_values)
    log[[length(log) + 1]] <- list(tour = tour, value = value, evals = evals, old = old, new = new)
  }
  list(log = log, evals = evals)
}
sa_log <- steepest_two_opt(start, D); lg <- sa_log$log
lens <- sapply(lg, `[[`, "value"); last <- length(lg)
frames <- unique(c(1:9, seq(11, last - 6, by = 3), (last - 4):last))
for (k in frames) {
  layout(matrix(1:2, 1), widths = c(1.45, 1))
  title <- if (k == 1) sprintf("Random start: %.1f km. Look for the crossings.", lens[1]) else
    if (k == last) sprintf("Step %d: %.1f km. No reversal improves it: stop.", k - 1, lens[k]) else
    sprintf("Step %d: replace two edges, %.1f to %.1f km", k - 1, lens[k - 1], lens[k])
  draw_tour(lg[[k]]$tour, title, lg[[k]]$new, lg[[k]]$old)
  par(mar = c(5, 5, 2.5, 1))
  plot(seq_len(k) - 1, lens[seq_len(k)], type = "o", pch = 19, col = "#003366", lwd = 3, xlim = c(0, last - 1),
       ylim = c(0, max(lens)), xlab = "accepted moves", ylab = "tour length (km)", cex.lab = 1.5, cex.axis = 1.4, bty = "l")
  points(k - 1, lens[k], pch = 19, cex = 2.2, col = "#e36414")
}


# First, Steepest or Random? --------------------------------------------------

first_two_opt <- function(tour, D) {
  value <- tour_length(tour, D); evals <- 1; log <- data.frame(evals, value)
  repeat {
    better <- FALSE
    for (k in sample(nrow(pairs))) {
      cand <- flip(tour, pairs[k, 1], pairs[k, 2]); nv <- tour_length(cand, D); evals <- evals + 1
      if (nv < value - 1e-9) { tour <- cand; value <- nv; log <- rbind(log, c(evals, nv)); better <- TRUE; break }
    }
    if (!better) return(rbind(log, c(evals, value)))
  }
}
set.seed(6013); fi <- first_two_opt(start, D)
st_e <- c(sapply(lg, `[[`, "evals"), sa_log$evals); st_v <- c(lens, lens[last])
par(mar = c(4.5, 5, 0.5, 1))
plot(st_e, st_v, log = "x", type = "s", lwd = 4, col = "#003366", xlab = "score evaluations (log scale)", xlim = c(1, 3e4),
     ylab = "tour length", cex.lab = 1.5, cex.axis = 1.4, bty = "l", ylim = c(30, max(st_v)))
lines(fi$evals, fi$value, type = "s", lwd = 4, col = "#e36414")
lines(seq_along(fit$trace), fit$trace, type = "s", lwd = 4, col = "#F26BAA")
legend("topright", c("steepest", "first improvement", "stochastic"), lwd = 4, col = c("#003366", "#e36414", "#F26BAA"), cex = 1.4, bty = "n")


# Local Optima and Plateaus ---------------------------------------------------

crystal <- function(i) {
  x <- i / 10
  y <- 60 + 8 * sin(1.1 * x) + 6 * sin(2.9 * x + 1) + 2.2 * x - 0.16 * x^2
  ifelse(i >= 32 & i <= 40, 55, y)
}
dial <- 0:120
draw_hill <- function(at = NULL, path = NULL, best = NULL, title = "", labels = FALSE) {
  par(mar = c(4.5, 5, 2.5, 1))
  plot(dial, crystal(dial), type = "n", xlab = "dial setting", ylab = "yield (%)", main = title, ylim = c(50, 85),
       cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, bty = "l")
  polygon(c(0, dial, 120), c(40, crystal(dial), 40), col = "#A7D5E855", border = NA)
  lines(dial, crystal(dial), lwd = 3, col = "#003366")
  if (!is.null(best)) { abline(h = crystal(best), col = "#e36414", lty = 2, lwd = 2); points(best, crystal(best), pch = 8, cex = 2.4, lwd = 3, col = "#e36414") }
  if (length(path) > 1) lines(path, crystal(path), lwd = 9, col = "#FFCC00AA")
  if (!is.null(at)) points(at, crystal(at), pch = 21, cex = 3, bg = "#FFCC00", col = "#003366", lwd = 2)
}
draw_hill()
is_top <- which(diff(sign(diff(crystal(dial)))) == -2) + 1
is_top <- dial[is_top]
points(is_top, crystal(is_top), pch = 21, bg = "#A7D5E8", cex = 2.4, lwd = 2)
g <- dial[which.max(crystal(dial))]; points(g, crystal(g), pch = 21, bg = "#FFCC00", cex = 3, lwd = 2)
text(g, crystal(g) + 2.4, "global optimum", cex = 1.4, font = 2)
text(21, crystal(22) + 2.4, "local optimum", cex = 1.4); text(38, 52.8, "plateau", cex = 1.4)


# One Climber, Four Starts ----------------------------------------------------

climb_path <- function(i) {
  path <- i
  repeat {
    nb <- intersect(c(i - 1, i + 1), dial)
    j  <- nb[which.max(crystal(nb))]
    if (crystal(j) <= crystal(i)) return(path)
    i <- j; path <- c(path, i)
  }
}
best <- NULL
for (k in 1:4) {
  p <- climb_path(c(12, 97, 47, 58)[k])
  draw_hill(p[1], best = best, title = sprintf("Start %d: dial at %d, yield %.1f", k, p[1], crystal(p[1])))
  for (m in unique(round(length(p) * c(0.35, 0.7)))) draw_hill(p[m], p[1:m], best, sprintf("Start %d: every accepted step goes up", k))
  end <- tail(p, 1); better <- is.null(best) || crystal(end) > crystal(best)
  draw_hill(end, p, best, sprintf("Start %d: stuck at %d, yield %.1f. Both neighbors are lower.", k, end, crystal(end)))
  if (better) best <- end
  draw_hill(end, p, best, sprintf(if (better) "Start %d gives a new best: %.1f" else "Start %d is not better. The best stays %.1f", k, crystal(best)))
}


# Random Restarts -------------------------------------------------------------

random_restart <- function(n_starts, new_start, score, tweak, maximize = FALSE, ...) {
  runs   <- lapply(seq_len(n_starts), function(k)
    hill_climb(new_start(), score, tweak, maximize = maximize, ...))
  values <- sapply(runs, `[[`, "value")
  best   <- if (maximize) which.max(values) else which.min(values)
  list(solution = runs[[best]]$solution, value = values[best],
       evals = sum(sapply(runs, `[[`, "evals")), trace = values)
}
set.seed(6000); multi <- random_restart(60, function() sample(40), tour_length,
                                        two_opt_move, max_iter = 4000, D = D)

par(mar = c(4.5, 5, 0.5, 1))
hist(multi$trace, breaks = 25, col = "#A7D5E8", border = "white", main = "", xlab = "final tour length of 60 starts (km)", cex.lab = 1.7, cex.axis = 1.6)
abline(v = multi$value, col = "#e36414", lwd = 4)


# How Many Starts? ------------------------------------------------------------

p <- mean(multi$trace <= 1.02 * multi$value)
c(p = p, ten_starts = 1 - (1 - p)^10, starts_for_95 = ceiling(log(0.05) / log(1 - p)))


# The Tweak Draws a Map -------------------------------------------------------

states <- as.matrix(expand.grid(rep(list(0:1), 4)))[, 4:1]
size <- rowSums(states)
pos <- cbind(size, ave(seq_along(size), size, FUN = function(i) seq_along(i) - (length(i) + 1) / 2))
one_swap <- function(a, b) sum(a != b) == 2 && sum(a) == sum(b)
one_move <- function(a, b) sum(a != b) == 1
draw_map <- function(is_edge, title) {
  par(mar = c(4.2, 0.5, 2, 0.5))
  plot(pos, type = "n", axes = FALSE, xlab = "patients in arm 1", ylab = "", main = title, xlim = c(-0.35, 4.35), ylim = c(-2.9, 2.9), cex.main = 1.6, cex.lab = 1.4)
  axis(1, 0:4, cex.axis = 1.4, lwd = 0)
  for (a in 1:15) for (b in (a + 1):16) if (is_edge(states[a, ], states[b, ])) {
    if (pos[a, 1] == pos[b, 1]) {
      h <- abs(pos[a, 2] - pos[b, 2]); u <- seq(0, pi, length.out = 30)
      sd <- if (h > 1) sample(c(-1, 1), 1) else 0
      lines(pos[a, 1] + sd * (0.22 + 0.045 * h * sin(u)), pos[a, 2] + (pos[b, 2] - pos[a, 2]) * u / pi, col = "grey55", lwd = 2)
    } else segments(pos[a, 1], pos[a, 2], pos[b, 1], pos[b, 2], col = "grey55", lwd = 2)
  }
  rect(pos[, 1] - 0.24, pos[, 2] - 0.32, pos[, 1] + 0.24, pos[, 2] + 0.32, col = c("#A7D5E8", "#FFCC00", "#F26BAA", "#FFCC00", "#A7D5E8")[size + 1], border = "#003366")
  text(pos, apply(states, 1, paste, collapse = ""), cex = 1.3, font = 2)
}
set.seed(4)
par(mfrow = c(1, 2))
draw_map(one_swap, "Tweak 1: swap two patients")
draw_map(one_move, "Tweak 2: move one patient")


# Let the Computer Count the Parts --------------------------------------------

count_parts <- function(states, one_tweak) {
  part <- seq_len(nrow(states))                      # every solution starts alone
  for (a in seq_along(part)) for (b in seq_along(part))
    if (one_tweak(states[a, ], states[b, ]))
      part[part == part[b]] <- part[a]               # merge the two parts
  length(unique(part))
}
states <- as.matrix(expand.grid(rep(list(0:1), 4)))
c(swap = count_parts(states, function(a, b) sum(a != b) == 2 && sum(a) == sum(b)),
  move = count_parts(states, function(a, b) sum(a != b) == 1))


# Checking the Activity: Connectivity -----------------------------------------

plans <- as.matrix(expand.grid(rep(list(1:4), 4)))
plans <- plans[rowSums(plans[, -1] == plans[, -4]) == 0, ]     # no repeated neighbor
tweaks <- list(
  A_swap_days = function(a, b) {
    d <- which(a != b); length(d) == 2 && all(a[d] == rev(b[d])) },
  B_two_stops = function(a, b) sum(a != b) == 1 && sum(abs(a - b)) == 2,
  D_one_day   = function(a, b) sum(a != b) == 1)
c(plans = nrow(plans), sapply(tweaks, count_parts, states = plans))

n_bags   <- length(unique(apply(plans, 1, function(p) paste(sort(p), collapse = ""))))
n_parity <- length(unique(apply(plans %% 2, 1, paste, collapse = "")))


# Checking the Activity: Quality ----------------------------------------------

set.seed(6000)
revenue <- matrix(sample(20:90, 42, TRUE), 7, 6)
all7 <- as.matrix(expand.grid(rep(list(1:6), 7)))
total <- rowSums(sapply(1:7, function(d) revenue[d, all7[, d]])) - 8 * rowSums(abs(all7[, -1] - all7[, -7]))
total[rowSums(all7[, -1] == all7[, -7]) > 0] <- -Inf
exact <- max(total)

profit <- function(p, revenue) if (any(diff(p) == 0)) -Inf else
  sum(revenue[cbind(1:7, p)]) - 8 * sum(abs(diff(p)))
tweak <- list(
  A = function(p) { d <- sample(7, 2); p[d] <- p[rev(d)]; p },
  B = function(p) { d <- sample(7, 1); q <- p[d] + sample(c(-2, 2), 1)
                    if (q %in% 1:6) p[d] <- q; p },
  C = function(p) sample(6, 7, replace = TRUE),
  D = function(p) { p[sample(7, 1)] <- sample(6, 1); p })

new_plan <- function() repeat { p <- sample(6, 7, TRUE); if (all(diff(p) != 0)) return(p) }
set.seed(6001)
res <- sapply(tweak, function(tw) replicate(60, hill_climb(new_plan(), profit, tw, 1000, TRUE, revenue = revenue)$value))
round(rbind(mean = colMeans(res), best = apply(res, 2, max), share_optimal = colMeans(res == exact)), 2)


# Evidence 1: Exact Answers on Small Cases ------------------------------------

perms <- function(v) if (length(v) <= 1) matrix(v, 1) else
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], perms(v[-i]))))
tours8 <- cbind(1, perms(2:8))                     # all 7! orders from sensor 1
set.seed(6000)
gap <- replicate(100, {
  D8    <- as.matrix(dist(matrix(runif(16), 8)))
  exact <- min(rowSums(sapply(1:8, function(j)
             D8[cbind(tours8[, j], tours8[, j %% 8 + 1])])))
  hill_climb(sample(8), tour_length, two_opt_move, 300, D = D8)$value / exact - 1
})
c(share_optimal = mean(gap < 1e-9), worst_gap = max(gap))


# Evidence 2: A Bound at Full Size --------------------------------------------

mst_length <- function(D) {              # Prim: attach the nearest outside sensor
  inside <- 1; total <- 0
  while (length(inside) < nrow(D)) {
    outside <- setdiff(seq_len(nrow(D)), inside)
    nearest <- apply(D[inside, outside, drop = FALSE], 2, min)
    total   <- total + min(nearest)
    inside  <- c(inside, outside[which.min(nearest)])
  }
  total
}
c(bound = mst_length(D), best = multi$value, ratio = multi$value / mst_length(D))


# Into the Package: SciComp 0.0.13 --------------------------------------------

# (not run on the slide)
# test_that("two_opt_move keeps the cities and changes at most two edges", {
#   set.seed(1)
#   for (i in 1:200) {
#     old <- sample(9); new <- two_opt_move(old)
#     expect_setequal(new, 1:9)
#     expect_lte(length(setdiff(edges(new), edges(old))), 2)
#   }
# })

