# MSSC 6000 Scientific Computing: Branch and Bound
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/12-branch-bound.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Is This Branch Still Worth It? ----------------------------------------------

item <- c("GPS", "camera", "spectrometer", "air sampler")
w <- c(1, 3, 4, 5); v <- c(5, 14, 11, 8); W <- 7
par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0, 10), ylim = c(0.2, 7), axes = FALSE, xlab = "", ylab = "")
nd <- function(x, y, a, b, bg, tc = "black") { rect(x - 1.35, y - 0.55, x + 1.35, y + 0.55, col = bg, border = "#003366", lwd = 3)
  text(x, y + 0.2, a, cex = 1.55, font = 2, col = tc); text(x, y - 0.25, b, cex = 1.25, col = tc) }
segments(c(5, 3, 3), c(6.3, 4.6, 4.6), c(3, 1.4, 4.8), c(4.6, 2.9, 2.9), lwd = 4, col = c("#003366", "grey70", "#003366"))
segments(5, 6.3, 7.6, 4.6, lwd = 4, col = "grey70")
segments(c(4.8, 4.8), 2.9, c(3.9, 5.7), 1.4, lwd = 4, col = "grey70", lty = 3)
nd(5, 6.3, "value 0", "room 7", "white"); nd(3, 4.6, "value 5", "room 6", "#A7D5E8"); nd(7.6, 4.6, "value 0", "room 7", "white")
nd(1.4, 2.9, "value 19", "room 3", "white"); nd(4.8, 2.9, "value 5", "room 6", "#FFCC00")
text(c(3.6, 6.7), 5.6, c("GPS", "no GPS"), cex = 1.4, pos = c(2, 4), col = "grey30"); text(c(1.8, 4.3), 3.85, c("camera", "no camera"), cex = 1.4, pos = c(2, 4), col = "grey30")
text(4.8, 0.95, "?", cex = 4, font = 2, col = "#e36414"); text(8.1, 1.3, "best bag so far: 25", cex = 1.6, font = 2, col = "#003366")


# A Bound From an Easier Problem ----------------------------------------------

x <- c(0, cumsum(w)); h <- v / w
par(mar = c(4.5, 4.8, 2.6, 0.5))
plot(NULL, xlim = c(0, sum(w)), ylim = c(0, 5.7), xlab = "weight (kg)", ylab = "value per kg", bty = "n", xaxs = "i", yaxs = "i",
     main = "Area left of the line = bound", cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.7)
rect(x[-5], 0, x[-1], h, col = "#E0E0E0", border = "white", lwd = 3)
rect(x[-5], 0, pmin(x[-1], W), ifelse(x[-5] < W, h, 0), col = c("#003366", "#A7D5E8", "#FFCC00", NA), border = "white", lwd = 3)
text((x[-1] + x[-5]) / 2, h, item, pos = 3, cex = 1.4, xpd = NA, offset = 0.3)
text(c(0.5, 2.5, 5.5, 10.5), h / 2, c("5", "14", "8.25", "8"), cex = 2, font = 2, col = c("white", "black", "black", "grey55")); text(7.5, h[3] / 2, "2.75", cex = 1.5, col = "grey55")
abline(v = W, col = "#e36414", lwd = 5, lty = 2)


# The Fractional Bound in R ---------------------------------------------------

frac_bound <- function(i, room, w, v) {        # items i..n are undecided, sorted by v/w
  total <- 0
  while (i <= length(w) && w[i] <= room) {     # whole items as long as they fit
    total <- total + v[i]; room <- room - w[i]; i <- i + 1
  }
  if (i <= length(w)) total <- total + v[i] * room / w[i]      # a slice of the next one
  total
}

c(root          = 0 + frac_bound(1, room = 7, w, v),
  gps_no_camera = 5 + frac_bound(3, room = 6, w, v),
  no_gps        = 0 + frac_bound(2, room = 7, w, v))


# The Tree, Node by Node ------------------------------------------------------

log <- list(); best <- 0; bag <- "empty bag"
put <- function(...) { log[[length(log) + 1]] <<- list(...); length(log) }
go <- function(S, room, val, par) {
  i <- length(S); ub <- val + frac_bound(i + 1, room, w, v); new <- val > best
  if (new) { best <<- val; bag <<- paste(item[which(S == 1)], collapse = " + ") }
  cut <- i < 4 && ub <= best
  id <- put(S = S, val = val, ub = ub, par = par, kind = if (i == 4) "leaf" else if (cut) "cut" else "open", new = new, best = best, bag = bag, ok = TRUE)
  if (i == 4 || cut) return(invisible())
  if (w[i + 1] <= room) go(c(S, 1), room - w[i + 1], val + v[i + 1], id) else put(S = c(S, 1), par = id, ok = FALSE)
  go(c(S, 0), room, val, id)
}
go(numeric(0), W, 0, 0)
pr <- sapply(log, `[[`, "par"); ok <- sapply(log, `[[`, "ok"); dp <- sapply(log, function(z) length(z$S))
xx <- numeric(length(log)); lf <- 0
for (i in seq_along(log)) if (!i %in% pr) { lf <- lf + 1; xx[i] <- lf }
for (i in rev(seq_along(log))) if (i %in% pr) xx[i] <- mean(xx[pr == i])
num <- cumsum(ok)
draw_bb <- function(upto, title, z) {
  par(mar = c(0.2, 8.6, 2.9, 0.2))
  plot(NULL, xlim = c(0.35, lf + 0.6), ylim = c(-4.75, 0.5), axes = FALSE, xlab = "", ylab = "", main = "")
  mtext(title, 3, line = 0.8, cex = 1.7, font = 2, at = (lf - 1) / 2)
  mtext(paste0(item, "?"), 2, at = -(1:4) + 0.5, las = 1, line = 0, cex = 1.35, col = "grey40")
  s <- seq_len(upto); e <- s[pr[s] > 0]
  segments(xx[e], -dp[e], xx[pr[e]], -dp[pr[e]], lwd = 3, col = "grey65")
  bad <- s[!ok[s]]
  if (length(bad)) { points(xx[bad], -dp[bad], pch = 4, cex = 2.4, lwd = 5, col = "#e36414"); text(xx[bad], -dp[bad] - 0.36, "too heavy", cex = 1.1, col = "#e36414") }
  for (k in s[ok[s]]) {
    q <- log[[k]]; bg <- if (k == z) "#FFCC00" else if (q$new && q$val == log[[z]]$best) "#003366" else if (q$kind == "cut") "#F3B08C" else "#A7D5E8"
    rect(xx[k] - 0.43, -dp[k] - 0.33, xx[k] + 0.43, -dp[k] + 0.33, col = bg, border = "grey30", lwd = if (k == z) 4 else 1.5)
    tc <- if (bg == "#003366") "white" else "black"
    text(xx[k], -dp[k] + 0.13, q$val, cex = 1.55, font = 2, col = tc); text(xx[k], -dp[k] - 0.16, sprintf("max %.4g", q$ub), cex = 1.1, col = tc)
  }
  text(lf - 0.7, 0.2, sprintf("incumbent: %g", log[[z]]$best), cex = 1.7, font = 2, col = "#003366"); text(lf - 0.7, -0.18, log[[z]]$bag, cex = 1.3, col = "#003366")
}
for (k in which(ok)) {
  q <- log[[k]]; after <- k; while (after < length(log) && !ok[after + 1]) after <- after + 1
  what <- if (q$kind == "leaf") sprintf("all items decided, value %g", q$val) else if (q$new && q$kind == "cut") sprintf("value %g, new incumbent. Bound %.4g: nothing better below, cut", q$val, q$ub) else
    if (q$kind == "cut") sprintf("bound %.4g is not above %g. Cut!", q$ub, q$best) else if (q$new) sprintf("value %g is a new incumbent. Bound %.4g: branch", q$val, q$ub) else
      sprintf("bound %.4g is above the incumbent %g: branch", q$ub, q$best)
  draw_bb(after, sprintf("Node %d: %s", num[k], what), k)
}
draw_bb(length(log), sprintf("Every branch is finished or cut: %g is optimal, proved with %d nodes", best, sum(ok)), which(sapply(log, function(z) z$ok && z$val == 25))[1])


# Eleven Lines of R -----------------------------------------------------------

knapsack_bb <- function(w, v, W, bound = frac_bound, best = 0) {   # items sorted by v/w
  n <- length(w); bag <- integer(0); nodes <- 0
  visit <- function(i, S, room, val) {           # items 1..i decided, S = chosen
    nodes <<- nodes + 1
    if (val > best) { best <<- val; bag <<- S }                       # new incumbent
    if (i == n || val + bound(i + 1, room, w, v) <= best) return()    # hopeless: cut
    if (w[i + 1] <= room) visit(i + 1, c(S, i + 1), room - w[i + 1], val + v[i + 1])
    visit(i + 1, S, room, val)                                        # leave item i + 1
  }
  visit(0, integer(0), W, 0); list(solution = bag, value = best, nodes = nodes)
}

str(knapsack_bb(w, v, W))


# Right on Random Instances ---------------------------------------------------

knapsack_brute <- function(w, v, W) {
  z <- as.matrix(expand.grid(rep(list(0:1), length(w)))); max((z %*% v)[z %*% w <= W])
}

random_instance <- function(n) {
  w <- sample(20, n, TRUE); v <- sample(20, n, TRUE); o <- order(-v / w)
  list(w = w[o], v = v[o], W = sum(w) %/% 2)
}
bb    <- function(p, ...) knapsack_bb(p$w, p$v, p$W, ...)
brute <- function(p) knapsack_brute(p$w, p$v, p$W)                # Lectures 6 and 10

set.seed(6000)
cases <- replicate(500, random_instance(8), simplify = FALSE)
c(correct      = mean(sapply(cases, function(p) bb(p)$value == brute(p))),
  median_nodes = median(sapply(cases, function(p) bb(p)$nodes)),
  most_nodes   = max(sapply(cases, function(p) bb(p)$nodes)), full_tree = 2^9 - 1)


# A Bound That Lies -----------------------------------------------------------

greedy_fill <- function(i, room, w, v) {
  total <- 0
  for (j in seq_along(w)) if (j >= i && w[j] <= room) {
    total <- total + v[j]; room <- room - w[j]
  }
  total
}
p2 <- list(w = c(1, 4, 4, 6), v = c(10, 10, 9, 13), W = 8)
c(greedy = bb(p2, greedy_fill)$value, fractional = bb(p2)$value)

mean(sapply(cases, function(p) bb(p, greedy_fill)$value < brute(p)))  # share wrong


# Test the Bound, Not Only the Answer -----------------------------------------

never_too_low <- function(bound, p) {
  n <- length(p$w); i <- sample(2:n, 1); room <- sample(0:p$W, 1)    # a random node
  rest <- i:n
  bound(i, room, p$w, p$v) >= knapsack_brute(p$w[rest], p$v[rest], room) - 1e-9
}
sum_bound <- function(i, room, w, v) sum(v[seq_along(v) >= i])       # ignore weights
set.seed(6012)
sapply(list(fractional = frac_bound, sum = sum_bound, greedy = greedy_fill),
       function(b) mean(sapply(cases, function(p) never_too_low(b, p))))


# Loose or Tight? -------------------------------------------------------------

hard_instance <- function(n) {                   # value close to weight: ratios are similar
  w <- sample(10:60, n, TRUE); v <- w + sample(0:20, n, TRUE); o <- order(-v / w)
  list(w = w[o], v = v[o], W = sum(w) %/% 2)
}
set.seed(6000); ns <- seq(6, 16, 2)
med <- sapply(ns, function(n) {
  m <- replicate(15, { p <- hard_instance(n); c(bb(p, sum_bound)$nodes, bb(p)$nodes) })
  c(full = 2^(n + 1) - 1, sum = median(m[1, ]), frac = median(m[2, ]))
})
par(mar = c(4.5, 6, 0.5, 13))
matplot(ns, t(med), log = "y", type = "b", pch = 16, lty = 1, lwd = 5, cex = 1.8, col = c("#e36414", "#A7D5E8", "#003366"), las = 1,
        xlab = "number of items n", ylab = "", cex.lab = 1.6, cex.axis = 1.4, yaxt = "n")
axis(2, at = 10^(1:5), labels = format(10^(1:5), big.mark = ",", scientific = FALSE, trim = TRUE), las = 1, cex.axis = 1.4); mtext("nodes visited", 2, line = 5, cex = 1.6)
text(16.5, med[, 6], c("full tree", "sum bound", "fractional bound"), pos = 4, xpd = NA, cex = 1.5, font = 2, col = c("#e36414", "#5BA3BF", "#003366"))


# An AI Made It Faster. Is It Still Right? ------------------------------------

ai_floor <- function(i, room, w, v) floor(frac_bound(i, room, w, v))
ai_old <- knapsack_bb(w, v, W); ai_new <- knapsack_bb(w, v, W, bound = ai_floor)
stopifnot(identical(ai_old$solution, ai_new$solution))


# Checking the Activity: The Bound --------------------------------------------

hours <- rbind(c(6, 2, 5, 4), c(5, 8, 7, 8), c(3, 7, 2, 1), c(6, 5, 7, 2))
lower <- function(a) {                       # a = repairs of technicians 1..length(a)
  i <- length(a); done <- sum(hours[cbind(seq_len(i), a)])
  if (i == 4) return(done)
  done + sum(apply(hours[(i + 1):4, setdiff(1:4, a), drop = FALSE], 1, min))
}
sapply(list(empty = integer(0), rep_1 = 1, rep_2 = 2, rep_3 = 3, rep_4 = 4), lower)


# Checking the Activity: The Search -------------------------------------------

assign_bb <- function(best = Inf) {
  nodes <- 0; plan <- NULL
  visit <- function(a) {
    nodes <<- nodes + 1; lb <- lower(a)
    if (lb >= best) return()                 # minimize: cut if the bound is not below
    if (length(a) == 4) { best <<- lb; plan <<- a }
    else for (j in setdiff(1:4, a)) visit(c(a, j))
  }
  visit(integer(0)); list(plan = toString(plan), hours = best, nodes = nodes)
}
rbind(start_at_15 = assign_bb(15), start_empty = assign_bb())


# Best First in R -------------------------------------------------------------

best_first <- function(w, v, W) {                             # items sorted by v/w
  node <- function(i, room, val)
    c(i = i, room = room, val = val, ub = val + frac_bound(i + 1, room, w, v))
  open <- rbind(node(0, W, 0)); best <- 0; path <- NULL
  while (nrow(open) > 0 && max(open[, "ub"]) > best) {
    k <- which.max(open[, "ub"]); p <- as.list(open[k, ]); open <- open[-k, , drop = FALSE]
    i <- p$i + 1; best <- max(best, p$val + greedy_fill(i, p$room, w, v))    # a legal bag
    path <- rbind(path, c(best = best, ub = p$ub, open = nrow(open) + 1))
    for (z in 1:0) if (i <= length(w) && z * w[i] <= p$room)                 # take, leave
      open <- rbind(open, node(i, p$room - z * w[i], p$val + z * v[i]))
  }
  list(value = best, nodes = nrow(path), path = as.data.frame(path))
}


# Same Answer, Different Work -------------------------------------------------

set.seed(6000)
runs <- replicate(20, {
  p <- hard_instance(30)                     # 30 items, value = weight + 0 to 20
  start <- greedy_fill(1, p$W, p$w, p$v)
  dfs <- bb(p); bf <- best_first(p$w, p$v, p$W); stopifnot(dfs$value == bf$value)
  c(depth_first = dfs$nodes, with_greedy_start = bb(p, best = start)$nodes,
    best_first = bf$nodes, max_open = max(bf$path$open))
})
apply(runs, 1, median)


# Stop Early, With a Guarantee ------------------------------------------------

set.seed(6021); wg <- sample(10:100, 40, TRUE); vg <- wg + 10; og <- order(-vg / wg)
bf <- best_first(wg[og], vg[og], sum(wg) %/% 2); pa <- bf$path; k <- seq_len(nrow(pa)); gap <- (pa$ub - pa$best) / pa$best
par(mar = c(4.5, 6, 0.5, 0.5))
plot(NULL, log = "x", xlim = c(1, 12000), xaxt = "n", ylim = range(pa$best, pa$ub) + c(-7, 3), xlab = "nodes visited (log scale)", ylab = "", cex.lab = 1.5, cex.axis = 1.3, las = 1)
mtext("value", 2, line = 4.2, cex = 1.5); axis(1, at = 10^(0:4), labels = c("1", "10", "100", "1,000", "10,000"), cex.axis = 1.3)
polygon(c(k, rev(k)), c(pa$ub, rev(pa$best)), col = "#FFCC0066", border = NA)
lines(k, pa$ub, type = "s", lwd = 5, col = "#e36414"); lines(k, pa$best, type = "s", lwd = 5, col = "#003366")
text(1.2, 1291, "best open bound: nothing can be better", pos = 4, cex = 1.5, font = 2, col = "#e36414")
text(1.2, 1249.5, "incumbent: this bag we already have", pos = 4, cex = 1.5, font = 2, col = "#003366")


# Dynamic Programming or Branch and Bound? ------------------------------------

set.seed(6000)
w <- runif(40, 10, 100); v <- w * runif(40, 0.8, 1.2); o <- order(-v / w)
knapsack_bb(w[o], v[o], sum(w) / 2)$nodes

n <- seq(8, 16, 2)
even <- function(n) knapsack_bb(rep(2, n), rep(2, n), n + 1)$nodes
rbind(n = n, bb_nodes = sapply(n, even), dp_cells = (n + 1) * (n + 2))


# Into the Package: SciComp 0.0.12 --------------------------------------------

# (not run on the slide)
# test_that("both bounds agree with brute force and with dynamic programming", {
#   set.seed(1)
#   for (i in 1:100) {
#     w <- sample(1:12, 8, TRUE); v <- sample(1:20, 8, TRUE); W <- sample(0:50, 1)
#     frac <- knapsack_bb(w, v, W); loose <- knapsack_bb(w, v, W, bound = "sum")
#     expect_equal(c(frac$value, loose$value), rep(knapsack_dp(w, v, W)$value, 2))
#     expect_lte(sum(w[frac$solution]), W)
#     expect_lte(frac$nodes, loose$nodes)
#   }
# })

