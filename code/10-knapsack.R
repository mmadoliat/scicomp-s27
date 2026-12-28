# MSSC 6000 Scientific Computing: The Knapsack Problem
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/10-knapsack.html
# Run it from top to bottom in a fresh session.

library(knitr)
library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# One Balloon, Seven Kilograms ------------------------------------------------

w <- c(1, 3, 4, 5)     # kg
v <- c(5, 14, 11, 8)   # value
W <- 7

item_col <- c("#003366", "#A7D5E8", "#FFCC00", "#F26BAA")
draw_items <- function(w, v, W = NA, title = "", names = c("GPS", "camera", "spectrometer", "air sampler")) {
  x <- c(0, cumsum(w)); h <- v / w
  par(mar = c(4.5, 4.8, 2.5, 0.5))
  plot(NULL, xlim = c(0, sum(w)), ylim = c(0, max(h) * 1.12), xlab = "weight (kg)", ylab = "value per kg", bty = "n",
       main = title, cex.lab = 1.5, cex.axis = 1.3, cex.main = 1.6, xaxs = "i", yaxs = "i")
  rect(x[-length(x)], 0, x[-1], h, col = item_col, border = "white", lwd = 3)
  xm <- (x[-1] + x[-length(x)]) / 2
  text(xm, h, names, pos = 3, cex = 1.35, xpd = NA, offset = 0.3)
  text(xm, h / 2, v, cex = 2, font = 2, col = c("white", "black", "black", "black"))
  if (!is.na(W)) abline(v = W, col = "#e36414", lwd = 4, lty = 2)
}
draw_items(w, v, title = "Width = weight, area = value")


# Best Ratio First Is Not Optimal ---------------------------------------------

greedy_ratio <- function(w, v, W) {
  chosen <- integer(0)
  for (i in order(-v / w))                       # best value per kg first
    if (w[i] <= W) { chosen <- c(chosen, i); W <- W - w[i] }
  sort(chosen)
}
g <- greedy_ratio(w, v, W); g
c(weight = sum(w[g]), value = sum(v[g]))


# Row by Row: Every Cell Is a Small Decision ----------------------------------

names4 <- c("GPS", "camera", "spectrometer", "air sampler")
n <- 4; V <- matrix(NA, n + 1, W + 1)
draw_table <- function(V, title, now = NULL, leave = NULL, take = NULL, win = "", gold = NULL) {
  par(mar = c(0.3, 14.5, 4.6, 0.5))
  plot(NULL, xlim = c(-0.5, W + 0.5), ylim = c(n + 0.5, -0.5), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  mtext(title, 3, line = 2.9, at = 2.4, cex = 1.75, font = 2)
  mtext(0:W, 3, at = 0:W, line = 0.2, cex = 1.4, col = "grey40"); mtext("room r", 3, at = -0.62, line = 0.2, cex = 1.3, col = "grey40", adj = 1)
  mtext(c("no items", sprintf("%s (%d kg, %d)", names4, w, v)), 2, at = 0:n, las = 1, line = 0.6, cex = 1.35,
        col = if (is.null(now)) "black" else ifelse(0:n == now[1], "#e36414", "black"))
  for (i in 0:n) for (r in 0:W) {
    hit <- function(p) !is.null(p) && any(p[seq(1, length(p), 2)] == i & p[seq(2, length(p), 2)] == r)
    bg <- if (hit(now) || hit(gold)) "#FFCC00" else if (hit(leave) || hit(take)) "#A7D5E8" else "white"
    rect(r - 0.5, i - 0.5, r + 0.5, i + 0.5, col = bg, border = "grey60")
    if (!is.na(V[i + 1, r + 1])) text(r, i, V[i + 1, r + 1], cex = 1.9, font = if (hit(now) || hit(gold)) 2 else 1)
  }
  ar <- function(p, best) arrows(p[2], p[1] + 0.3, now[2] - 0.12 * sign(now[2] - p[2]), now[1] - 0.3, lwd = if (best) 7 else 3,
                                 col = if (best) "#003366" else "grey60", length = 0.15)
  if (!is.null(leave)) ar(leave, win == "leave")
  if (!is.null(take)) ar(take, win == "take")
}
V[1, ] <- 0
draw_table(V, "Base case: without items every bag is worth 0")
for (i in 1:n) {
  skip <- 0:(w[i] - 1); V[i + 1, skip + 1] <- V[i, skip + 1]
  draw_table(V, sprintf("Row %d, room below %d kg: the %s does not fit, copy the row above", i, w[i], names4[i]),
             gold = c(rbind(i, skip)))
  for (r in w[i]:W) {
    lv <- V[i, r + 1]; tk <- v[i] + V[i, r - w[i] + 1]; V[i + 1, r + 1] <- max(lv, tk)
    draw_table(V, sprintf("%s, room %d:  leave = %g,  take = %d + %g = %g.  %s", names4[i], r, lv, v[i], V[i, r - w[i] + 1], tk,
                          if (tk > lv) "Take it." else "Leave it."), c(i, r), c(i - 1, r), c(i - 1, r - w[i]), if (tk > lv) "take" else "leave")
  }
}
r <- W; gold <- NULL
for (i in n:1) {
  gold <- c(gold, i, r); took <- V[i + 1, r + 1] > V[i, r + 1]
  draw_table(V, sprintf("Traceback, row %d, room %d: %g %s %g above, so the %s %s", i, r, V[i + 1, r + 1], if (took) ">" else "=",
                        V[i, r + 1], names4[i], if (took) "is in the bag" else "stays home"), gold = gold)
  if (took) r <- r - w[i]
}


# Fill the Table in R ---------------------------------------------------------

knapsack_table <- function(w, v, W) {
  V <- matrix(0, length(w) + 1, W + 1)           # V[i + 1, r + 1]: items 1..i, room r
  for (i in seq_along(w)) for (r in 0:W) {
    leave <- V[i, r + 1]
    take  <- if (w[i] <= r) v[i] + V[i, r - w[i] + 1] else -Inf
    V[i + 1, r + 1] <- max(leave, take)
  }
  V
}

V <- knapsack_table(w, v, W); dimnames(V) <- list(0:4, 0:7); V


# Which Items? Walk Back Up ---------------------------------------------------

knapsack_dp <- function(w, v, W) {
  V <- knapsack_table(w, v, W)
  chosen <- integer(0); r <- W
  for (i in length(w):1)
    if (V[i + 1, r + 1] > V[i, r + 1]) {         # better than without item i: taken
      chosen <- c(i, chosen)
      r <- r - w[i]
    }
  list(solution = chosen, value = V[length(w) + 1, W + 1])
}
str(knapsack_dp(w, v, W))


# Checking the Activity With Code ---------------------------------------------

t_h <- c(A = 1, B = 2, C = 4, D = 3); val <- c(3, 5, 8, 7)
tab <- knapsack_table(t_h, val, 6)
dimnames(tab) <- list(c("none", names(t_h)), 0:6); tab

plan <- function(k, hours)                       # use the first k experiments only
  toString(names(t_h)[knapsack_dp(t_h[1:k], val[1:k], hours)$solution])
c(six_hours = plan(3, 6), five_hours = plan(3, 5), with_D = plan(4, 6))


# Referee: All Subsets --------------------------------------------------------

knapsack_brute <- function(w, v, W) {
  z <- as.matrix(expand.grid(rep(list(0:1), length(w))))   # 2^n rows
  max((z %*% v)[z %*% w <= W])
}

set.seed(6000)
ok <- replicate(300, {
  w <- sample(1:10, 8, TRUE); v <- sample(1:20, 8, TRUE); W <- sample(5:40, 1)
  dp <- knapsack_dp(w, v, W); S <- dp$solution
  c(value  = dp$value == knapsack_brute(w, v, W),          # same optimum?
    honest = sum(w[S]) <= W && sum(v[S]) == dp$value,      # is the bag what it claims?
    greedy = sum(v[greedy_ratio(w, v, W)]) == dp$value)
})
rowMeans(ok)


# O(nW) Is Not as Polynomial as It Looks --------------------------------------

best_value <- function(w, v, W) {                # only the value, one row (next slide)
  best <- numeric(W + 1)
  for (i in seq_along(w)[w <= W])
    best <- pmax(best, c(rep(-Inf, w[i]), v[i] + best[1:(W + 1 - w[i])]))
  best[W + 1]
}

set.seed(6000); w30 <- sample(100, 30, TRUE); v30 <- sample(100, 30, TRUE)
sapply(c("W = 1e4" = 1e4, "W = 1e5" = 1e5, "W = 1e6" = 1e6),
       function(W) system.time(best_value(w30, v30, W))[["user.self"]])   # CPU seconds


# One Row Is Enough -----------------------------------------------------------

one_row <- function(w, v, W, backward = TRUE) {
  best <- numeric(W + 1)                         # best[r + 1]: best value for room r
  for (i in seq_along(w)) {
    if (w[i] > W) next
    rooms <- if (backward) W:w[i] else w[i]:W    # which direction is right?
    for (r in rooms)
      best[r + 1] <- max(best[r + 1], v[i] + best[r - w[i] + 1])
  }
  best[W + 1]
}
c(backward = one_row(w, v, W), forward = one_row(w, v, W, backward = FALSE))


# Why the Loop Must Run Backward ----------------------------------------------

old <- c(0, rep(v[1], W)); wi <- w[2]; vi <- v[2]
draw_row <- function(best, fresh, title, now = NA, from = NA, bad = FALSE) {
  par(mar = c(0.3, 8.5, 3, 0.5))
  plot(NULL, xlim = c(-0.5, W + 0.5), ylim = c(-1.3, 2), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.65)
  bg <- ifelse(fresh, "#FFCC00", "#A7D5E8")
  rect(0:W - 0.46, -0.4, 0:W + 0.46, 0.4, col = bg, border = "#003366", lwd = 2)
  text(0:W, 0, best, cex = 2.2, font = 2); text(0:W, -0.68, 0:W, cex = 1.5, col = "grey40")
  text(-0.6, c(0, -0.68), c("best[r]", "room r"), pos = 2, xpd = NA, cex = 1.5, col = c("black", "grey40"))
  legend("bottom", c("old: camera not considered yet", "new: camera already considered"), fill = c("#A7D5E8", "#FFCC00"),
         horiz = TRUE, bty = "n", cex = 1.5, inset = -0.02)
  if (!is.na(now)) {
    th <- seq(pi, 0, length.out = 50); xs <- (now + from) / 2 + (now - from) / 2 * cos(th); ys <- 0.42 + 0.95 * sin(th)
    cl <- if (bad) "#e36414" else "#003366"; lines(xs, ys, lwd = 5, col = cl)
    arrows(xs[49], ys[49], xs[50], ys[50] , lwd = 5, col = cl, length = 0.18)
    text((now + from) / 2, 1.6, if (bad) "reads a NEW value: a second camera!" else "reads an old value", cex = 1.6, font = 2, col = cl)
  }
}
for (dir in c("backward", "forward")) {
  best <- old; fresh <- rep(FALSE, W + 1)
  draw_row(best, fresh, sprintf("%s. The row after the GPS. Next: the camera, %d kg, value %d.", if (dir == "backward") "BACKWARD" else "FORWARD", wi, vi))
  for (r in if (dir == "backward") W:wi else wi:W) {
    src <- r - wi; bad <- fresh[src + 1]; cand <- vi + best[src + 1]
    new <- max(best[r + 1], cand)
    ttl <- sprintf("%s, room %d:  max(%g, %d + %g) = %g", if (dir == "backward") "BACKWARD" else "FORWARD", r, best[r + 1], vi, best[src + 1], new)
    best[r + 1] <- new; fresh[r + 1] <- TRUE
    draw_row(best, fresh, ttl, r, src, bad)
  }
}


# Change One Word: Unbounded --------------------------------------------------

unbounded_brute <- function(w, v, W) {           # try every first item, items can repeat
  fits <- which(w <= W)
  if (length(fits) == 0) return(0)
  max(sapply(fits, function(i) v[i] + unbounded_brute(w, v, W - w[i])))
}
set.seed(6010)
mean(replicate(100, {
  w <- sample(2:7, 3); v <- sample(1:12, 3); W <- sample(5:15, 1)
  one_row(w, v, W, backward = FALSE) == unbounded_brute(w, v, W)
}))


# Real Weights: There Is No Column 2.37 ---------------------------------------

c(ratio = 0.3 / 0.1, index = (1:10)[0.3 / 0.1], integer = as.integer(0.29 * 100))

set.seed(6000)
w <- runif(12, 0.5, 4); v <- round(runif(12, 1, 20), 1); W <- 9
grid <- c("1 kg" = 1, "0.5 kg" = 0.5, "0.1 kg" = 0.1, "0.01 kg" = 0.01)  # column width
rbind(columns = W / grid + 1, exact = knapsack_brute(w, v, W),
      dp = sapply(grid, function(h) knapsack_dp(ceiling(w / h), v, round(W / h))$value))


# When Is a DP Table the Right Tool? ------------------------------------------

cells <- c("kg only" = 101, "kg, liters" = 101^2, "kg, liters, watts" = 101^3, "four limits" = 101^4)
bytes <- cells * 31 * 8
mem <- ifelse(bytes < 1e9, paste(signif(bytes / 1e6, 2), "MB"), paste(signif(bytes / 1e9, 2), "GB"))
kable(data.frame(constraints = names(cells), columns = format(cells, big.mark = ","), check.names = FALSE,
                 "table for 30 items" = mem), row.names = FALSE, align = "lrr")


# Into the Package: SciComp 0.0.10 --------------------------------------------

# (not run on the slide)
# test_that("knapsack_dp matches brute force, and its bag is honest", {
#   set.seed(1)
#   for (i in 1:100) {
#     w <- sample(1:9, 7, TRUE); v <- sample(1:20, 7, TRUE); W <- sample(0:30, 1)
#     ans <- knapsack_dp(w, v, W)
#     expect_equal(ans$value, knapsack_oracle(w, v, W))
#     expect_lte(sum(w[ans$solution]), W)
#     expect_equal(sum(v[ans$solution]), ans$value)
#   }
# })

