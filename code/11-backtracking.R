# MSSC 6000 Scientific Computing: Backtracking
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/11-backtracking.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Eight Queens, and Greedy Is Stuck -------------------------------------------

draw_board <- function(q, n, title = "", next_row = TRUE, cex = 3.4) {
  par(mar = c(2.2, 2.2, 2.5, 0.3))
  plot(NULL, xlim = c(0.5, n + 0.5), ylim = c(n + 0.5, 0.5), axes = FALSE, xlab = "", ylab = "", asp = 1, xaxs = "i", yaxs = "i")
  title(title, cex.main = 1.6)
  for (r in 1:n) for (k in 1:n) rect(k - .5, r - .5, k + .5, r + .5, col = if ((r + k) %% 2) "#D9E6EE" else "white", border = "grey70")
  if (length(q)) text(q, seq_along(q), "\u265B", cex = cex, col = "#003366")
  r <- length(q) + 1
  if (next_row && r <= n) {
    bad <- sapply(1:n, function(k) any(q == k | abs(q - k) == r - seq_along(q)))
    if (any(bad)) points(which(bad), rep(r, sum(bad)), pch = 4, cex = 2.2, lwd = 4, col = "#e36414")
    if (any(!bad)) points(which(!bad), rep(r, sum(!bad)), pch = 16, cex = 1.6, col = "#7FB8CF")
  }
  mtext(1:n, 1, at = 1:n, line = 0.3, cex = 1.3, col = "grey40"); mtext(1:n, 2, at = 1:n, line = 0.3, cex = 1.3, las = 1, col = "grey40")
}
draw_board(c(1, 3, 5, 2, 4), 8, "Row 6: every square is attacked (x)")


# Representation First --------------------------------------------------------

print(c(any_squares = choose(64, 8), one_per_row = 8^8,
        different_columns = factorial(8)), digits = 10)

is_safe <- function(q, col) !any(q == col | abs(q - col) == length(q) + 1 - seq_along(q))
c(is_safe(integer(0), 1), is_safe(c(1, 3), 2), is_safe(c(1, 3), 5))


# n Queens in Eleven Lines ----------------------------------------------------

n_queens <- function(n, all = FALSE) {
  nodes <- 0; found <- list()
  place <- function(q) {                         # q[r] = column of the queen in row r
    nodes <<- nodes + 1
    if (length(q) == n) { found[[length(found) + 1]] <<- q; return(!all) }
    for (col in 1:n)
      if (is_safe(q, col) && place(c(q, col))) return(TRUE)        # TRUE means: stop
    FALSE                                        # no column works: go back
  }
  place(integer(0)); list(solution = do.call(rbind, found), nodes = nodes)
}

first <- n_queens(8); every <- n_queens(8, all = TRUE)
c(first$solution)
c(nodes_first = first$nodes, nodes_all = every$nodes, solutions = nrow(every$solution))


# Watch It Fail, Return, and Succeed ------------------------------------------

nq <- 6; qs <- list()
walk <- function(q) {
  qs[[length(qs) + 1]] <<- q
  if (length(q) == nq) return(TRUE)
  for (k in 1:nq) if (is_safe(q, k) && walk(c(q, k))) return(TRUE)
  FALSE
}
invisible(walk(integer(0)))
key <- sapply(qs, paste, collapse = "-"); dep <- lengths(qs)
par_id <- sapply(qs, function(q) if (length(q)) match(paste(head(q, -1), collapse = "-"), key) else 0L)
xt <- numeric(length(qs)); lf <- 0
for (i in seq_along(qs)) if (!i %in% par_id) { lf <- lf + 1; xt[i] <- lf }
for (i in rev(seq_along(qs))) if (i %in% par_id) xt[i] <- mean(xt[par_id == i])
last_desc <- sapply(seq_along(qs), function(i) { j <- i; repeat { ch <- which(par_id == j); if (!length(ch)) return(j); j <- max(ch) } })
for (s in 3:length(qs)) {
  q <- qs[[s]]; d <- length(q)
  safe <- which(sapply(1:nq, function(k) is_safe(q, k)))
  msg <- if (d == nq) "All rows filled: a solution!" else if (length(safe)) sprintf("Row %d: try column %d", d + 1, safe[1]) else
    sprintf("Row %d: no safe column. Dead end, go back!", d + 1)
  layout(matrix(1:2, 1), widths = c(1, 1.45)); par(oma = c(0, 0, 2.6, 0))
  draw_board(q, nq, cex = 3)
  par(mar = c(0.5, 0.5, 0.5, 0.5))
  plot(NULL, xlim = c(0.4, max(xt) + 0.6), ylim = c(-6.35, 0.3), axes = FALSE, xlab = "", ylab = "")
  up <- seq_len(s); path <- s; while (par_id[path[1]] > 0) path <- c(par_id[path[1]], path)
  e <- up[par_id[up] > 0]
  segments(xt[e], -dep[e], xt[par_id[e]], -dep[par_id[e]], lwd = ifelse(e %in% path, 5, 2), col = ifelse(e %in% path, "#003366", "grey70"))
  dead <- last_desc[up] < s & !(up %in% path) | (up == s & d < nq & !length(safe))
  points(xt[up], -dep[up], pch = 21, cex = 4.2, lwd = 1.5, col = "grey40",
         bg = ifelse(up == s & d == nq, "#FFCC00", ifelse(dead, "#F3B08C", "#A7D5E8")))
  text(xt[up], -dep[up], ifelse(dep[up] == 0, "", sapply(qs[up], function(z) if (length(z)) tail(z, 1) else 0)), cex = 1.35, font = 2)
  mtext(sprintf("Node %d.  %s", s, msg), 3, outer = TRUE, line = 0.4, cex = 1.75, font = 2)
}


# Why Is It Safe to Prune? ----------------------------------------------------

sapply(1:6, function(n) c(n = n, solutions = NROW(n_queens(n, all = TRUE)$solution)))


# Drawing the Search Tree by Hand ---------------------------------------------

rows <- list(); add <- function(q, par, ok, why) { rows[[length(rows) + 1]] <<- list(q = q, par = par, ok = ok, why = why); length(rows) }
grow <- function(q, id) for (k in 1:4) {
  if (length(q) == 4 || (length(q) == 0 && k > 2)) next
  ok <- is_safe(q, k); why <- if (ok) "" else if (k %in% q) "c" else "d"
  j <- add(c(q, k), id, ok, why); if (ok) grow(c(q, k), j)
}
root <- add(integer(0), 0, TRUE, ""); grow(integer(0), root)
pr <- sapply(rows, `[[`, "par"); ok <- sapply(rows, `[[`, "ok"); dp <- sapply(rows, function(z) length(z$q)); wy <- sapply(rows, `[[`, "why")
lab <- sapply(rows, function(z) if (length(z$q)) tail(z$q, 1) else 0); xx <- numeric(length(rows)); lf <- 0
for (i in seq_along(rows)) if (!i %in% pr) { lf <- lf + 1; xx[i] <- lf }
for (i in rev(seq_along(rows))) if (i %in% pr) xx[i] <- mean(xx[pr == i])
par(mar = c(0, 0, 0, 0)); plot(NULL, xlim = c(0.2, lf + 4.2), ylim = c(-4.45, 0.25), axes = FALSE, xlab = "", ylab = "")
e <- which(pr > 0); segments(xx[e], -dp[e], xx[pr[e]], -dp[pr[e]], col = "grey60", lwd = 2)
segments(xx[1], 0, lf + 2.6, -0.93, col = "grey60", lwd = 2, lty = 3); text(lf + 2.4, -1.25, "columns 3, 4:\nmirror image", cex = 1.4, col = "grey40")
sol <- dp == 4 & ok
points(xx[ok], -dp[ok], pch = 21, cex = 5.4, bg = ifelse(sol[ok], "#FFCC00", ifelse(dp[ok] == 0, "white", "#A7D5E8")), lwd = 1.5)
text(xx[ok], -dp[ok], ifelse(dp[ok] == 0, "", lab[ok]), cex = 1.7, font = 2)
points(xx[!ok], -dp[!ok], pch = 4, cex = 1.6, lwd = 3, col = "#e36414"); text(xx[!ok], -dp[!ok] - 0.32, paste0(lab[!ok], wy[!ok]), cex = 1.2, col = "#e36414")
text(xx[sol] + 1.5, -4, "solution (2, 4, 1, 3)", pos = 4, cex = 1.5, font = 2)


# Count the Nodes -------------------------------------------------------------

count <- function(n) {
  s <- n_queens(n, all = TRUE)
  c(n = n, boards = n^n,
    perms = factorial(n), nodes = s$nodes,
    solutions = nrow(s$solution))
}
as.data.frame(t(sapply(4:8, count)))

tb <- t(sapply(4:8, count))
par(mar = c(4.5, 5.8, 0.5, 0.5))
matplot(tb[, "n"], tb[, c("boards", "perms", "nodes")], log = "y", type = "b", pch = 16, lty = 1, lwd = 5, cex = 1.8, las = 1, yaxt = "n",
        col = c("#e36414", "#FFCC00", "#003366"), xlab = "n", ylab = "", cex.lab = 1.6, cex.axis = 1.4)
axis(2, at = 10^(1:7), labels = parse(text = paste0("10^", 1:7)), las = 1, cex.axis = 1.4)
legend("topleft", c("n^n boards", "n! permutations", "backtracking nodes"), col = c("#e36414", "#FFCC00", "#003366"), lwd = 5, bty = "n", cex = 1.5)


# Which Invoices Did This Payment Cover? --------------------------------------

set.seed(6000)
x <- sample(10:99, 14); x
target <- 116


# Two Rules, Switched On and Off ----------------------------------------------

subset_sum <- function(x, target, over = TRUE, under = TRUE) {
  n <- length(x); nodes <- 0; found <- list(); rest <- c(rev(cumsum(rev(x))), 0)
  alive <- function(i, s) (!over || s <= target) && (!under || s + rest[i] >= target)
  visit <- function(i, S, s) {                   # invoices before i are decided
    nodes <<- nodes + 1
    if (i > n) { if (s == target) found[[length(found) + 1]] <<- x[S]; return() }
    if (alive(i + 1, s + x[i])) visit(i + 1, c(S, i), s + x[i])
    if (alive(i + 1, s)) visit(i + 1, S, s)
  }
  visit(1, integer(0), 0); list(found = found, nodes = nodes)
}


# What the Rules and the Order Buy --------------------------------------------

N <- function(x, ...) subset_sum(x, target, ...)$nodes
work <- c("no rule" = N(x, FALSE, FALSE), "too much" = N(x, TRUE, FALSE),
          "both rules" = N(x), "both, small first" = N(sort(x)),
          "both, big first" = N(sort(x, decreasing = TRUE)))
length(subset_sum(x, target)$found)              # solutions, the same for every row

par(mar = c(4, 11, 0.3, 4))
b <- barplot(rev(work), horiz = TRUE, log = "x", xlim = c(100, 1e5), las = 1, col = rev(c("#e36414", "#A7D5E8", "#A7D5E8", "#A7D5E8", "#003366")),
             border = NA, cex.names = 1.5, xaxt = "n", xlab = "nodes visited (log scale)", cex.lab = 1.4)
axis(1, at = 10^(2:5), labels = c("100", "1,000", "10,000", "100,000"), cex.axis = 1.3)
text(rev(work), b, format(rev(work), big.mark = ","), pos = 4, cex = 1.5, font = 2)


# A Pruning Rule That Lies ----------------------------------------------------

y <- c(50, 30, -20, 45)
length(subset_sum(y, 60)$found)                                  # rules on
subset_sum(y, 60, over = FALSE, under = FALSE)$found             # rules off

# (not run on the slide)
# stopifnot(all(x > 0))        # one line that prevents the silent error


# Checking the Activity With Code ---------------------------------------------

after <- list(A = c("C", "D"), B = c("D", "E"), C = "A", D = "E", E = c("B", "D"))
order_samples <- function(first = names(after)) {
  nodes <- 0; found <- character(0)
  run <- function(p) {
    nodes <<- nodes + 1
    if (length(p) == length(after)) { found <<- c(found, toString(p)); return() }
    options <- if (length(p)) after[[tail(p, 1)]] else first
    for (s in setdiff(options, p)) run(c(p, s))
  }
  run(character(0)); list(found = found, nodes = nodes)
}

rbind(plain = order_samples(), look_ahead = order_samples(first = c("A", "C")))


# Eight Sensors, Few Channels -------------------------------------------------

greedy_color <- function(adj, ord = order(-rowSums(adj))) {       # Lecture 7
  color <- integer(nrow(adj))
  for (v in ord) color[v] <- setdiff(1:nrow(adj), color[adj[v, ] == 1])[1]
  color
}
xy <- cbind(c(2.76, .78, 2.69, 2.86, 1.96, .18, 2.98, 1.64), c(.77, .93, 1.97, .29, .78, .13, 1.51, 1.53))

D <- as.matrix(dist(xy))      # xy: km
adj <- (D < 1.25) * 1
diag(adj) <- 0
max(greedy_color(adj))        # Lecture 7

ch <- c("#003366", "#FFCC00", "#A7D5E8", "#F26BAA")
draw_net <- function(col, title) {
  e <- which(adj == 1 & upper.tri(adj), arr.ind = TRUE)
  par(mar = c(0.2, 0.2, 2.5, 0.2)); plot(xy, asp = 1, axes = FALSE, xlab = "", ylab = "", type = "n", main = title, cex.main = 1.7,
                                         xlim = range(xy[, 1]) + c(-.12, .12), ylim = range(xy[, 2]) + c(-.12, .12))
  segments(xy[e[, 1], 1], xy[e[, 1], 2], xy[e[, 2], 1], xy[e[, 2], 2], lwd = 4, col = "grey60")
  points(xy, pch = 21, cex = 8, bg = ch[col], lwd = 2); text(xy, labels = 1:8, cex = 1.9, font = 2, col = ifelse(col == 1, "white", "black"))
}
draw_net(greedy_color(adj), "Greedy coloring: 4 channels")


# Color, Check, Go Back -------------------------------------------------------

color_backtrack <- function(adj, k, symmetry = TRUE) {
  nodes <- 0; solution <- NULL
  paint <- function(col) {                       # vertices 1..length(col) have a color
    nodes <<- nodes + 1; v <- length(col) + 1
    if (v > nrow(adj)) { solution <<- col; return() }
    near <- col[adj[v, seq_along(col)] == 1]                 # colors of the neighbors
    top  <- if (symmetry) min(k, max(0, col) + 1) else k     # see next slide
    for (cl in setdiff(seq_len(top), near)) if (is.null(solution)) paint(c(col, cl))
  }
  paint(integer(0)); list(solution = solution, nodes = nodes)
}

str(c(three = color_backtrack(adj, k = 3), two = color_backtrack(adj, k = 2)))


# Do Not Search the Same Tree Six Times ---------------------------------------

tr <- list(); see <- function(col) {
  tr[[length(tr) + 1]] <<- col; v <- length(col) + 1
  if (v > 8) return(TRUE)
  for (cl in seq_len(min(3, max(0, col) + 1))) if (!cl %in% col[adj[v, seq_along(col)] == 1] && see(c(col, cl))) return(TRUE)
  FALSE
}
invisible(see(integer(0)))
ky <- sapply(tr, paste, collapse = "-"); dd <- lengths(tr); pp <- sapply(tr, function(q) if (length(q)) match(paste(head(q, -1), collapse = "-"), ky) else 0L)
xx <- numeric(length(tr)); lf <- 0
for (i in seq_along(tr)) if (!i %in% pp) { lf <- lf + 1; xx[i] <- lf }
for (i in rev(seq_along(tr))) if (i %in% pp) xx[i] <- mean(xx[pp == i])
par(mar = c(0, 6, 0, 0)); plot(NULL, xlim = c(0.7, lf + 0.3), ylim = c(-8.4, 0.3), axes = FALSE, xlab = "", ylab = "")
e <- which(pp > 0); segments(xx[e], -dd[e], xx[pp[e]], -dd[pp[e]], lwd = 3, col = "grey60")
leaf <- !(seq_along(tr) %in% pp) & dd < 8; points(xx[leaf], -dd[leaf] - 0.62, pch = 4, cex = 1.7, lwd = 4, col = "#e36414")
cl <- sapply(tr, function(q) if (length(q)) tail(q, 1) else NA)
points(xx, -dd, pch = 21, cex = 3.7, bg = ifelse(is.na(cl), "white", ch[cl]), lwd = 1.5)
text(xx[-1], -dd[-1], cl[-1], cex = 1.2, font = 2, col = ifelse(cl[-1] == 1, "white", "black"))
mtext(paste("sensor", 1:8), 2, at = -(1:8), las = 1, line = 0.2, cex = 1.3)

c(plain = color_backtrack(adj, 3, FALSE)$nodes, symmetry = color_backtrack(adj, 3)$nodes)


# The Order of the Vertices ---------------------------------------------------

random_graph <- function(n, p) {
  A <- matrix(0, n, n); A[upper.tri(A)] <- rbinom(n * (n - 1) / 2, 1, p); A + t(A)
}

set.seed(6000)
nodes <- replicate(30, {
  A <- random_graph(14, 0.5); most <- order(-rowSums(A)); k <- 1
  while (is.null(color_backtrack(A[most, most], k + 1)$solution)) k <- k + 1    # k fails
  N <- function(ord, ...) color_backtrack(A[ord, ord], k, ...)$nodes
  c(plain = N(1:14, symmetry = FALSE), symmetry = N(1:14),
    least_connected = N(rev(most)), most_connected = N(most))
})
apply(nodes, 1, median)


# Into the Package: SciComp 0.0.11 --------------------------------------------

# (not run on the slide)
# test_that("color_backtrack agrees with brute force over all colorings", {
#   set.seed(1)
#   for (i in 1:30) for (k in 1:4) {
#     A <- random_graph(6, 0.5); ans <- color_backtrack(A, k)
#     expect_equal(!is.null(ans$solution), colorable_brute(A, k))
#     if (!is.null(ans$solution)) expect_true(valid_coloring(A, ans$solution, k))
#   }
# })

