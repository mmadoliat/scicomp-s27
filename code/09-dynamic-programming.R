# MSSC 6000 Scientific Computing: Dynamic Programming I
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/09-dynamic-programming.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Sixty Cents, Please ---------------------------------------------------------

min_coins_brute <- function(amount, coins) {
  if (amount == 0) return(0)
  usable <- coins[coins <= amount]
  if (length(usable) == 0) return(Inf)
  1 + min(sapply(usable, function(cn) min_coins_brute(amount - cn, coins)))
}
seconds <- sapply(c(19, 22, 25), function(a)
  system.time(min_coins_brute(a, c(1, 3, 4)))[["user.self"]])
setNames(round(seconds, 2), c("19 cents", "22 cents", "25 cents"))      # CPU seconds


# The Smallest Example: Fibonacci ---------------------------------------------

calls <- 0                               # a counter outside the function
fib_naive <- function(n) {
  calls <<- calls + 1
  if (n <= 1) return(n)
  fib_naive(n - 1) + fib_naive(n - 2)
}
count_calls <- function(n) { calls <<- 0; fib_naive(n); calls }
sapply(c(F_5 = 5, F_10 = 10, F_15 = 15, F_20 = 20, F_25 = 25), count_calls)


# Same Question, Asked Again and Again ----------------------------------------

build_tree <- function(n, memo) {        # record the calls in the order they happen
  k <- parent <- depth <- integer(0); type <- character(0); seen <- integer(0)
  visit <- function(m, par, d) {
    id <- length(k) + 1
    k[id] <<- m; parent[id] <<- par; depth[id] <<- d
    known <- m %in% seen
    type[id] <<- if (!known) "new" else if (memo) "lookup" else "again"
    if (m > 1 && !(memo && known)) { visit(m - 1, id, d + 1); visit(m - 2, id, d + 1) }
    seen <<- union(seen, m)
  }
  visit(n, 0L, 0)
  x <- numeric(length(k)); leaf <- 0
  for (id in seq_along(k)) if (!id %in% parent) { leaf <- leaf + 1; x[id] <- leaf }
  for (id in rev(seq_along(k))) if (id %in% parent) x[id] <- mean(x[parent == id])
  data.frame(k, parent, depth, type, x)
}
draw_tree <- function(tr, upto, title) {
  col <- c(new = "#003366", again = "#e36414", lookup = "#FFCC00")
  plot(NULL, xlim = c(0.4, max(tr$x) + 0.6), ylim = c(-5.6, 0.4), axes = FALSE, xlab = "", ylab = "",
       main = title, cex.main = 1.45)
  s <- seq_len(upto)
  e <- s[tr$parent[s] > 0]
  if (length(e)) segments(tr$x[e], -tr$depth[e], tr$x[tr$parent[e]], -tr$depth[tr$parent[e]], col = "grey55", lwd = 2)
  points(tr$x[s], -tr$depth[s], pch = 21, cex = 5.2, bg = col[tr$type[s]],
         col = ifelse(s == upto, "#F26BAA", "white"), lwd = ifelse(s == upto, 5, 1))
  text(tr$x[s], -tr$depth[s], tr$k[s], font = 2, cex = 1.5, col = ifelse(tr$type[s] == "lookup", "black", "white"))
}
tn <- build_tree(6, FALSE); tm <- build_tree(6, TRUE)
verb <- c(new = "for the first time", again = "AGAIN", lookup = "from the cache")
for (s in 1:25) {
  layout(matrix(1:2, 1), widths = c(1.5, 1)); par(mar = c(0, 0.5, 3, 0.5))
  draw_tree(tn, s, sprintf("Naive, call %d: F(%d) %s", s, tn$k[s],
                           if (tn$type[s] == "new") "for the first time" else "computed AGAIN"))
  legend("bottom", c("first time", "computed again", "read from the cache"), pch = 21, pt.cex = 2.6, cex = 1.35,
         pt.bg = c("#003366", "#e36414", "#FFCC00"), bty = "n", horiz = TRUE)
  m <- min(s, nrow(tm))
  draw_tree(tm, m, if (s <= nrow(tm)) sprintf("Memoized, call %d: F(%d) %s", s, tm$k[s], verb[tm$type[s]])
                   else sprintf("Memoized: done after %d calls", nrow(tm)))
}


# Memoization: Look It Up, or Compute and Store -------------------------------

fib_memo <- function(n) {
  memo <- new.env()                      # one notebook shared by all the calls
  f <- function(k) {
    key <- as.character(k)
    if (!is.null(memo[[key]])) return(memo[[key]])      # seen before: look it up
    ans <- if (k <= 1) k else f(k - 1) + f(k - 2)
    memo[[key]] <- ans                                  # first time: write it down
    ans
  }
  f(n)
}

data.frame(naive = fib_naive(20), memo = fib_memo(20), F_80 = fib_memo(80))


# A Notebook Nobody Shares ----------------------------------------------------

fib_broken <- function(n, memo = rep(NA, n + 1)) {
  calls <<- calls + 1
  if (!is.na(memo[n + 1])) return(memo[n + 1])
  ans <- if (n <= 1) n else fib_broken(n - 1, memo) + fib_broken(n - 2, memo)
  memo[n + 1] <- ans                     # changes a local copy, then forgets it
  ans
}
calls <- 0; value <- fib_broken(20)
c(value = value, calls = calls, naive_calls = count_calls(20))


# Bottom-Up: No Recursion at All ----------------------------------------------

fib_table <- function(n) {
  tab <- numeric(n + 1)   # tab[k+1] = F_k
  tab[2] <- 1
  for (k in 2:n)
    tab[k + 1] <- tab[k] + tab[k - 1]
  tab[n + 1]
}
fib_table(25)

fib_two <- function(n) {
  a <- 0; b <- 1          # F_0, F_1
  for (k in 2:n) {
    new <- a + b
    a <- b; b <- new
  }
  b
}
fib_two(25)

tryCatch(fib_memo(1e4), error = function(e) conditionMessage(e))     # depth limit


# Filling the Table, One Amount at a Time -------------------------------------

cset <- c(1, 3, 4); A <- 10
C <- c(0, rep(NA, A)); last <- rep(NA, A + 1)
draw_coins <- function(C, last, now = NA, from = NULL, win = NULL, title = "", path = NULL) {
  par(mar = c(0.5, 5.5, 3, 0.5))
  plot(NULL, xlim = c(-0.5, A + 0.5), ylim = c(-1.75, 3.1), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.7)
  a <- 0:A
  bg <- ifelse(is.na(C), "white", "#A7D5E8"); if (!is.na(now)) bg[now + 1] <- "#FFCC00"
  if (!is.null(path)) bg[path + 1] <- "#FFCC00"
  rect(a - 0.45, -0.4, a + 0.45, 0.4, col = bg, border = "#003366", lwd = 2)
  text(a, 0, ifelse(is.na(C), "", C), cex = 2, font = 2)
  text(a, -0.72, a, cex = 1.5, col = "grey40"); text(a, -1.35, ifelse(is.na(last), "", last), cex = 1.7, col = "#e36414", font = 2)
  text(-0.75, c(0, -0.72, -1.35), c("C[a]", "amount a", "last coin"), xpd = NA, pos = 2, cex = 1.4, col = c("black", "grey40", "#e36414"))
  for (f in from) {
    th <- seq(0, pi, length.out = 40); r <- (now - f) / 2; h <- 0.55 + 0.45 * (now - f)
    best <- f %in% win
    lines((now + f) / 2 + r * cos(th), 0.45 + h * sin(th), lwd = if (best) 6 else 3, col = if (best) "#003366" else "grey65")
  }
  if (is.null(path)) for (f in from) {
    lab <- sprintf("coin %d: %g + 1", now - f, C[f + 1]); xm <- (now + f) / 2; ym <- 0.95 + 0.45 * (now - f) + 0.05
    wd <- strwidth(lab, cex = 1.35, font = 2) / 2 + 0.06
    rect(xm - wd, ym - 0.13, xm + wd, ym + 0.13, col = "white", border = NA)
    text(xm, ym, lab, cex = 1.35, font = if (f %in% win) 2 else 1)
  }
}
draw_coins(C, last, now = 0, title = "Base case: amount 0 needs 0 coins")
for (a in 1:A) {
  from <- a - cset[cset <= a]; val <- C[from + 1] + 1
  C2 <- C; C2[a + 1] <- min(val); win <- from[which.min(val)]
  last[a + 1] <- a - win
  draw_coins(C2, last, a, from, win, sprintf("C[%d] = 1 + min(%s) = %g", a, paste(C[from + 1], collapse = ", "), min(val)))
  C <- C2
}
a <- A; path <- A
while (a > 0) {
  b <- a - last[a + 1]
  draw_coins(C, last, a, from = b, win = b, path = path, title = sprintf("Traceback: at %d the last coin was %d, go to %d", a, last[a + 1], b))
  path <- c(path, b); a <- b
}


# The Same Table in R ---------------------------------------------------------

coin_table <- function(amount, coins) {
  C <- c(0, rep(Inf, amount))            # C[a + 1] = fewest coins for amount a
  last <- integer(amount)                # last[a]  = last coin in a best answer
  for (a in seq_len(amount)) for (cn in coins[coins <= a])
    if (1 + C[a - cn + 1] < C[a + 1]) {
      C[a + 1] <- 1 + C[a - cn + 1]
      last[a] <- cn
    }
  list(C = C, last = last)
}
sapply(coin_table(10, c(1, 3, 4)), paste, collapse = " ")


# From the Value Back to the Coins --------------------------------------------

min_coins <- function(amount, coins) {
  tab <- coin_table(amount, coins); a <- amount; used <- integer(0)
  if (is.infinite(tab$C[amount + 1])) return(list(value = Inf, solution = NULL))
  while (a > 0) { used <- c(used, tab$last[a]); a <- a - tab$last[a] }
  list(value = tab$C[amount + 1], solution = used)
}
str(min_coins(6, c(1, 3, 4)))
min_coins(6, c(4, 5))$value                    # 4 and 5 cannot pay 6


# Is It Right, and Is It Fast? ------------------------------------------------

set.seed(6000)
agree <- replicate(200, {
  coins  <- sort(sample(1:9, 3))                       # random coin system
  amount <- sample(0:14, 1)
  ans    <- min_coins(amount, coins)
  c(value = ans$value == min_coins_brute(amount, coins),
    coins = is.null(ans$solution) || sum(ans$solution) == amount)
})
rowMeans(agree)

c(sixty_cents  = system.time(min_coins(60, c(1, 3, 4)))[["elapsed"]],
  hundred_thousand = system.time(k <- min_coins(1e5, c(1, 3, 4)))[["elapsed"]])


# Checking the Activity With Code ---------------------------------------------

S <- function(y, i, j) sum((y[i:j] - mean(y[i:j]))^2)

cut_series <- function(y, beta) {              # V[j + 1] = lowest cost for y[1..j]
  n <- length(y); V <- numeric(n + 1); start <- integer(n)
  for (j in 1:n) {
    cost     <- sapply(1:j, function(i) V[i] + S(y, i, j) + beta)
    start[j] <- which.min(cost); V[j + 1] <- min(cost)
  }
  j <- n; first <- integer(0)
  while (j > 0) { first <- c(start[j], first); j <- start[j] - 1 }   # traceback
  list(V = V[-1], first = first)
}

str(cut_series(c(1, 3, 8, 8, 2), beta = 3))


# Same Code, Longer Series ----------------------------------------------------

set.seed(6000); y <- rnorm(160, rep(c(0, 3, 1, 4), c(50, 30, 45, 35)))
fit <- cut_series(y, beta = 2 * log(160)); from <- fit$first; to <- c(from[-1] - 1, 160)
par(mar = c(4, 4.5, 0.5, 0.5)); plot(y, pch = 16, col = "#A7D5E8", cex = 1.3, xlab = "time", ylab = "y", cex.lab = 1.4, cex.axis = 1.3)
segments(from - 0.5, mapply(function(a, b) mean(y[a:b]), from, to), to + 0.5, lwd = 6, col = "#e36414")
abline(v = c(50, 80, 125) + 0.5, lty = 2, col = "#003366", lwd = 2)


# Lecture 7's Open Problem: Jobs With Values ----------------------------------

weighted_schedule <- function(start, finish, w) {
  o <- order(finish); start <- start[o]; finish <- finish[o]; w <- w[o]
  p <- findInterval(start, finish)            # how many jobs finish by start[j]?
  V <- numeric(length(w) + 1)                 # V[j + 1] = best value with jobs 1..j
  for (j in seq_along(w)) V[j + 1] <- max(V[j], w[j] + V[p[j] + 1])
  V[length(V)]
}
weighted_schedule(start = c(0, 5, 1), finish = c(4, 9, 8), w = c(3, 3, 20))


# How Different Are Two DNA Strings? ------------------------------------------

s1 <- "GATTACA"; s2 <- "GTTACGA"
chars <- function(s) strsplit(s, "")[[1]]
ham <- sum(chars(s1) != chars(s2))


# Two Indices, One Table ------------------------------------------------------

edit_table <- function(a, b) {
  a <- chars(a); m <- length(a)      # letters
  b <- chars(b); n <- length(b)
  D <- matrix(0, m + 1, n + 1)
  D[, 1] <- 0:m; D[1, ] <- 0:n
  for (i in 1:m) for (j in 1:n) D[i+1, j+1] <-
    min(D[i, j] + (a[i] != b[j]),    # substitute
        D[i, j+1] + 1,               # delete
        D[i+1, j] + 1)               # insert
  D
}

chars <- function(s) strsplit(s, "")[[1]]
edit_distance <- function(a, b)
  tail(c(edit_table(a, b)), 1)
c(ours = edit_distance(s1, s2),
  base_R = drop(adist(s1, s2)))

D <- edit_table(s1, s2); la <- chars(s1); lb <- chars(s2)
i <- length(la); j <- length(lb); path <- rbind(c(i, j))
while (i > 0 || j > 0) {
  if (i > 0 && j > 0 && D[i + 1, j + 1] == D[i, j] + (la[i] != lb[j])) { i <- i - 1; j <- j - 1 }
  else if (i > 0 && D[i + 1, j + 1] == D[i, j + 1] + 1) i <- i - 1 else j <- j - 1
  path <- rbind(path, c(i, j))
}
par(mar = c(0.2, 2.5, 2.8, 0.2))
plot(NULL, xlim = c(-0.5, length(lb) + 0.5), ylim = c(length(la) + 0.5, -0.5), axes = FALSE, xlab = "", ylab = "", asp = 1)
for (r in 0:length(la)) for (cc in 0:length(lb)) {
  on <- any(path[, 1] == r & path[, 2] == cc)
  rect(cc - 0.5, r - 0.5, cc + 0.5, r + 0.5, col = if (on) "#FFCC00" else if (r == 0 || cc == 0) "#E0E0E0" else "white", border = "grey60")
  text(cc, r, D[r + 1, cc + 1], cex = 1.9, font = if (on) 2 else 1)
}
mtext(c("-", lb), 3, at = 0:length(lb), line = 0.2, cex = 2, font = 2, col = "#003366")
mtext(c("-", la), 2, at = 0:length(la), line = 0.6, cex = 2, font = 2, col = "#003366", las = 1)


# Which Barcode Did This Read Come From? --------------------------------------

dna <- c("A", "C", "G", "T")
read_with_errors <- function(code, k = 2) {      # k random edits, then keep 12 letters
  x <- chars(code)
  for (e in 1:k) {
    i <- sample(length(x), 1)
    x <- switch(sample(3, 1), replace(x, i, sample(setdiff(dna, x[i]), 1)), x[-i], append(x, sample(dna, 1), i - 1))
  }
  paste(c(x, sample(dna, k, TRUE))[1:12], collapse = "")
}
hamming <- function(a, b) sum(chars(a) != chars(b))

set.seed(6000)
barcodes <- replicate(8, paste(sample(dna, 12, TRUE), collapse = ""))
truth <- sample(8, 300, replace = TRUE)
reads <- sapply(barcodes[truth], read_with_errors)      # substitute, delete, or insert
nearest <- function(d) sapply(reads, function(r)
  which.min(sapply(barcodes, function(b) d(r, b))))
c(hamming = mean(nearest(hamming) == truth),
  edit    = mean(nearest(edit_distance) == truth))


# Into the Package: SciComp 0.0.9 ---------------------------------------------

# (not run on the slide)
# test_that("min_coins agrees with brute force, and its coins add up", {
#   set.seed(1)
#   for (i in 1:100) {
#     coins <- sample(1:9, 3); amount <- sample(0:14, 1)
#     ans <- min_coins(amount, coins)
#     expect_equal(ans$value, coins_brute(amount, coins))
#     if (is.finite(ans$value)) expect_equal(sum(ans$solution), amount)
#   }
# })

