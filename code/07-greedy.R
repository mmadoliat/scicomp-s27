# MSSC 6000 Scientific Computing: Greedy Algorithms
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/07-greedy.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# One Telescope, Too Many Requests --------------------------------------------

jobs <- data.frame(name = LETTERS[1:8], start = c(1, 3, 0, 5, 3, 5, 6, 8),
                   finish = c(4, 5, 6, 7, 9, 9, 10, 11))
draw_jobs <- function(jobs, state = rep("open", nrow(jobs)), now = NA, title = "",
                      label = jobs$name, cex = 1.5) {
  col <- c(open = "#A7D5E8", chosen = "#003366", rejected = "#E0E0E0", current = "#FFCC00")
  n <- nrow(jobs); y <- n:1
  par(mar = c(4, 1, 2.5, 1))
  plot(NULL, xlim = range(0, jobs$finish), ylim = c(0.4, n + 0.6), yaxt = "n", ylab = "",
       xlab = "time", main = title, cex.lab = 1.4, cex.axis = 1.3, cex.main = 1.5, bty = "n")
  abline(v = pretty(c(0, jobs$finish)), col = "grey90")
  if (!is.na(now)) { rect(par("usr")[1], 0.4, now, n + 0.6, col = "#00336618", border = NA)
                     abline(v = now, col = "#e36414", lwd = 3, lty = 2) }
  rect(jobs$start, y - 0.35, jobs$finish, y + 0.35, col = col[state], border = "white", lwd = 2)
  text((jobs$start + jobs$finish) / 2, y, label, cex = cex, font = 2,
       col = ifelse(state == "chosen", "white", ifelse(state == "rejected", "grey60", "black")))
}
draw_jobs(jobs, title = "Requests for one telescope night")


# Making Change: The Rule Everybody Uses --------------------------------------

greedy_change <- function(amount, coins) {
  coins <- sort(coins, decreasing = TRUE)
  used  <- integer(0)
  for (coin in coins) {
    k <- amount %/% coin                 # how many of this coin fit?
    used   <- c(used, rep(coin, k))
    amount <- amount - k * coin
  }
  if (amount > 0) NULL else used         # NULL: no exact change found
}
greedy_change(41, coins = c(1, 5, 10, 25))


# One Counterexample Is Enough ------------------------------------------------

greedy_change(6, coins = c(1, 3, 4))

greedy_change(6, coins = c(3, 4))        # and this time greedy fails completely


# Try to Break Your Own Rule --------------------------------------------------

min_coins <- function(amount, coins) {       # brute force: try every first coin
  if (amount == 0) return(0)
  usable <- coins[coins <= amount]
  if (length(usable) == 0) return(Inf)
  1 + min(sapply(usable, function(cn) min_coins(amount - cn, coins)))
}
amounts <- 1:15
greedy  <- sapply(amounts, function(a) length(greedy_change(a, c(1, 3, 4))))
best    <- sapply(amounts, min_coins, coins = c(1, 3, 4))
amounts[greedy > best]                       # every amount where greedy loses


# One Function, Many Rules ----------------------------------------------------

interval_schedule <- function(start, finish, rule = c("finish", "start", "duration")) {
  rule <- match.arg(rule)
  stopifnot(length(start) == length(finish), all(finish > start))
  key    <- switch(rule, finish = finish, start = start, duration = finish - start)
  chosen <- integer(0)
  for (j in order(key)) {
    compatible <- all(finish[j] <= start[chosen] | finish[chosen] <= start[j])
    if (compatible) chosen <- c(chosen, j)
  }
  sort(chosen)
}

sapply(c("start", "duration", "finish"), function(r)
  paste(jobs$name[interval_schedule(jobs$start, jobs$finish, r)], collapse = " "))


# Breaking "Earliest Start" and "Shortest Job" --------------------------------

par(mfrow = c(1, 2))
ce1 <- data.frame(name = LETTERS[1:5], start = c(0, 1, 3.5, 6, 8.5), finish = c(11, 3, 5.5, 8, 10.5))
draw_jobs(ce1, c("chosen", rep("rejected", 4)), title = "Earliest start: 1 job instead of 4")
ce2 <- data.frame(name = LETTERS[1:3], start = c(0, 4.4, 5.5), finish = c(5, 6.1, 10.5))
draw_jobs(ce2, c("rejected", "chosen", "rejected"), title = "Shortest duration: 1 job instead of 2")


# Earliest Finish, Step by Step -----------------------------------------------

ord <- order(jobs$finish); jb <- jobs[ord, ]
state <- rep("open", 8); last <- -Inf
draw_jobs(jb, state, title = "Jobs sorted by finish time. Nothing decided yet.")
for (j in 1:8) {
  st <- state; st[j] <- "current"
  ok <- jb$start[j] >= last
  draw_jobs(jb, st, now = if (is.finite(last)) last else NA,
            title = sprintf("Job %s starts at %g. The instrument is free %s. %s", jb$name[j], jb$start[j],
                            if (is.finite(last)) paste("from", last) else "all night", if (ok) "Accept!" else "Conflict: reject."))
  if (ok) { state[j] <- "chosen"; last <- jb$finish[j] } else state[j] <- "rejected"
}
draw_jobs(jb, state, now = last, title = sprintf("Done: accepted %s", paste(jb$name[state == "chosen"], collapse = ", ")))


# A Faster Implementation -----------------------------------------------------

earliest_finish <- function(start, finish) {
  chosen <- logical(length(start)); free_from <- -Inf
  for (j in order(finish)) if (start[j] >= free_from) {
    chosen[j] <- TRUE
    free_from <- finish[j]
  }
  which(chosen)
}
with(jobs, identical(earliest_finish(start, finish), interval_schedule(start, finish)))

n <- 1e6; set.seed(6000); s <- runif(n, 0, 1e6); f <- s + rexp(n, 1 / 5)
sec <- system.time(k <- length(earliest_finish(s, f)))[["elapsed"]]
data.frame(jobs = n, seconds = sec, accepted = k)


# Checking the Activity With Code ---------------------------------------------

max_lateness <- function(ord, t, d) max(0, cumsum(t[ord]) - d[ord])
t <- c(1, 2, 2, 4); d <- c(9, 4, 7, 6)
rules <- list(shortest = order(t), slack = order(d - t), deadline = order(d))
sapply(rules, max_lateness, t = t, d = d)

perms <- function(v) {
  if (length(v) <= 1) return(list(v))
  do.call(c, lapply(seq_along(v), function(i)
    lapply(perms(v[-i]), function(p) c(v[i], p))))
}
table(max_lateness = sapply(perms(1:4), max_lateness, t = t, d = d))


# The Exchange Argument -------------------------------------------------------

par(mar = c(3, 7.5, 0.5, 1))
plot(NULL, xlim = c(0, 14), ylim = c(0.5, 2.6), axes = FALSE, xlab = "", ylab = "")
axis(1, cex.axis = 1.3); text(-0.3, c(2, 1), c("optimal", "exchanged"), xpd = NA, pos = 2, cex = 1.5)
bar <- function(a, b, y, lab, col, tc = "black") { rect(a, y - .28, b, y + .28, col = col, border = "white"); text((a + b) / 2, y, lab, cex = 1.5, col = tc) }
bar(1.5, 5, 2, expression(o[1]), "#A7D5E8"); bar(5.5, 8, 2, expression(o[2]), "#A7D5E8"); bar(9, 13, 2, expression(o[3]), "#A7D5E8")
bar(0.5, 3.5, 1, expression(g[1]), "#003366", "white"); bar(5.5, 8, 1, expression(o[2]), "#A7D5E8"); bar(9, 13, 1, expression(o[3]), "#A7D5E8")
abline(v = c(3.5, 5), col = "#e36414", lty = 2, lwd = 2)


# An Oracle for Small Instances -----------------------------------------------

schedule_brute <- function(start, finish) {
  n <- length(start); best <- integer(0)
  for (mask in 0:(2^n - 1)) {
    S <- which(bitwAnd(mask, 2^(0:(n - 1))) > 0)
    S <- S[order(start[S])]
    feasible <- length(S) < 2 || all(finish[head(S, -1)] <= start[tail(S, -1)])
    if (feasible && length(S) > length(best)) best <- S
  }
  best
}
jobs$name[schedule_brute(jobs$start, jobs$finish)]


# A Tournament of Rules -------------------------------------------------------

set.seed(6000)
rules <- c("finish", "start", "duration")
wins <- replicate(200, {
  s <- sample(0:20, 9, replace = TRUE)
  f <- s + sample(1:7, 9, replace = TRUE)
  best <- length(schedule_brute(s, f))
  sapply(rules, function(r) length(interval_schedule(s, f, r)) == best)
})
rowMeans(wins)


# Change the Objective, Lose the Guarantee ------------------------------------

s <- c(0, 5, 1); f <- c(4, 9, 8)
w <- c(3, 3, 20)
g <- interval_schedule(s, f)
c(greedy = sum(w[g]),
  best = max(w[1] + w[2], w[3]))

draw_jobs(data.frame(name = 1:3, start = s, finish = f), c("chosen", "chosen", "rejected"),
          label = c("A: value 3", "B: value 3", "C: value 20"), title = "Greedy earns 6, not 20")


# Greedy as a Heuristic: Graph Coloring ---------------------------------------

edges <- rbind(c(1,2), c(1,3), c(2,3), c(3,4), c(4,5), c(4,6), c(5,6), c(2,7), c(6,7))
A <- matrix(0, 7, 7); A[edges] <- 1; A <- A + t(A)

greedy_color <- function(
    adj, ord = order(-rowSums(adj))) {
  color <- integer(nrow(adj))
  for (v in ord) {
    taken    <- color[adj[v, ] == 1]
    color[v] <- setdiff(1:nrow(adj), taken)[1]
  }
  color
}
greedy_color(A)

xy <- cbind(c(0, 0, 1, 2, 3, 3, 1.5), c(2, 0.6, 1.4, 1.4, 2.2, 0.8, -0.3)); cl <- greedy_color(A)
par(mar = c(0, 0, 0, 0)); plot(xy, axes = FALSE, xlab = "", ylab = "", type = "n", xlim = c(-.3, 3.3), ylim = c(-.6, 2.5))
segments(xy[edges[, 1], 1], xy[edges[, 1], 2], xy[edges[, 2], 1], xy[edges[, 2], 2], lwd = 3, col = "grey60")
points(xy, pch = 21, cex = 8, bg = c("#003366", "#FFCC00", "#A7D5E8", "#F26BAA")[cl], lwd = 2)
text(xy, labels = 1:7, cex = 1.8, font = 2, col = c("white", rep("black", 3))[cl])


# Into the Package: SciComp 0.0.7 ---------------------------------------------

# (not run on the slide)
# test_that("earliest finish matches brute force on small instances", {
#   set.seed(1)
#   for (i in 1:50) {
#     s <- sample(0:15, 8, replace = TRUE); f <- s + sample(1:6, 8, replace = TRUE)
#     expect_length(interval_schedule(s, f), length(schedule_brute(s, f)))
#   }
# })

