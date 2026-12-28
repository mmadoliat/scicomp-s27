# MSSC 6000 Scientific Computing: Simulated Annealing
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/14-annealing.html
# Run it from top to bottom in a fresh session.

library(knitr)
library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# A Climber in the Wrong Valley -----------------------------------------------

cost <- function(i) { x <- i / 10; 0.07 * (x - 8)^2 + 1.5 * cos(2.4 * x) + 1.1 * sin(1.1 * x + 0.3) }
dial <- 0:120
goal <- dial[which.min(cost(dial))]
step_dial <- function(i) { j <- i + sample(c(-6:-1, 1:6), 1); if (j < 0 || j > 120) i else j }
climb <- function(i, iters = 1500) {
  for (k in seq_len(iters)) { j <- step_dial(i); if (cost(j) <= cost(i)) i <- j }
  i
}
draw_valley <- function(title = "", ylim = c(-3, 8)) {
  plot(dial, cost(dial), type = "n", ylim = ylim, xlab = "dial setting", ylab = "cost", main = title,
       cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6, bty = "l")
  polygon(c(0, dial, 120), c(-20, cost(dial), -20), col = "#A7D5E855", border = NA)
  lines(dial, cost(dial), lwd = 4, col = "#003366")
}
set.seed(6014)
ends <- replicate(200, climb(sample(dial, 1)))
from15 <- replicate(200, climb(15))

par(mar = c(4.5, 5, 1, 1)); draw_valley()
points(15, cost(15), pch = 21, cex = 3.4, bg = "#FFCC00", col = "#003366", lwd = 2); text(19, cost(15) - 0.9, "start", cex = 1.5)
points(goal, cost(goal), pch = 8, cex = 2.6, lwd = 3, col = "#e36414")


# The Metropolis Rule ---------------------------------------------------------

accept <- function(worse_by, temp) worse_by <= 0 || runif(1) < exp(-worse_by / temp)


# How Often Is "Sometimes"? ---------------------------------------------------

delta <- c(1, 2, 5, 10)
temp  <- c(10, 5, 2, 0.5)
p <- outer(delta, temp,
           function(d, t) exp(-d / t))
dimnames(p) <- list(worse_by = delta,
                    T = temp)
round(p, 3)

par(mar = c(4.5, 5, 0.5, 1))
d <- seq(0, 12, length.out = 200); cols <- c("#e36414", "#F26BAA", "#A7D5E8", "#003366")
plot(NULL, xlim = c(0, 12), ylim = c(0, 1), xlab = "how much worse?", ylab = "acceptance probability", cex.lab = 1.6, cex.axis = 1.5, bty = "l")
for (k in 1:4) lines(d, exp(-d / temp[k]), lwd = 6, col = cols[k])
legend("topright", paste("T =", temp), lwd = 6, col = cols, cex = 1.5, bty = "n")


# The Code --------------------------------------------------------------------

simulated_anneal <- function(init, score, tweak, temp0, cooling, max_iter, ...) {
  current <- best <- init;  value <- best_value <- score(init, ...);  temp <- temp0
  trace <- numeric(max_iter)
  for (i in seq_len(max_iter)) {
    candidate <- tweak(current);  new_value <- score(candidate, ...)
    if (accept(new_value - value, temp)) { current <- candidate; value <- new_value }
    if (value < best_value) { best <- current; best_value <- value }
    trace[i] <- value;  temp <- temp * cooling
  }
  list(solution = best, value = best_value, evals = max_iter + 1, trace = trace)
}

set.seed(6000)
fit <- simulated_anneal(15, cost, step_dial, temp0 = 5, cooling = 0.998, max_iter = 1500)
c(solution = fit$solution, cost = fit$value, true_minimum = goal)


# Annealing, Step by Step -----------------------------------------------------

set.seed(6000)                                    # same seed as the run on the previous slide
i <- 15; best <- i; temp <- 5; log <- NULL
for (k in 1:1500) {
  j <- step_dial(i); d <- cost(j) - cost(i)
  ok <- accept(d, temp); from <- i
  if (ok) i <- j
  if (cost(i) < cost(best)) best <- i
  log <- rbind(log, c(k, from, j, d, ok, i, best, temp)); temp <- temp * 0.998
}
colnames(log) <- c("k", "from", "cand", "d", "ok", "now", "best", "temp"); log <- as.data.frame(log)
stopifnot(identical(log$best[1500], fit$solution))
draw_anneal <- function(at, cand = NULL, best, temp, title) {
  layout(matrix(1:2, 1), widths = c(6, 1))
  par(mar = c(4.5, 5, 2.5, 0.5)); draw_valley(title, ylim = c(-6.5, 8))
  w <- exp(-(cost(dial) - min(cost(dial))) / temp); w <- w / sum(w)
  polygon(c(0, dial, 120), c(-6.9, -6.9 + 18 * w, -6.9), col = "#FFCC00", border = "#e36414")
  points(best, cost(best), pch = 8, cex = 2.4, lwd = 3, col = "#e36414")
  if (!is.null(cand)) points(cand, cost(cand), pch = 21, cex = 2.6, col = "#F26BAA", bg = "white", lwd = 4)
  points(at, cost(at), pch = 21, cex = 3.2, bg = "#FFCC00", col = "#003366", lwd = 2)
  par(mar = c(4.5, 4, 2.5, 0.5))
  barplot(temp, ylim = c(0, 5), col = "#e36414", border = NA, main = sprintf("T = %.2f", temp), cex.main = 1.5, cex.axis = 1.3, las = 1)
}
draw_anneal(15, NULL, 15, 5, "Start at 15. Gold area: where a long run at this temperature would be.")
worse <- log$k[log$d > 0.4 & log$ok == 1]
show <- sort(unique(c(1:3, 8, 20, 40, 80, 130, 200, 300, 420, 560, 700, 850, 1000, 1200, 1350, 1499)))
near <- function(k) {
  if (k > 3 && k < 600 && k %% 100 != 0) return(worse[which.min(abs(worse - k))])   # an accepted worse step
  cand <- log$k[log$d != 0 & abs(log$k - k) <= 6]; cand[which.max(abs(log$d[cand]) - 0.02 * abs(cand - k))] }
for (k in unique(sapply(show, near))) {
  L <- log[k, ]
  what <- if (L$d <= 0) "not worse: accept" else
    sprintf("worse by %.2f, %s: %s", L$d, if (exp(-L$d / L$temp) < 0.005) "p < 0.01" else sprintf("p = %.2f", exp(-L$d / L$temp)), if (L$ok == 1) "accepted" else "rejected")
  draw_anneal(L$from, L$cand, L$best, L$temp, sprintf("Iteration %d: %s", L$k, what))
}
draw_anneal(log$now[1500], NULL, log$best[1500], log$temp[1500], sprintf("Stop after 1500 iterations. Best setting: %d", log$best[1500]))


# Cooling Too Fast Is Hill Climbing -------------------------------------------

set.seed(6014)
alphas <- c(0.9, 0.99, 0.995, 0.998, 0.999)
result <- sapply(alphas, function(a) {
  runs <- replicate(100, {
    fit <- simulated_anneal(15, cost, step_dial, 5, a, 1500)
    c(last = fit$trace[1500], best = fit$value) <= cost(goal) + 0.1
  })
  c(final_temp = 5 * a^1500, rowMeans(runs))
})
colnames(result) <- alphas; round(result, 3)


# A Search Space With Six Solutions -------------------------------------------

transition <- function(f, temp, n = length(f)) {
  P <- matrix(0, n, n)
  for (i in 1:n) for (j in c(i %% n + 1, (i - 2) %% n + 1))     # the two neighbors
    P[i, j] <- 0.5 * min(1, exp(-(f[j] - f[i]) / temp))
  P + diag(1 - rowSums(P))                                      # rejected: stay
}
f <- c(3, 1, 2, 0, 2, 4);  round(transition(f, temp = 1), 2)


# The Long-Run Distribution ---------------------------------------------------

boltzmann <- function(f, temp) exp(-f / temp) / sum(exp(-f / temp))
P <- transition(f, 1);  v <- rep(1 / 6, 6)
for (k in 1:500) v <- drop(v %*% P)               # distribution after 500 steps
set.seed(6014);  s <- 1;  visits <- numeric(6)    # and one long simulated walk
for (k in 1:50000) { s <- sample(6, 1, prob = P[s, ]); visits[s] <- visits[s] + 1 }
round(rbind(formula = boltzmann(f, 1), matrix = v, walk = visits / 50000), 3)


# Cooling Moves the Mass ------------------------------------------------------

par(mfrow = c(1, 4), mar = c(4.5, 4.5, 2.5, 0.5))
for (t in c(20, 2, 0.7, 0.2)) {
  barplot(boltzmann(f, t), names.arg = f, ylim = c(0, 1), border = NA, col = ifelse(f == 0, "#FFCC00", "#003366"), xlab = "cost of the solution",
          ylab = if (t == 20) "probability" else "", main = paste("T =", t), cex.lab = 1.7, cex.axis = 1.5, cex.names = 1.6, cex.main = 1.9)
}


# Decision 1: The Starting Temperature ----------------------------------------

tour_length <- function(tour, D) sum(D[cbind(tour, c(tour[-1], tour[1]))])
two_opt_move <- function(tour) { s <- sample.int(length(tour), 2); s <- s[1]:s[2]; tour[s] <- tour[rev(s)]; tour }

set.seed(6000)
xy <- cbind(runif(80, 0, 10), runif(80, 0, 6));  D <- unname(as.matrix(dist(xy)))
start_temp <- function(start, score, tweak, p0, n = 500, ...) {
  base  <- score(start, ...)
  delta <- sapply(seq_len(n), function(k) score(tweak(start), ...) - base)
  worse <- mean(delta[delta > 0])
  c(typical_worsening = worse, temp0 = -worse / log(p0))
}
start_temp(sample(80), tour_length, two_opt_move, p0 = 0.4, D = D)


# Decision 2: The Cooling Schedule --------------------------------------------

T0 <- 3; T_end <- 0.03; N <- 30000
alpha <- (T_end / T0)^(1 / N)
print(alpha, digits = 6)

par(mar = c(4.5, 5, 0.5, 1)); t <- seq(0, N, length.out = 300)
plot(t / 1000, T0 * alpha^t, type = "l", lwd = 6, col = "#003366", ylim = c(0, 3), xlab = "iteration (thousands)", ylab = "temperature", cex.lab = 1.6, cex.axis = 1.5, bty = "l")
lines(t / 1000, T0 * (1 - t / N), lwd = 6, col = "#e36414"); lines(t / 1000, T0 * log(2) / log(t + 2), lwd = 6, col = "#F26BAA")
legend("topright", c("geometric", "linear", "logarithmic"), lwd = 6, col = c("#003366", "#e36414", "#F26BAA"), cex = 1.5, bty = "n")


# Read the Trace --------------------------------------------------------------

set.seed(6014); par(mfrow = c(1, 3), mar = c(4.5, 5, 2.5, 0.5)); st <- sample(80); ends3 <- numeric(3)
for (k in 1:3) {
  t0 <- c(60, 3, 0.06)[k]
  fit <- simulated_anneal(st, tour_length, two_opt_move, t0, alpha, N, D = D); ends3[k] <- fit$value
  id <- seq(1, N, by = 25)
  plot(id / 1000, fit$trace[id], type = "l", col = "#A7D5E8", lwd = 2, ylim = c(0, 360), xlab = "iteration (thousands)", ylab = "tour length (km)", main = sprintf("T0 = %g: best %.1f km", t0, fit$value),
       cex.lab = 1.7, cex.axis = 1.5, cex.main = 1.8, bty = "l")
  lines(id / 1000, cummin(fit$trace)[id], col = "#003366", lwd = 5)
}
legend("right", c("current", "best so far"), col = c("#A7D5E8", "#003366"), lwd = 5, cex = 1.6, bty = "n")


# Checking Part 1 With Code ---------------------------------------------------

proposed <- c(-124, -118, -122, -119, -121)
temp <- c(4, 4, 2, 2, 1);  u <- c(0.30, 0.95, 0.25, 0.55, 0.10)
current <- best <- -120;  log <- NULL
for (k in 1:5) {
  worse_by <- current - proposed[k]                            # we maximize!
  p  <- if (worse_by <= 0) 1 else exp(-worse_by / temp[k])
  ok <- u[k] < p;  if (ok) current <- proposed[k]
  best <- max(best, current)
  log  <- rbind(log, data.frame(worse_by, p, u = u[k], accept = ok, current, best))
}
cbind(proposed, temp, log)


# Checking Part 2: Can It Read? -----------------------------------------------

to_num <- function(txt) match(strsplit(tolower(gsub("[^A-Za-z]+", " ", paste(txt, collapse = " "))), "")[[1]], c(letters, " "))
count_pairs <- function(x) table(factor(head(x, -1), 1:27), factor(tail(x, -1), 1:27)) |> unclass() |> unname()
english <- count_pairs(to_num(readLines(file.path(R.home("share"), "licenses", "GPL-3")))) + 1
L <- log(english / rowSums(english))
message_text <- "a careful student tests the tweak function before running the search because most errors hide there then the student starts hot cools slowly and always keeps the best solution found so far a single run proves nothing so the student repeats the search and reports how often the same answer comes back before the exam the student explains every choice on paper without a computer and sleeps well"
plain <- to_num(message_text)
set.seed(6014); secret <- c(sample(26), 27); cipher <- secret[plain]
C <- count_pairs(cipher)
decode <- function(key, chars = 58) paste(c(letters, " ")[key[cipher]][seq_len(chars)], collapse = "")

cost_key <- function(key, C, L) -sum(C * L[key, key])       # minus log-likelihood
swap_key <- function(key) { ij <- sample.int(26, 2); key[ij] <- key[rev(ij)]; key }

show_run <- function(seed, stops) sapply(stops, function(k) {
  set.seed(seed)
  fit <- simulated_anneal(c(sample(26), 27), cost_key, swap_key, 30, (0.5 / 30)^(1 / 10000), k, C = C, L = L)
  c(iter = k, cost = round(fit$value), text = decode(fit$solution))
})
runs5 <- sapply(1:5, function(sd) {
  set.seed(sd)
  simulated_anneal(c(sample(26), 27), cost_key, swap_key, 30, (0.5 / 30)^(1 / 10000), 10000, C = C, L = L)$value
})
good <- which.min(runs5)
tab <- as.data.frame(t(show_run(good, c(10, 1000, 2000, 3000, 4500, 10000))))
tab$text <- paste0("`", tab$text, "`")
kable(tab, col.names = c("iterations", "cost", "best key so far, first 58 characters"), align = "rrl")


# A Fair Fight ----------------------------------------------------------------

hill_climb <- function(init, score, tweak, max_iter, ...)     # T = 0: Lecture 13
  simulated_anneal(init, score, tweak, 1e-9, 1, max_iter, ...)
restarts <- function(k) min(replicate(k,
  hill_climb(sample(80), tour_length, two_opt_move, N / k, D = D)$value))
anneal <- function() simulated_anneal(sample(80), tour_length, two_opt_move,
                                      T0, alpha, N, D = D)$value
set.seed(6014)
final <- cbind(annealing = replicate(12, anneal()),
               sapply(c(climb_1 = 1, climbs_3 = 3, climbs_6 = 6),
                      function(k) replicate(12, restarts(k))))
apply(final, 2, median)


# The Result ------------------------------------------------------------------

final <- as.data.frame(final); par(mar = c(4.5, 15, 0.5, 1))
labs <- c("annealing", "1 climb x 30,000", "3 climbs x 10,000", "6 climbs x 5,000")
boxplot(rev(final), horizontal = TRUE, names = rev(labs), las = 1, col = rev(c("#FFCC00", rep("#A7D5E8", 3))), xlab = "final tour length (km)", cex.lab = 1.5, cex.axis = 1.4, boxwex = 0.6, outline = FALSE, ylim = range(final))
for (k in 1:4) points(rev(final)[[k]], rep(k, 12) + seq(-0.15, 0.15, length.out = 12), pch = 19, cex = 1.3, col = "#003366")


# Into the Package: SciComp 0.0.14 --------------------------------------------

# (not run on the slide)
# test_that("a constant temperature samples from the Boltzmann distribution", {
#   set.seed(4)
#   f    <- c(3, 1, 2, 0, 2, 4)                         # six solutions on a ring
#   step <- function(i) (i - 1 + sample(c(-1, 1), 1)) %% 6 + 1
#   fit  <- simulated_anneal(1, function(i) f[i], step, temp0 = 1, cooling = 1,
#                            max_iter = 40000)
#   p <- exp(-f) / sum(exp(-f))
#   expect_equal(mean(fit$trace$value == 0), p[4], tolerance = 0.05)
# })

