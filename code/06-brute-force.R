# MSSC 6000 Scientific Computing: Brute Force Search
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/06-brute-force.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Packing a Weather Balloon ---------------------------------------------------

item     <- c("camera", "radar", "spectrometer", "air sampler")
weight   <- c(2, 7, 8, 6)
value    <- c(6, 13, 15, 14)
capacity <- 13

par(mar = c(4.2, 9.5, 0.5, 0.5)); plot(NULL, xlim = c(0, 14), ylim = c(0.4, 5.6), axes = FALSE, xlab = "mass (kg)", ylab = "", cex.lab = 1.6)
axis(1, 0:14, cex.axis = 1.3); y <- 5:2
rect(0, y - .36, weight, y + .36, col = "#A7D5E8", border = "white"); text(weight / 2, y, paste("value", value), cex = 1.6, font = 2)
rect(0, .64, capacity, 1.36, col = "#FFCC00", border = "white"); text(capacity / 2, 1, "capacity 13 kg", cex = 1.6, font = 2)
text(-0.3, c(y, 1), c(item, "balloon"), pos = 2, xpd = NA, cex = 1.6)


# The Whole Space for n=3 -----------------------------------------------------

canon <- function(a) match(a, unique(a))        # rename groups in order of appearance
g3 <- letters[1:3]
bits <- as.matrix(expand.grid(rep(list(0:1), 3)))
sub3 <- apply(bits, 1, function(z) sprintf("{%s}", paste(g3[z == 1], collapse = ", ")))
ord3 <- as.matrix(expand.grid(1:3, 1:3, 1:3)); ord3 <- ord3[apply(ord3, 1, function(p) !anyDuplicated(p)), ]
ord3 <- sort(apply(ord3, 1, function(p) paste(g3[p], collapse = " ")))
asg3 <- sort(apply(bits + 1, 1, paste, collapse = " "))
show_groups <- function(a, nm) paste(tapply(nm, a, function(v) sprintf("{%s}", paste(v, collapse = ","))), collapse = " ")
par3 <- unique(t(apply(as.matrix(expand.grid(1:3, 1:3, 1:3)), 1, canon)))
par3 <- apply(par3, 1, show_groups, nm = g3)
pad <- function(v) c(v, rep("", 8 - length(v)))
tab <- cbind(pad(sub3), pad(ord3), pad(asg3), pad(par3))
colnames(tab) <- sprintf("%s (%d)", c("Subsets", "Orders", "Labels 1 or 2 for a, b, c", "Unnamed groups"), c(length(sub3), length(ord3), length(asg3), length(par3)))
knitr::kable(tab, row.names = FALSE, align = "cccc")


# Named Groups or Unnamed Groups? ---------------------------------------------

diet  <- as.matrix(expand.grid(c("H", "L"), c("H", "L"), c("H", "L")))[, 3:1]      # all 8 diets of a, b, c
swap  <- function(d) ifelse(d == "H", "L", "H")
first <- diet[diet[, 1] == "H", ]                                                  # one diet of each pair
mice  <- cbind(apply(first, 1, function(d) show_groups(match(d, unique(d)), g3)),
               apply(first, 1, paste, collapse = " "), apply(swap(first), 1, paste, collapse = " "))
three <- as.matrix(expand.grid(1:3, 1:3, 1:3))                                     # three cages
n_three <- nrow(unique(t(apply(three, 1, canon))))
stopifnot(!anyDuplicated(mice[, 1]), setequal(c(mice[, 2], mice[, 3]), apply(diet, 1, paste, collapse = " ")))
knitr::kable(mice, align = "ccc", col.names = c(sprintf("Who lives together? (%d)", nrow(mice)),
             sprintf("Which diet do a, b, c get? (%d)", nrow(diet)), "Same groups, diets exchanged"))


# Generating Subsets: Count in Binary -----------------------------------------

all_subsets <- function(n) {
  k <- 0:(2^n - 1)
  S <- matrix(FALSE, nrow = 2^n, ncol = n)
  for (j in seq_len(n)) S[, j] <- (k %/% 2^(j - 1)) %% 2 == 1     # digit j of k
  S
}
S <- all_subsets(3)
rbind(k = 0:7, t(S * 1))                       # one subset per column


# The Balloon, Solved Exactly -------------------------------------------------

knapsack_brute <- function(weight, value, capacity) {
  S            <- all_subsets(length(weight))         # every element of the space
  total_weight <- drop(S %*% weight)
  total_value  <- drop(S %*% value)
  total_value[total_weight > capacity] <- -Inf        # infeasible: can never win
  best <- which.max(total_value)
  list(solution = which(S[best, ]), value = total_value[best], evals = nrow(S))
}
best <- knapsack_brute(weight, value, capacity)
c(item[best$solution], value = best$value, evals = best$evals)


# Sixteen Subsets, One Winner -------------------------------------------------

S <- all_subsets(4); tw <- drop(S %*% weight); tv <- drop(S %*% value); ok <- tw <= capacity
draw_subset <- function(k, title, final = FALSE) {
  layout(matrix(1:2, 1), widths = c(1, 1.25))
  par(mar = c(4.5, 8.5, 3.2, 1)); z <- S[k + 1, ]
  plot(NULL, xlim = c(0, 24), ylim = c(0.3, 5.5), axes = FALSE, xlab = "mass (kg)", ylab = "", cex.lab = 1.5); axis(1, seq(0, 24, 4), cex.axis = 1.3)
  rect(0, 5:2 - .35, weight, 5:2 + .35, col = ifelse(z, "#FFCC00", "#E0E0E0"), border = "white")
  text(-0.4, 5:1, c(item, "loaded"), pos = 2, xpd = NA, cex = 1.4, font = c(ifelse(z, 2, 1), 1)); text(weight / 2, 5:2, ifelse(z, "in", "out"), cex = 1.3)
  ends <- cumsum(weight[z]); if (any(z)) rect(c(0, head(ends, -1)), .65, ends, 1.35, col = if (ok[k + 1]) "#003366" else "#e36414", border = "white", lwd = 2)
  abline(v = capacity, lty = 2, lwd = 3, col = "grey30"); text(capacity, 5.45, "13 kg", pos = 4, cex = 1.3)
  par(mar = c(4.5, 4.8, 3.2, 1)); i <- 0:k
  plot(NULL, xlim = c(0, 15), ylim = c(0, 50), xlab = "subset number k", ylab = "total value", cex.lab = 1.5, cex.axis = 1.3, bty = "n")
  segments(i, 0, i, tv[i + 1], col = ifelse(ok[i + 1], "#A7D5E8", "grey88"), lwd = 5)
  points(i, tv[i + 1], pch = ifelse(ok[i + 1], 19, 4), cex = 1.8, lwd = 2, col = ifelse(ok[i + 1], "#003366", "grey60"))
  b <- cummax(ifelse(ok, tv, -Inf))[i + 1]; lines(c(i, k + .4), c(b, b[k + 1]), type = "s", col = "#e36414", lwd = 4)
  legend("topleft", c("fits", "too heavy", "best so far"), pch = c(19, 4, NA), lty = c(NA, NA, 1), lwd = c(NA, 2, 4), col = c("#003366", "grey60", "#e36414"), bty = "n", cex = 1.4)
  mtext(title, outer = TRUE, line = -1.8, cex = 1.65, font = 2)
}
record <- c(TRUE, diff(cummax(ifelse(ok, tv, -Inf))) > 0)
for (k in 0:15) draw_subset(k, sprintf("k = %d: %s, %d kg. %s", k, if (k == 0) "nothing" else paste(item[S[k + 1, ]], collapse = " + "), tw[k + 1],
  if (!ok[k + 1]) "Too heavy." else if (record[k + 1]) sprintf("Value %d: new best.", tv[k + 1]) else sprintf("Value %d: no improvement.", tv[k + 1])))


# Checking the Activity With Code ---------------------------------------------

code <- function(M) apply(M, 1, paste, collapse = "")      # one string per element
B <- t(apply(all_subsets(3), 1, function(cut) cumsum(c(1, cut))))    # cut at a gap?
C <- as.matrix(expand.grid(rep(list(1:4), 4)))             # all 256 label vectors
C <- unique(t(apply(C, 1, function(a) match(a, unique(a)))))         # rename the groups
cat("B:", code(B), "\nC:", code(C), "\nmissing from B:", setdiff(code(C), code(B)))

bell <- 1; n <- 1:8                                        # Bell numbers B_0, B_1, ...
for (m in 0:7) bell <- c(bell, sum(choose(m, 0:m) * bell))
rbind(n = n, orders = factorial(n), segmentations = 2^(n - 1), groupings = bell[n + 1])


# Same Clustering, Different Labels -------------------------------------------

relabel <- function(a) match(a, unique(a))        # name groups in order of appearance
relabel(c(2, 2, 1, 3, 1))
relabel(c(3, 3, 2, 1, 2))                         # the same clustering
labels <- as.matrix(expand.grid(rep(list(1:3), 5)))
clusterings <- unique(t(apply(labels, 1, relabel)))
c(label_vectors = nrow(labels), clusterings = nrow(clusterings))


# Generating Permutations -----------------------------------------------------

permutations <- function(v) {
  if (length(v) <= 1) return(matrix(v, nrow = 1))
  do.call(rbind, lapply(seq_along(v), function(i)
    cbind(v[i], permutations(v[-i]))))        # v[i] first, then the rest in all orders
}
t(permutations(1:3))                          # one permutation per column

sapply(1:8, function(n) nrow(permutations(seq_len(n))))


# The Assignment Problem ------------------------------------------------------

hours <- rbind(Ana = c(5, 3, 8, 9), Ben = c(4, 6, 2, 7), Cleo = c(6, 7, 1, 5), Dev = c(3, 8, 6, 4))
colnames(hours) <- paste("project", 1:4)

knitr::kable(hours)


# All 24 Assignments ----------------------------------------------------------

assignment_brute <- function(cost) {
  n <- nrow(cost)
  P <- permutations(seq_len(n))                          # one assignment per row
  total <- numeric(nrow(P))
  for (i in seq_len(n)) total <- total + cost[i, P[, i]]    # add the cost of worker i
  best <- which.min(total)
  list(solution = P[best, ], value = min(total), evals = nrow(P))
}
opt <- assignment_brute(hours)
setNames(opt$solution, rownames(hours))
opt$value


# Where Is the Optimum Hiding? ------------------------------------------------

set.seed(6000)
cost7 <- matrix(sample(1:30, 49, replace = TRUE), 7)
P     <- permutations(1:7)
total <- rowSums(sapply(1:7, function(i) cost7[i, P[, i]]))
c(best = min(total), how_many_best = sum(total == min(total)), average = mean(total))

par(mar = c(4.3, 5, 0.6, 1)); h <- hist(total, breaks = 40, col = "#A7D5E8", border = "white", main = "", xlab = "total cost of one assignment", ylab = "how many", cex.lab = 1.6, cex.axis = 1.4)
arrows(min(total), max(h$counts) * .45, min(total), 15, col = "#e36414", lwd = 4, length = .15); text(min(total) - 1, max(h$counts) * .56, "optimum", adj = 0, cex = 1.6, col = "#e36414", font = 2)


# How Long Would It Take? -----------------------------------------------------

human <- function(s) {
  if (s < 0.95) return(if (s < 1e-3) "&lt; 1 ms" else sprintf("%.0f ms", s * 1e3)); if (s < 120) return(sprintf("%.0f s", s))
  if (s < 7200) return(sprintf("%.0f min", s / 60)); if (s < 2 * 86400) return(sprintf("%.0f hours", s / 3600))
  y <- s / (365.25 * 86400); if (y < 2) return(sprintf("%.0f days", s / 86400)); if (y < 1e6) return(paste(format(round(y), big.mark = ","), "years"))
  if (y < 1.4e10) return(sprintf("%.0f million years", y / 1e6)); "&gt; age of the universe"
}
bell <- 1; for (n in 0:39) bell <- c(bell, sum(choose(n, 0:n) * bell))
fam <- list("Segmentations $2^{n-1}$" = function(n) 2^(n - 1), "Subsets $2^n$" = function(n) 2^n, "Three labels $3^n$" = function(n) 3^n,
            "Groupings $B_n$" = function(n) bell[n + 1], "Orders $n!$" = factorial)
ns <- c(10, 15, 20, 30, 40)
knitr::kable(cbind(names(fam), gsub(" ", "&nbsp;", t(sapply(fam, function(g) sapply(ns, function(n) human(g(n) / 1e6)))))), row.names = FALSE,
             col.names = c("search space", sprintf("$n=%d$", ns)), align = "lrrrrr")


# A Faster Computer Buys Very Little ------------------------------------------

largest <- function(count, budget) {
  n <- 1
  while (count(n + 1) <= budget) n <- n + 1
  n
}
budget <- c("1e6 per second" = 1e6, "1e9 per second" = 1e9) * 3600
cbind(subsets = sapply(budget, largest, count = function(n) 2^n),
      orders  = sapply(budget, largest, count = factorial))


# Store Nothing You Do Not Need -----------------------------------------------

knapsack_stream <- function(weight, value, capacity) {
  digit <- 2^(seq_along(weight) - 1); best <- 0; best_k <- 0
  for (k in 0:(2^length(weight) - 1)) {
    z <- bitwAnd(k, digit) > 0                       # subset number k
    if (sum(weight[z]) <= capacity && sum(value[z]) > best) {
      best <- sum(value[z]); best_k <- k             # remember only the best so far
    }
  }
  list(solution = which(bitwAnd(best_k, digit) > 0), value = best)
}
identical(knapsack_stream(weight, value, capacity)$solution, best$solution)


# The Slow Algorithm as a Referee ---------------------------------------------

cheapest_free <- function(cost) {
  free <- seq_len(ncol(cost)); total <- 0
  for (i in seq_len(nrow(cost))) {
    j <- free[which.min(cost[i, free])]                 # cheapest free project
    total <- total + cost[i, j]; free <- setdiff(free, j)
  }
  total
}

set.seed(6006)
is_optimal <- function(n) {
  cost <- matrix(sample(1:30, n^2, TRUE), n)
  cheapest_free(cost) == assignment_brute(cost)$value
}
sapply(c(n2 = 2, n4 = 4, n6 = 6), function(n) mean(replicate(200, is_optimal(n))))


# Let the Oracle Find a Counterexample ----------------------------------------

tables <- as.matrix(expand.grid(rep(list(1:3), 4)))
loses  <- apply(tables, 1, function(x) {
  cost <- matrix(x, 2)
  cheapest_free(cost) > assignment_brute(cost)$value
})
c(tables = nrow(tables), rule_loses = sum(loses))
bad   <- tables[loses & tables[, 1] != tables[, 3], ]        # no tie in Ana's row
small <- bad[which.min(rowSums(bad)), ]
(small <- matrix(small, 2, dimnames = list(c("Ana", "Ben"), c("P1", "P2"))))


# Who Checks the Oracle? ------------------------------------------------------

S <- all_subsets(5)
stopifnot(
  nrow(S) == 2^5, !any(duplicated(S)),                          # complete, no repeats
  all(colSums(S) == 2^4),                                       # each thing: in half
  length(knapsack_brute(5, 1, capacity = 4)$solution) == 0,     # nothing fits
  length(knapsack_brute(1:3, 1:3, capacity = 6)$solution) == 3  # everything fits
)

set.seed(6060)
agree <- replicate(100, {
  w <- sample(1:12, 8, TRUE); v <- sample(1:30, 8, TRUE)
  knapsack_brute(w, v, 25)$value == knapsack_stream(w, v, 25)$value
})
mean(agree)                                    # two independent programs


# Shrink the Space, Keep the Optimum ------------------------------------------

set.seed(6000)
D    <- as.matrix(dist(matrix(runif(14), ncol = 2)))       # distances of 7 stations
trip <- function(p) sum(D[cbind(p, c(p[-1], p[1]))])
P    <- permutations(1:7)
len  <- apply(P, 1, trip)
start_fixed   <- P[, 1] == 1                               # same loop, other start
one_direction <- start_fixed & P[, 2] < P[, 7]             # same loop, backwards
keep <- cbind(all_orders = TRUE, start_fixed, one_direction)
apply(keep, 2, function(k) c(elements = sum(k), shortest = min(len[k])))


# Into the Package: SciComp 0.0.6 ---------------------------------------------

# (not run on the slide)
# test_that("all_subsets lists every subset exactly once", {
#   for (n in 1:6) {
#     S <- all_subsets(n)
#     expect_equal(dim(S), c(2^n, n))
#     expect_false(any(duplicated(S)))
#   }
# })

