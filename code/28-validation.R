# MSSC 6000 Scientific Computing: Validation and Imbalance
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/28-validation.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# An Alarm That Is Right 99% of the Time --------------------------------------

set.seed(6028)
n <- 20000
pumps <- data.frame(vibration = rgamma(n, 9, 3), temp = rnorm(n, 60, 8),
                    load = rnorm(n, 100, 15), age = runif(n, 0, 12))
risk <- with(pumps, 1.4 * vibration + 0.08 * temp + 0.1 * age + 0.004 * (load - 100)^2)
latent <- risk + rlogis(n)                               # a logistic model for failure ...
pumps$fail <- as.integer(rank(latent) > n - 200)         # ... cut so that 200 pumps fail

par(mar = c(4.5, 4.8, 2.5, 0.5))
with(pumps, plot(load, vibration, pch = 16, cex = 0.4, col = "#A7D5E8", cex.lab = 1.5, cex.axis = 1.3,
  xlab = "load (% of design flow)", ylab = "vibration (mm/s)", main = "200 failures among 20,000 pumps", cex.main = 1.5))
with(pumps[pumps$fail == 1, ], points(load, vibration, pch = 21, bg = "#e36414", cex = 1.3))
legend("topright", c("ran on", "failed"), pch = c(16, 21), col = c("#A7D5E8", "black"),
       pt.bg = "#e36414", pt.cex = 1.5, cex = 1.3, bg = "white")


# The Accuracy of Doing Nothing -----------------------------------------------

never <- rep(0, nrow(pumps))                   # the vendor's secret: never alarm
c(accuracy = mean(never == pumps$fail), found = sum(never[pumps$fail == 1]))


# Stratified Splitting --------------------------------------------------------

stratified_split <- function(y, prop = 0.8, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  rows <- split(seq_along(y), y)                 # row numbers of each class
  keep <- lapply(rows, function(i) i[sample.int(length(i), round(prop * length(i)))])
  sort(unlist(keep, use.names = FALSE))
}
in_dev <- stratified_split(pumps$fail, 0.8, seed = 6028)
dev    <- pumps[in_dev, ]; test <- pumps[-in_dev, ]
in_tr  <- stratified_split(dev$fail, 0.75)
train  <- dev[in_tr, ];    valid <- dev[-in_tr, ]
sapply(list(train = train, valid = valid, test = test), function(d) table(d$fail))

range(replicate(2000, sum(sample(pumps$fail, 4000))))


# Leakage: A Signal in Pure Noise ---------------------------------------------

noise_study <- function(screen_all, n = 80, p = 2000, k = 10) {
  X     <- matrix(rnorm(n * p), n); y <- rep(0:1, n / 2)
  train <- stratified_split(y, 0.5)
  seen  <- if (screen_all) 1:n else train          # the only difference
  best  <- order(-abs(cor(X[seen, ], y[seen])))[1:k]  # keep the 10 "best" genes
  fit   <- lm.fit(cbind(1, X[train, best]), y[train])
  pred  <- cbind(1, X[-train, best]) %*% fit$coefficients > 0.5
  mean(pred == y[-train])                             # accuracy on the test half
}
set.seed(6028)
rowMeans(replicate(50, c(leaky = noise_study(TRUE), honest = noise_study(FALSE))))


# Leakage: The Same Pump on Both Sides ----------------------------------------

set.seed(6028)
id   <- rep(1:60, each = 20)
y    <- rep(0:1, 30)[id]                               # the label belongs to the pump
X    <- matrix(rnorm(60 * 5), 60)[id, ] + matrix(rnorm(1200 * 5, sd = 0.4), 1200)
nearest_neighbor <- function(train, test) {            # accuracy of 1-nearest-neighbor
  D <- outer(rowSums(X[test, ]^2), rowSums(X[train, ]^2), "+") - 2 * X[test, ] %*% t(X[train, ])
  mean(y[train][max.col(-D)] == y[test])
}

split_rows <- function()
  stratified_split(y, 0.8)
split_pumps <- function()
  which(id %in%
          stratified_split(rep(0:1, 30), 0.8))
accuracy <- function(tr)
  nearest_neighbor(tr, setdiff(1:1200, tr))
rowMeans(replicate(50, c(
  by_row  = accuracy(split_rows()),
  by_pump = accuracy(split_pumps()))))

set.seed(24)                                           # 12 test tiles, at least one per pump
par(mfrow = c(2, 1), mar = c(2.8, 5.5, 2.5, 0.5), mgp = c(1.4, 0.4, 0))
tiles <- function(is_test, main) {
  plot(NULL, xlim = c(0.5, 12.5), ylim = c(0.5, 5.5), xlab = "week", ylab = "", axes = FALSE, main = main, cex.main = 1.5, cex.lab = 1.4)
  axis(2, 1:5, paste("pump", 5:1), las = 1, tick = FALSE, cex.axis = 1.3)
  rect(col(is_test) - 0.46, 6 - row(is_test) - 0.42, col(is_test) + 0.46, 6 - row(is_test) + 0.42,
       col = ifelse(is_test, "#e36414", "#A7D5E8"), border = NA)
}
tiles(matrix(runif(60) < 0.2, 5), "Split by row: every pump on both sides")
tiles(matrix(rep(1:5 == 4, 12), 5), "Split by pump: test pumps are new (orange)")


# Two Small Classifiers -------------------------------------------------------

# One hidden ReLU layer, sigmoid output, mini-batch gradient descent (Lecture 27),
# with an optional weight w[i] for every row. Returns a prediction function.
train_net <- function(X, y, w = rep(1, length(y)), hidden = 8, step = 0.2,
                      epochs = 40, batch = 100, seed = 1) {
  set.seed(seed)
  W1 <- matrix(rnorm(ncol(X) * hidden, sd = 0.5), ncol(X)); b1 <- rnorm(hidden, sd = 0.5)
  W2 <- rnorm(hidden, sd = 0.5); b2 <- qlogis(weighted.mean(y, w)); w <- w / mean(w)
  for (e in seq_len(epochs)) {
    perm <- sample.int(nrow(X))
    for (first in seq(1, nrow(X), by = batch)) {
      i <- perm[first:min(first + batch - 1, nrow(X))]
      Z <- sweep(X[i, ] %*% W1, 2, b1, "+"); A <- pmax(Z, 0)
      d <- w[i] * (plogis(drop(A %*% W2) + b2) - y[i]) / length(i)
      G <- outer(d, W2) * (Z > 0)
      W2 <- W2 - step * drop(crossprod(A, d)); b2 <- b2 - step * sum(d)
      W1 <- W1 - step * crossprod(X[i, ], G);  b1 <- b1 - step * colSums(G)
    }
  }
  function(X) plogis(drop(pmax(sweep(X %*% W1, 2, b1, "+"), 0) %*% W2) + b2)
}

mu    <- colMeans(train[1:4]); sds <- apply(train[1:4], 2, sd)  # training rows only
std   <- function(d) scale(as.matrix(d[1:4]), center = mu, scale = sds)
fit   <- glm(fail ~ vibration + temp + load + age, family = binomial, data = train)
net   <- train_net(std(train), train$fail, hidden = 8, seed = 6028)
p_glm <- predict(fit, valid, type = "response")
p_net <- net(std(valid))
c(never = mean(valid$fail == 0), glm = mean((p_glm > 0.5) == valid$fail),
  net = mean((p_net > 0.5) == valid$fail))


# The Same Rates in Code ------------------------------------------------------

confusion <- function(truth, pred) {
  lev <- sort(unique(c(0, 1, truth, pred)))        # keep empty classes in the table
  table(truth = factor(truth, lev), pred = factor(pred, lev))
}
class_metrics <- function(truth, pred) {
  m <- confusion(truth, pred)
  c(accuracy = sum(diag(m)) / sum(m), recall = m[2, 2] / sum(m[2, ]),
    specificity = m[1, 1] / sum(m[1, ]), precision = m[2, 2] / sum(m[, 2]))
}
confusion(valid$fail, p_net >= 0.05)


# The Useful Model Has the Lowest Accuracy ------------------------------------

rbind(never = class_metrics(valid$fail, rep(0, 4000)),
      glm   = class_metrics(valid$fail, p_glm >= 0.05),
      net   = class_metrics(valid$fail, p_net >= 0.05))


# Why Are Most Alarms False? --------------------------------------------------

prevalence <- c(0.5, 0.1, 0.01, 0.001)
real  <- 0.90 * prevalence                       # share of pumps: true alarms
false <- (1 - 0.95) * (1 - prevalence)           # share of pumps: false alarms
rbind(prevalence, precision = real / (real + false))


# The Precision-Recall Curve in One Pass --------------------------------------

pr_curve <- function(score, truth) {
  ord  <- order(score, decreasing = TRUE)          # lower the threshold case by case
  tp   <- cumsum(truth[ord] == 1); fp <- cumsum(truth[ord] == 0)
  last <- !duplicated(score[ord], fromLast = TRUE) # tied scores cross it together
  data.frame(threshold = score[ord], recall = tp / sum(truth == 1),
             precision = tp / (tp + fp))[last, ]
}
average_precision <- function(p)                   # area under the curve
  with(pr_curve(p, valid$fail), sum(diff(c(0, recall)) * precision))
p_expert <- predict(update(fit, . ~ . + I((load - 100)^2)), valid, type = "response")
sapply(list(glm = p_glm, net = p_net, expert = p_expert), average_precision)


# Lowering the Threshold, Step by Step ----------------------------------------

set.seed(28); pr_net <- pr_curve(p_net, valid$fail)
xs <- pmin(pmax(qlogis(p_net), qlogis(1e-4)), qlogis(0.98)); ys <- runif(length(xs), -0.38, 0.38) + valid$fail
ticks <- c(0.0001, 0.001, 0.01, 0.1, 0.5, 0.9)
draw_threshold <- function(t, title) {
  a <- p_net >= t; f <- valid$fail == 1
  k <- c(TP = sum(a & f), FN = sum(!a & f), FP = sum(a & !f), TN = sum(!a & !f))
  layout(matrix(1:3, 1), widths = c(4.3, 3.1, 4)); par(oma = c(0, 0, 3, 0))
  par(mar = c(5, 5.5, 2.5, 1))
  plot(NULL, xlim = c(qlogis(1e-4), qlogis(0.99)), ylim = c(-0.5, 1.5), axes = FALSE, xlab = "score (logit scale)", ylab = "", cex.lab = 1.9)
  if (t < 1) rect(max(qlogis(t), qlogis(1e-4)), -0.5, qlogis(0.99), 1.5, col = "#FFCC0055", border = NA)
  axis(1, qlogis(ticks), c("0.0001", "0.001", "0.01", "0.1", "0.5", "0.9"), cex.axis = 1.5); axis(2, 0:1, c("runs", "fails"), tick = FALSE, cex.axis = 1.9)
  points(xs, ys, pch = 16, cex = ifelse(f, 1.9, 0.7), col = ifelse(f, "#e36414", "#7fb3ca"))
  abline(v = if (t >= 1) qlogis(0.99) else max(qlogis(t), qlogis(1e-4)), lwd = 4, col = "#003366")
  par(mar = c(5, 4.5, 2.5, 0))
  plot(NULL, xlim = c(0, 2), ylim = c(-0.35, 2), axes = FALSE, xlab = "", ylab = "")
  rect(c(0, 1, 0, 1), c(1, 1, 0, 0), c(1, 2, 1, 2), c(2, 2, 1, 1), col = c("#003366", "#e36414", "#FFCC00", "#E0E0E0"), border = "white", lwd = 6)
  text(c(0.5, 1.5, 0.5, 1.5), c(1.6, 1.6, 0.6, 0.6), k, cex = 3, font = 2, col = c("white", "white", "black", "black"))
  text(c(0.5, 1.5, 0.5, 1.5), c(1.22, 1.22, 0.22, 0.22), names(k), cex = 1.7, col = c("white", "white", "black", "black"))
  mtext(c("alarm", "silence"), 3, 0.2, at = c(0.5, 1.5), cex = 1.3); mtext(c("runs", "fails"), 2, 0.4, at = c(0.5, 1.5), cex = 1.3)
  prec <- k[["TP"]] / (k[["TP"]] + k[["FP"]])
  text(1, -0.22, sprintf("recall %.2f    precision %s", k[["TP"]] / sum(f), if (is.nan(prec)) "0/0" else sprintf("%.2f", prec)), cex = 2, font = 2, xpd = NA)
  par(mar = c(5, 7, 2.5, 1))
  plot(NULL, xlim = 0:1, ylim = 0:1, xlab = "recall", ylab = "", cex.lab = 1.9, cex.axis = 1.6, las = 1); mtext("precision", 2, 4, cex = 1.3)
  abline(h = mean(f), lty = 2, col = "grey50"); now <- pr_net[pr_net$threshold >= t, ]
  lines(now$recall, now$precision, lwd = 4, col = "#003366")
  if (nrow(now)) points(tail(now$recall, 1), tail(now$precision, 1), pch = 21, bg = "#e36414", cex = 3)
  mtext(title, 3, 0.6, outer = TRUE, cex = 1.6, font = 2)
}
steps <- c(1, 0.6, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.0005, 0)
found <- sapply(steps, function(t) sum(p_net >= t & valid$fail == 1)); wrong <- sapply(steps, function(t) sum(p_net >= t & valid$fail == 0))
for (i in seq_along(steps)) {
  ti <- if (i == 1) "t = 1: no alarm at all. This is the 99% accurate vendor." else if (steps[i] == 0) "t = 0: an alarm for every pump. Recall 1, precision equal to the base rate." else
    sprintf("t = %s: %d more failure%s found, at the price of %d more false alarms", format(steps[i], scientific = FALSE), found[i] - found[i - 1], if (found[i] - found[i - 1] == 1) "" else "s", wrong[i] - wrong[i - 1])
  draw_threshold(steps[i], ti)
}


# ROC Hides the Base Rate -----------------------------------------------------

set.seed(28)
healthy <- which(valid$fail == 0); sub <- c(which(valid$fail == 1), sample(healthy, length(healthy) / 10))
roc <- function(p, y) { o <- order(-p); cbind(cumsum(y[o] == 0) / sum(y == 0), cumsum(y[o] == 1) / sum(y)) }
pr_sub <- pr_curve(p_net[sub], valid$fail[sub])
prev <- 100 * c(mean(valid$fail), mean(valid$fail[sub]))
par(mfrow = c(1, 2), mar = c(4.5, 5, 2.5, 1))
plot(roc(p_net, valid$fail), type = "l", lwd = 5, col = "#003366", xlab = "false positive rate", ylab = "recall", main = "ROC: the same curve", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
lines(roc(p_net[sub], valid$fail[sub]), lwd = 4, col = "#e36414", lty = 2); abline(0, 1, col = "grey60")
legend("bottomright", sprintf("%.0f%% failures", prev), col = c("#003366", "#e36414"), lwd = 4, lty = 1:2, cex = 1.5, bty = "n")
plot(pr_net$recall, pr_net$precision, type = "l", lwd = 5, col = "#003366", xlim = 0:1, ylim = 0:1, xlab = "recall", ylab = "precision", main = "PR: a different story", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
lines(pr_sub$recall, pr_sub$precision, lwd = 4, col = "#e36414", lty = 2)


# Let the Costs Choose the Threshold ------------------------------------------

c_fn <- 5000; c_fp <- 100; y <- valid$fail
cost  <- function(t) c_fn * sum(p_net < t & y == 1) + c_fp * sum(p_net >= t & y == 0)
grid  <- sort(unique(p_net))
t_hat <- grid[which.min(sapply(grid, cost))]       # chosen on validation data
c(theory = c_fp / (c_fp + c_fn), validation = t_hat)
c(never = cost(1), half = cost(0.5), chosen = cost(t_hat), always = cost(0))


# Group Activity: Defend Your Operating Point ---------------------------------

A <- data.frame(recall = c(0.4, 0.6, 0.8, 0.9), precision = c(0.8, 0.6, 0.1, 0.04))
B <- data.frame(recall = c(0.4, 0.6, 0.8, 0.9, 0.96), precision = c(0.5, 0.4, 0.25, 0.12, 0.04))
par(mar = c(4.5, 5, 0.5, 0.5))
plot(NULL, xlim = c(0.35, 1.08), ylim = c(-0.02, 0.92), xlab = "recall", ylab = "precision", cex.lab = 1.6, cex.axis = 1.4, las = 1)
abline(h = seq(0, 0.8, 0.2), col = "grey92")
lines(A, lwd = 4, col = "#e36414"); points(A, pch = 21, bg = "#e36414", cex = 2.2)
lines(B, lwd = 4, col = "#003366"); points(B, pch = 21, bg = "#003366", cex = 2.2)
lab <- function(d, pos, col) text(d$recall, d$precision, sprintf("(%.2f, %.2f)", d$recall, d$precision), pos = pos, cex = 1.35, col = col, offset = 0.9, xpd = NA)
lab(A, c(4, 4, 2, 2), "#b34700"); lab(B[1:3, ], c(1, 1, 4), "#003366"); lab(B[5, ], 4, "#003366")
text(0.905, 0.155, "(0.90, 0.12)", pos = 4, cex = 1.35, col = "#003366", offset = 0.5)
text(c(0.50, 0.37), c(0.88, 0.58), c("model A", "model B"), cex = 1.7, font = 2, col = c("#e36414", "#003366"), pos = 4)


# Checking the Activity With Code ---------------------------------------------

pts <- rbind(cbind(model = "A", A), cbind(model = "B", B))
pts <- transform(pts, TP = 50 * recall)
pts <- transform(pts, FP = TP * (1 - precision) / precision)
pts <- transform(pts, alarms = TP + FP, cost = 200 * (50 - TP) + 2 * FP)
pts[order(pts$cost), ][1:3, ]

ratio <- c(1, 5, 9, 20, 40, 50, 100, 300)
best  <- sapply(ratio, function(r) which.min(r * (50 - pts$TP) + pts$FP))
setNames(paste(pts$model, pts$recall)[best], ratio)


# Weighted Loss and Balanced Batches ------------------------------------------

w     <- ifelse(train$fail == 1, 50, 1)                       # 50 = c_fn / c_fp
net_w <- train_net(std(train), train$fail, w = w, step = 0.05, seed = 6028)
p_w   <- net_w(std(valid))
rbind(plain_0.5    = class_metrics(valid$fail, p_net >= 0.5),
      weighted_0.5 = class_metrics(valid$fail, p_w >= 0.5),
      plain_low_t  = class_metrics(valid$fail, p_net >= 1 / 51))


# Weights Break Calibration ---------------------------------------------------

p_fix <- p_w / (p_w + 50 * (1 - p_w))
c(truth     = mean(valid$fail),
  plain     = mean(p_net),
  weighted  = mean(p_w),
  corrected = mean(p_fix))

brk <- c(0, 0.005, 0.02, 0.06, 0.15, 0.4, 1)
rel <- function(p) { g <- cut(p, brk, include.lowest = TRUE); cbind(tapply(p, g, mean), tapply(valid$fail, g, mean)) }
par(mar = c(4.5, 5, 0.5, 0.5))
plot(NULL, xlim = 0:1, ylim = 0:1, xlab = "mean score in the bin", ylab = "share that failed", cex.lab = 1.5, cex.axis = 1.3, las = 1)
abline(0, 1, lwd = 2, col = "grey60", lty = 2)
sets <- list(plain = p_net, weighted = p_w, corrected = p_fix); cols <- c("#003366", "#e36414", "#F26BAA")
for (k in 1:3) { r1 <- rel(sets[[k]]); lines(r1, lwd = 4, col = cols[k]); points(r1, pch = 16, cex = 1.8, col = cols[k]) }
legend("topleft", names(sets), col = cols, lwd = 4, pch = 16, cex = 1.4, bty = "n")


# Open the Test Set Once ------------------------------------------------------

p_test <- net(std(test)); y_test <- test$fail
confusion(y_test, p_test >= t_hat)
class_metrics(y_test, p_test >= t_hat)

round(binom.test(sum(p_test >= t_hat & y_test == 1), sum(y_test))$conf.int[1:2], 2)


# How Sure Are We? ------------------------------------------------------------

set.seed(6028); boot <- replicate(2000, {
  i <- sample.int(4000, replace = TRUE)
  class_metrics(y_test[i], p_test[i] >= t_hat)[c("recall", "precision")]
})
round(apply(boot, 1, quantile, c(0.025, 0.975)), 2)

sapply(c("10" = 10, "40" = 40, "160" = 160, "640" = 640), function(k)
  round(diff(binom.test(0.9 * k, k)$conf.int[1:2]), 2))


# Into the Package: SciComp 0.0.28 --------------------------------------------

# (not run on the slide)
# test_that("pr_curve agrees with class_metrics at every threshold", {
#   set.seed(1)
#   score <- round(runif(60), 1); truth <- rbinom(60, 1, 0.3)     # many ties on purpose
#   pr <- pr_curve(score, truth)
#   for (i in seq_len(nrow(pr))) {
#     m <- class_metrics(truth, as.integer(score >= pr$threshold[i]))
#     expect_equal(c(pr$recall[i], pr$precision[i]), unname(m[c("recall", "precision")]))
#   }
# })

