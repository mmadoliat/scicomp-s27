# MSSC 6000 Scientific Computing: Scientific Computing with R
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/01-intro.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Which Station Should This Farm Trust? ---------------------------------------

centers <- rbind(A = c(0, 0), B = c(4, 4), C = c(1, 8))
x <- c(2, 5)
st_col <- c(A = "#003366", B = "#e36414", C = "#F26BAA", D = "#FFCC00")
st_txt <- c("white", "white", "white", "black")
draw_map <- function(X, centers, label = rep(NA, nrow(X)), title = "", now = NULL, link = NULL,
                     farm_text = seq_len(nrow(X))) {
  par(mar = c(4.2, 4.2, 2.6, 0.8))
  plot(NULL, xlim = c(-0.7, 7.7), ylim = c(-0.7, 8.7), asp = 1, xlab = "km east", ylab = "km north",
       main = title, cex.lab = 1.4, cex.axis = 1.3, cex.main = 1.4, bty = "n")
  abline(h = 0:8, v = 0:8, col = "grey92")
  if (!is.null(link)) segments(X[link[, 1], 1], X[link[, 1], 2], centers[link[, 2], 1], centers[link[, 2], 2],
                               col = st_col[link[, 2]], lwd = 2, lty = 2)
  bg <- ifelse(is.na(label), "white", st_col[label])
  points(X, pch = 21, cex = 4.6, bg = bg, lwd = if (is.null(now)) 2 else ifelse(seq_len(nrow(X)) == now, 5, 2))
  text(X, labels = farm_text, cex = 1.3, font = 2, col = ifelse(is.na(label), "black", st_txt[label]))
  points(centers, pch = 22, cex = 5.2, bg = st_col[seq_len(nrow(centers))], col = "white")
  text(centers, labels = rownames(centers), cex = 1.5, font = 2, col = st_txt[seq_len(nrow(centers))])
}

draw_map(rbind(x), centers, title = "One farm (circle), three stations (squares)", farm_text = "?")


# What Is Scientific Computing? -----------------------------------------------

par(mar = c(0, 0, 0, 0))
stage <- c("Problem", "Representation", "Algorithm", "Implementation", "Validation")
plot(NULL, xlim = c(0.7, 5.3), ylim = c(0.5, 1.5), axes = FALSE, xlab = "", ylab = "")
rect(1:5 - 0.42, 0.55, 1:5 + 0.42, 1.45, border = NA, col = c("#003366", "#003366", "#003366", "#003366", "#e36414"))
text(1:5, 1, stage, col = "white", cex = 2, font = 2)
arrows(1:4 + 0.44, 1, 2:5 - 0.44, 1, lwd = 4, length = 0.1, col = "grey40")


# A Week in MSSC 6000 ---------------------------------------------------------

grade <- c("Homework" = 10, "Final (in class)" = 15, "Midterm" = 15, "Group project" = 30, "Weekly quizzes" = 30)
stopifnot(sum(grade) == 100)
par(mar = c(3, 11, 3, 3))
b <- barplot(grade, horiz = TRUE, las = 1, col = c("#A7D5E8", "#003366", "#003366", "#FFCC00", "#e36414"),
             border = NA, xlim = c(0, 36), cex.names = 1.5, cex.axis = 1.3, main = "Percent of the grade", cex.main = 1.6)
text(grade, b, paste0(grade, "%"), cex = 1.5, font = 2, pos = 4)


# A Map of the Semester -------------------------------------------------------

blk <- data.frame(from = c(1, 6, 13, 15, 18, 21, 24, 17, 29), to = c(5, 12, 14, 16, 20, 23, 28, 17, 29),
  col = c("#003366", "#e36414", "#F26BAA", "#003366", "#003366", "#FFCC00", "#e36414", "grey35", "grey35"),
  top = c("Working habits", "Exact algorithms", "Heuristics", "", "Numbers and speed", "Tools", "Neural networks", "", ""),
  sub = c("projects, tests,\nGit, complexity", "brute force, greedy,\ndynamic programming,\nbacktracking, bounds",
          "local\nsearch,\nannealing", "floating\npoint,\nstability", "profiling,\nRcpp, sparse\nmatrices", "gradients,\nclasses,\ndiagnostics",
          "forward, loss,\nbackpropagation,\ntraining, validation", "Midterm\nMarch 16", "Projects\nMay 6"),
  low = c(0, 0, 0, 0, 0, 0, 0, 1, 1))
par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(0.3, 29.8), ylim = c(-2.9, 1.9), axes = FALSE, xlab = "", ylab = "")
rect(blk$from - 0.45, 0, blk$to + 0.45, 1, col = blk$col, border = NA)
text(1:29, 0.5, 1:29, col = ifelse(1:29 %in% 21:23, "black", "white"), cex = 1.4, font = 2)
mid <- (blk$from + blk$to) / 2
text(replace(mid, 5, 17.8), 1.5, blk$top, cex = 1.55, font = 2,      # this block starts before the midterm
     col = ifelse(blk$col == "#FFCC00", "black", blk$col))
segments(mid, 0, mid, -1.75 * blk$low, lwd = 2, col = "grey35")
text(mid, -0.25 - 1.6 * blk$low, blk$sub, cex = 1.35, adj = c(0.5, 1), font = 1 + blk$low)


# We Build a Package Together -------------------------------------------------

# (not run on the slide)
# remotes::install_github(
#   "mmadoliat/SciComp")


# Representation: One Row per Object ------------------------------------------

centers <- rbind(A = c(0, 0), B = c(4, 4), C = c(1, 8))     # K x p matrix
x <- c(2, 5)                                                # vector of length p
centers
c(K = nrow(centers), p = ncol(centers), length_x = length(x))


# R Refresh: Four Containers --------------------------------------------------

a <- list(count = 1); b <- a
b$count <- 99
a$count                # a copy: safe

e <- new.env(); g <- e
g$count <- 99
e$count                # shared: changed!


# A Loop That Mirrors the Formula ---------------------------------------------

nearest_one <- function(x, centers) {
  best <- NA; best_d2 <- Inf
  for (j in 1:nrow(centers)) {
    d2 <- 0
    for (k in 1:length(x))
      d2 <- d2 + (x[k] - centers[[j, k]])^2
    if (d2 < best_d2) { best <- j; best_d2 <- d2 }
  }
  list(label = best, d2 = best_d2)
}

str(nearest_one(x, centers))


# R Refresh: Recycling --------------------------------------------------------

c(10, 20, 30, 40, 50, 60) - c(1, 2)

M <- matrix(0, nrow = 3, ncol = 2)
M + c(1, 2)                      # the vector runs DOWN the columns


# A Tempting One-Liner --------------------------------------------------------

d2_short <- function(x, centers) rowSums((centers - x)^2)
d2_short(x, centers)

d2_loop <- function(x, centers)               # slow, but clearly the formula
  apply(centers, 1, function(ctr) sum((x - ctr)^2))

set.seed(6000)
gap <- replicate(1000, {
  farm <- runif(2, 0, 8)
  max(abs(d2_short(farm, centers) - d2_loop(farm, centers)))
})
max(gap)                                      # largest disagreement


# Then Somebody Builds a Fourth Station ---------------------------------------

centers4 <- rbind(centers, D = c(6, 1)); farm <- c(5, 1)
rbind(short = d2_short(farm, centers4), truth = d2_loop(farm, centers4))

matrix(farm, 4, 2)              # recycled

matrix(farm, 4, 2, byrow = TRUE)


# Say Which Dimension You Mean ------------------------------------------------

rowSums(sweep(centers4, 2, farm)^2)

nearest_matrix <- function(X, centers) {
  D <- matrix(0, nrow(X), nrow(centers))            # n x K squared distances
  for (j in 1:nrow(centers))
    D[, j] <- rowSums(sweep(X, 2, centers[j, ])^2)  # one column at a time
  max.col(-D, ties.method = "first")                # position of the row minimum
}


# Filling the Distance Table --------------------------------------------------

X8 <- rbind(c(2, 5), c(5, 1), c(1.5, 1), c(3, 2.5), c(0, 7), c(5.5, 5), c(3, 8), c(7, 3))
D8 <- sapply(1:4, function(j) rowSums(sweep(X8, 2, centers4[j, ])^2))
lab8 <- nearest_matrix(X8, centers4)
draw_fill <- function(cols, rows, title, now_col = 0, now_row = 0) {
  layout(matrix(1:2, 1), widths = c(1, 1.05)); par(oma = c(0, 0, 2.4, 0))
  lab <- rep(NA, 8); lab[seq_len(rows)] <- lab8[seq_len(rows)]
  link <- if (now_col > 0) cbind(1:8, now_col) else if (now_row > 0) cbind(now_row, lab8[now_row]) else NULL
  draw_map(X8, centers4, lab, now = if (now_row > 0) now_row, link = link)
  par(mar = c(1, 5, 3, 1))
  plot(NULL, xlim = c(0.5, 4.5), ylim = c(8.5, 0.5), axes = FALSE, xlab = "", ylab = "")
  for (j in 1:4) for (i in 1:8) {
    win <- i <= rows && lab8[i] == j
    rect(j - .48, i - .46, j + .48, i + .46, border = "white",
         col = if (win) st_col[j] else if (j == now_col) "#A7D5E8" else if (i == now_row) "#D9EEF6" else "#F0F0F0")
    if (j <= cols) text(j, i, format(D8[i, j]), cex = 1.5, font = if (win) 2 else 1, col = if (win) st_txt[j] else "black")
  }
  text(1:4, 0.15, rownames(centers4), xpd = NA, cex = 1.7, font = 2, col = c(st_col[1:3], "#B38F00"))
  text(0.35, 1:8, paste("farm", 1:8), xpd = NA, cex = 1.35, adj = 1)
  mtext(title, side = 3, outer = TRUE, line = 0.4, cex = 1.7, font = 2, col = "#003366")
}
draw_fill(0, 0, "Eight farms, four stations, an empty 8 x 4 table")
for (j in 1:4) draw_fill(j, 0, sprintf("Column %s: all 8 farms against one station, in one vector operation", rownames(centers4)[j]), now_col = j)
for (i in 1:8) draw_fill(4, i, sprintf("Row %d: the smallest entry is %s, so farm %d uses station %s", i, format(min(D8[i, ])), i,
                                       rownames(centers4)[lab8[i]]), now_row = i)
draw_fill(4, 8, "Done: 4 vector operations for 32 distances, then 8 row minima")


# Validate: Vary Everything ---------------------------------------------------

nearest_loop <- function(X, centers)
  apply(X, 1, function(x) nearest_one(x, centers)$label)
set.seed(6001)
agree <- replicate(300, {
  n <- sample(1:30, 1); K <- sample(1:8, 1); p <- sample(1:5, 1)
  X <- matrix(rnorm(n * p), n); ctr <- matrix(rnorm(K * p), K)
  identical(nearest_loop(X, ctr), nearest_matrix(X, ctr))
})
table(agree)


# Is It Worth the Trouble? ----------------------------------------------------

set.seed(6002)
X   <- matrix(runif(40000, 0, 100), ncol = 2)
ctr <- matrix(runif(100, 0, 100), ncol = 2)
t_loop   <- system.time(a <- nearest_loop(X, ctr))[["elapsed"]]
t_matrix <- system.time(b <- nearest_matrix(X, ctr))[["elapsed"]]
c(loop = t_loop, matrix = t_matrix, ratio = t_loop / t_matrix)
identical(a, b)


# Same Function, Different Problem --------------------------------------------

set.seed(6003)
h <- 150; wd <- 260
yy <- matrix(rep(seq(1, 0, length.out = h), wd), h); xx <- matrix(rep(seq(0, 1.73, length.out = wd), each = h), h)
sun  <- pmax(0, 1 - sqrt((xx - 1.15)^2 + (yy - 0.52)^2) / 0.9)
disc <- (xx - 1.15)^2 + (yy - 0.52)^2 < 0.13^2
img <- array(0, c(h, wd, 3))
img[, , 1] <- 0.12 + 0.85 * sun; img[, , 2] <- 0.22 + 0.45 * sun^1.5; img[, , 3] <- 0.42 + 0.15 * (1 - sun)
for (k in 1:3) { L <- img[, , k]; L[disc] <- c(1, 0.86, 0.25)[k]; img[, , k] <- L }
sea <- yy < 0.36 + 0.012 * sin(25 * xx)
glint <- exp(-((xx - 1.15) / (0.10 + 0.5 * (0.36 - yy)))^2) * (sin(150 * yy + 6 * xx) > 0)
for (k in 1:3) { L <- img[, , k]; L[sea] <- (c(0.03, 0.13, 0.26)[k] + c(0.85, 0.55, 0.15)[k] * glint)[sea]; img[, , k] <- L }
img[] <- pmin(1, pmax(0, img + rnorm(length(img), 0, 0.025)))

pixels  <- cbind(red = c(img[, , 1]), green = c(img[, , 2]), blue = c(img[, , 3]))
paints  <- t(col2rgb(c("#0b2545", "#3d4a80", "#9c5a6e", "#e58a3c", "#ffd94a"))) / 255
label   <- nearest_matrix(pixels, paints)
painted <- array(paints[label, ], dim(img))
dim(pixels)

par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2.5, 0.5))
for (k in 1:2) {
  plot(NULL, xlim = c(0, wd), ylim = c(0, h), asp = 1, axes = FALSE, xlab = "", ylab = "", cex.main = 1.8,
       main = c("Original", "Every pixel takes its nearest paint")[k])
  rasterImage(list(img, painted)[[k]], 0, 0, wd, h, interpolate = FALSE)
}


# Right Code, Wrong Question --------------------------------------------------

scaled <- centers; scaled[, 2] <- scaled[, 2] / 10
farm10 <- matrix(c(2, 0.5), nrow = 1)
c(km = rownames(centers)[nearest_matrix(matrix(x, 1), centers)],
  mixed = rownames(centers)[nearest_matrix(farm10, scaled)])


# Checking the Activity With Code ---------------------------------------------

draft <- function(x) {
  P <- x[1]; Q <- Inf
  for (v in x[-1]) {
    if (v < P) { Q <- P; P <- v }
  }
  Q
}

fixed <- function(x) {
  P <- x[1]; Q <- Inf
  for (v in x[-1]) {
    if (v < P) { Q <- P; P <- v }
    else if (v < Q) Q <- v
  }
  Q
}

set.seed(6004)
trials <- replicate(1000, sample(1:20, 7, replace = TRUE))  # one input per column
truth  <- apply(trials, 2, function(x) sort(x)[2])          # an independent referee
sapply(list(draft = draft, fixed = fixed),
       function(f) mean(apply(trials, 2, f) == truth))      # share of correct answers


# Into the Package: SciComp 0.0.1 ---------------------------------------------

# (not run on the slide)
# test_that("nearest_center matches a transparent double loop", {
#   set.seed(1)
#   for (i in 1:30) {
#     X   <- matrix(rnorm(20), 10)
#     ctr <- matrix(rnorm(8), 4)
#     ref <- apply(X, 1, function(x) which.min(apply(ctr, 1, function(m) sum((x - m)^2))))
#     expect_equal(nearest_center(X, ctr), ref)
#   }
# })

