# MSSC 6000 Scientific Computing: Forward Propagation
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/24-nn-forward.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Exactly One Catalyst --------------------------------------------------------

set.seed(6024)
n <- 200
present <- cbind(A = rep(c(0, 1, 0, 1), n / 4), B = rep(c(0, 0, 1, 1), n / 4))
X <- present + rnorm(2 * n, sd = 0.13)
works <- as.numeric(present[, "A"] != present[, "B"])

fit <- glm(works ~ X, binomial)
mean((fitted(fit) > 0.5) == works)

cls_col <- c("#e36414", "#003366")
par(mar = c(4.5, 4.8, 2.5, 1))
plot(X, col = cls_col[works + 1], pch = c(4, 19)[works + 1], cex = 1.6, lwd = 3, asp = 1,
     xlab = "concentration of A", ylab = "concentration of B",
     main = "200 reactions", cex.lab = 1.5, cex.axis = 1.4, cex.main = 1.6)
legend("right", c("works", "fails"), pch = c(19, 4), col = rev(cls_col), pt.lwd = 3,
       cex = 1.4, bg = "white")


# A Linear Model Is One Neuron ------------------------------------------------

par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(-0.3, 3.4), ylim = c(-0.45, 2.5), axes = FALSE, xlab = "", ylab = "")
arrows(c(0.22, 0.22, 0.22), c(2, 1, 0), c(1.42, 1.38, 1.42), c(1.2, 1, 0.8), lwd = 3, col = "grey50", length = 0.15)
arrows(2, 1, 2.75, 1, lwd = 3, col = "grey50", length = 0.15)
points(c(0, 0, 0), c(2, 1, 0), pch = 21, bg = c("#A7D5E8", "#A7D5E8", "#E0E0E0"), cex = 9, lwd = 2)
points(1.7, 1, pch = 21, bg = "#003366", cex = 15, lwd = 2)
text(0, 2:0, expression(x[1], x[2], 1), cex = 2)
text(1.7, 1, expression(sigma(z)), cex = 2.1, col = "white")
text(c(0.85, 0.75, 0.85), c(1.78, 1.12, 0.22), expression(w[1], w[2], b), cex = 2, col = "#e36414")
text(3.05, 1, expression(hat(y)), cex = 2.2)

sigmoid <- function(z) 1 / (1 + exp(-z))
w <- coef(fit)[-1]; b <- coef(fit)[1]
p <- sigmoid(X %*% w + b)
all.equal(as.vector(p), unname(fitted(fit)))


# Stacking Linear Layers Does Not Help ----------------------------------------

set.seed(6000)
W1 <- matrix(rnorm(6), 2, 3); b1 <- rnorm(3)         # 2 inputs, 3 units
W2 <- matrix(rnorm(3), 3, 1); b2 <- rnorm(1)         # 3 units, 1 output
two_layers <- (X %*% W1 + rep(b1, each = n)) %*% W2 + rep(b2, each = n)
one_layer  <- X %*% (W1 %*% W2) + rep(b1 %*% W2 + b2, each = n)
all.equal(two_layers, one_layer)


# The Missing Ingredient: An Activation Function ------------------------------

relu <- function(z) pmax(z, 0)

z <- seq(-4, 4, length.out = 401)
par(mfrow = c(1, 3), mar = c(4.5, 3, 3, 1))
one_act <- function(y, title, col) {
  plot(z, y, type = "l", lwd = 6, col = col, main = title, xlab = "z", ylab = "", cex.lab = 1.8,
       cex.axis = 1.6, cex.main = 2)
  abline(h = 0, v = 0, col = "grey70")
}
one_act(relu(z), "ReLU: max(0, z)", "#003366")
one_act(sigmoid(z), "sigmoid: 1 / (1 + exp(-z))", "#e36414")
one_act(tanh(z), "tanh(z)", "#F26BAA")


# Two Inputs, Two Hidden Units, One Output ------------------------------------

draw_221 <- function() {
  par(mar = c(0, 0, 0, 0))
  plot(NULL, xlim = c(-0.35, 4.6), ylim = c(-0.55, 2.55), axes = FALSE, xlab = "", ylab = "")
  arr <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, lwd = 3, col = "grey55", length = 0.15)
  arr(0.28, 2, 1.65, 2); arr(0.25, 1.88, 1.7, 0.16); arr(0.25, 0.12, 1.7, 1.84); arr(0.28, 0, 1.65, 0)
  arr(2.35, 1.9, 3.7, 1.12); arr(2.35, 0.1, 3.7, 0.88)
  points(c(0, 0), c(2, 0), pch = 21, bg = "#A7D5E8", cex = 11, lwd = 2)
  points(c(2, 2), c(2, 0), pch = 21, bg = "#003366", cex = 14, lwd = 2)
  points(4, 1, pch = 21, bg = "#FFCC00", cex = 13, lwd = 2)
  text(0, c(2, 0), expression(x[1], x[2]), cex = 2.2)
  text(2, c(2, 0), expression(a[1], a[2]), cex = 2.2, col = "white")
  text(4, 1, expression(hat(y)), cex = 2.3)
  text(c(1, 0.62, 0.62, 1), c(2.15, 1.62, 0.38, -0.16), "1", cex = 2, col = "#e36414", font = 2)
  text(c(3.1, 3.1), c(1.72, 0.28), c("1", "-2"), cex = 2, col = "#e36414", font = 2)
  text(2, c(2.46, -0.48), c("bias 0", "bias -1"), cex = 1.6, col = "grey30")
}
draw_221()


# The Four Corners, One Unit at a Time ----------------------------------------

x1 <- c(0, 1, 0, 1); x2 <- c(0, 0, 1, 1)
z1 <- x1 + x2;       z2 <- x1 + x2 - 1
a1 <- relu(z1);      a2 <- relu(z2)
cbind(x1, x2, z1, z2, a1, a2, y_hat = a1 - 2 * a2)


# A Hidden Layer Bends the Plane ----------------------------------------------

blend <- function(P, s_linear, s_relu) {          # input -> z -> relu(z), gradually
  Z <- cbind(P[, 1] + P[, 2], P[, 1] + P[, 2] - 1)
  Q <- (1 - s_linear) * P + s_linear * Z
  Q - s_relu * pmin(Q, 0)
}
grid_lines <- c(lapply(seq(-0.5, 1.5, 0.25), function(v) cbind(v, seq(-0.5, 1.5, 0.05))),
                lapply(seq(-0.5, 1.5, 0.25), function(v) cbind(seq(-0.5, 1.5, 0.05), v)))
draw_fold <- function(s_linear, s_relu, title, line = FALSE, labels = c("x1", "x2")) {
  par(mar = c(4.5, 5, 2.8, 1))
  plot(NULL, xlim = c(-1.9, 4.1), ylim = c(-1.35, 1.75), asp = 1, xlab = labels[1], ylab = labels[2],
       main = title, cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6)
  abline(h = 0, v = 0, col = "grey80")
  for (g in grid_lines) lines(blend(g, s_linear, s_relu), col = "#A7D5E8", lwd = 1.5)
  points(blend(X, s_linear, s_relu), col = cls_col[works + 1], pch = c(4, 19)[works + 1], cex = 1.5, lwd = 3)
  if (line) abline(a = -0.25, b = 0.5, col = "#FFCC00", lwd = 6)
}
draw_fold(0, 0, "The input plane: four clouds, no separating line")
for (s in c(0.25, 0.5, 0.75)) draw_fold(s, 0, "Linear part of the hidden layer: the plane is squeezed ...", labels = c("x1 on its way to z1", "x2 on its way to z2"))
draw_fold(1, 0, "... onto a line. In order: fails, works, fails. Still not separable!", labels = c("z1", "z2"))
for (s in c(0.25, 0.5, 0.75)) draw_fold(1, s, "ReLU pushes negative values to zero: the line bends ...", labels = c("z1 on its way to a1", "z2 on its way to a2"))
draw_fold(1, 1, "... at the corner (1, 0), where the 'works' cases sit", labels = c("a1", "a2"))
draw_fold(1, 1, "Now one line, a1 - 2 a2 = 1/2, separates the classes", TRUE, c("a1", "a2"))
par(mar = c(4.5, 5, 2.8, 1))
g1 <- seq(-1.9, 4.1, length.out = 300); g2 <- seq(-1.35, 1.75, length.out = 200)
image(g1, g2, outer(g1, g2, function(u, v) relu(u + v) - 2 * relu(u + v - 1) > 0.5), asp = 1,
      col = c("#fcf1eb", "#A7D5E880"), xlab = "x1", ylab = "x2", cex.lab = 1.6, cex.axis = 1.4, cex.main = 1.6,
      main = "The same line, seen from the input plane: a band around the 'works' cases")
points(X, col = cls_col[works + 1], pch = c(4, 19)[works + 1], cex = 1.5, lwd = 3)


# One Layer, All Cases at Once ------------------------------------------------

par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(0, 14), ylim = c(0.1, 3.3), axes = FALSE, xlab = "", ylab = "")
box_mat <- function(x, w, h, lab, size, col, tc = "black") {
  rect(x, 1.9 - h / 2, x + w, 1.9 + h / 2, col = col, border = "white", lwd = 2)
  text(x + w / 2, 1.9, lab, cex = 2, col = tc); text(x + w / 2, 1.9 - h / 2 - 0.3, size, cex = 1.6, col = "grey30")
}
box_mat(0.6, 2, 2.6, expression(Z^(l)), "n x 3", "#A7D5E8"); text(3.1, 1.9, "=", cex = 2.5)
box_mat(3.6, 2.7, 2.6, expression(A^(l - 1)), "n x 4", "#A7D5E8")
box_mat(6.8, 2, 1.6, expression(W^(l)), "4 x 3", "#003366", "white"); text(9.3, 1.9, "+", cex = 2.5)
box_mat(9.8, 0.5, 2.6, "1", "n x 1", "#E0E0E0"); box_mat(10.8, 2, 0.5, expression(b^"(l)T"), "1 x 3", "#FFCC00")
rect(3.6, 2.55, 6.3, 2.75, border = "#e36414", lwd = 4); rect(8.4, 1.1, 8.6, 2.7, border = "#e36414", lwd = 4)
rect(2.25, 2.55, 2.45, 2.75, col = "#e36414", border = "#e36414", lwd = 4)


# A Silent Bug: R Recycles Down the Columns -----------------------------------

Z <- matrix(0, 4, 2)
b <- c(10, 20)
Z + b                       # wrong

Z + rep(b, each = nrow(Z))  # right


# The Forward Pass in R -------------------------------------------------------

nn_forward <- function(net, X) {
  n_layers <- length(net)
  A <- c(list(X), vector("list", n_layers)); Z <- vector("list", n_layers)
  for (l in 1:n_layers) {
    Z[[l]] <- A[[l]] %*% net[[l]]$W + rep(net[[l]]$b, each = nrow(X))
    A[[l + 1]] <- if (l < n_layers) relu(Z[[l]]) else Z[[l]]   # last layer: linear
  }
  list(output = A[[n_layers + 1]], cache = list(A = A, Z = Z))
}

xor_net <- list(list(W = matrix(1, 2, 2), b = c(0, -1)),
                list(W = matrix(c(1, -2), 2, 1), b = 0))
as.vector(nn_forward(xor_net, cbind(x1, x2))$output)           # the hand computation
mean((nn_forward(xor_net, X)$output > 0.5) == works)           # the 200 noisy reactions


# Starting Point: Random Weights ----------------------------------------------

nn_init <- function(sizes, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  lapply(seq_len(length(sizes) - 1), function(l) {
    d_in <- sizes[l]; d_out <- sizes[l + 1]
    list(W = matrix(rnorm(d_in * d_out, sd = sqrt(2 / d_in)), d_in, d_out),
         b = numeric(d_out))
  })
}
net <- nn_init(c(2, 16, 16, 2), seed = 6000)
sapply(net, function(layer) dim(layer$W))


# How Large Should Random Weights Be? -----------------------------------------

signal_size <- function(sd, depth = 30, d = 100) {
  a <- matrix(rnorm(50 * d), 50, d)
  for (l in 1:depth) a <- relu(a %*% matrix(rnorm(d^2, sd = sd), d, d))
  sqrt(mean(a^2))
}
set.seed(6000)
sapply(c(sd_0.01 = 0.01, sd_ours = sqrt(2 / 100), sd_1 = 1), signal_size)


# Count the Parameters --------------------------------------------------------

n_par <- function(sizes) (head(sizes, -1) + 1) * sizes[-1]
rbind(small = n_par(c(2, 16, 16, 2)), wide = n_par(c(2, 160, 160, 2)))
c(small = sum(n_par(c(2, 16, 16, 2))), wide = sum(n_par(c(2, 160, 160, 2))))


# Why Matrices? ---------------------------------------------------------------

set.seed(6000)
big   <- nn_init(c(20, 64, 64, 5))
X_big <- matrix(rnorm(5000 * 20), 5000, 20)
one_case <- function(i) nn_forward(big, X_big[i, , drop = FALSE])$output
loop  <- system.time(S1 <- t(sapply(1:5000, one_case)))[["elapsed"]]
batch <- system.time(for (r in 1:10) S2 <- nn_forward(big, X_big)$output)[["elapsed"]]
c(loop = loop, batch = batch / 10, ratio = 10 * loop / batch)
max(abs(S1 - S2))


# A Network Only Eats Numbers -------------------------------------------------

bikes <- data.frame(temp = c(21, 3, 15, -4), hour = c(8, 23.5, 0.5, 17),
                    weather = c("clear", "rain", "clear", "snow"),
                    holiday = c("no", "no", "yes", "no"))
bikes


# Numbers and Categories ------------------------------------------------------

temp_mean <- 11; temp_sd <- 9
(bikes$temp - temp_mean) / temp_sd

one_hot <- function(x, levels) {
  M <- outer(x, levels, "==") + 0
  colnames(M) <- levels
  M
}
one_hot(bikes$weather,
        c("clear", "rain", "snow"))


# Time of Day Lives on a Circle -----------------------------------------------

cyclic <- function(x, period) {
  angle <- 2 * pi * x / period
  cbind(sin = sin(angle), cos = cos(angle))
}
H <- cyclic(bikes$hour, 24)
gap <- function(i, j)
  sqrt(sum((H[i, ] - H[j, ])^2))
c(raw = abs(23.5 - 0.5), circle = gap(2, 3))
c(raw = abs(17 - 8), circle = gap(1, 4))

par(mar = c(4.5, 4.8, 1, 1))
th <- seq(0, 2 * pi, length.out = 200)
plot(sin(th), cos(th), type = "l", asp = 1, col = "grey60", lwd = 3, xlab = "sin", ylab = "cos",
     cex.lab = 1.6, cex.axis = 1.4, xlim = c(-1.25, 1.25), ylim = c(-1.25, 1.25))
hrs <- seq(0, 21, 3); hc <- cyclic(hrs, 24)
points(hc, pch = 19, cex = 1.3, col = "grey40"); text(1.17 * hc, paste0(hrs, "h"), cex = 1.5, col = "grey30")
points(H, pch = 19, cex = 2.6, col = c("#003366", "#e36414", "#e36414", "#003366"))
text(c(0.63, -0.33, 0.33, -0.67), c(-0.38, 0.84, 0.84, -0.2), c("8:00", "23:30", "0:30", "17:00"),
     cex = 1.5, font = 2)


# Assemble X and Count the Inputs ---------------------------------------------

encode <- function(d) cbind(
  temp = (d$temp - temp_mean) / temp_sd,                  # 1
  cyclic(d$hour, 24),                                     # 2
  one_hot(d$weather, c("clear", "rain", "snow")),         # 3
  holiday = as.numeric(d$holiday == "yes"))               # 1
X_bikes <- encode(bikes)
round(X_bikes, 2)

dim(nn_forward(nn_init(c(7, 8, 3), seed = 6000), X_bikes)$output)


# An Image Is a Long Row of Numbers -------------------------------------------

set.seed(6024)
row_id <- matrix(1:20, 20, 30); col_id <- matrix(1:30, 20, 30, byrow = TRUE)
u <- (col_id - 15.5) / 13; h <- row_id - 10.5                     # a leaf: 20 rows, 30 columns
inside <- abs(u) < 1 & abs(h) < 8 * (1 - u^2)
vein <- abs(h) < 1 | (abs(h) + col_id) %% 6 < 1.1
leaf <- ifelse(inside, ifelse(vein, 165, 80), 230) + round(rnorm(600, sd = 9))
leaf[1, 1] <- 255; leaf[leaf > 255] <- 255

pixels <- as.vector(leaf) / 255
x_leaf <- c(pixels, cyclic(15.5, 24))
length(x_leaf)

layout(matrix(1:2, 2), heights = c(4, 1.25))
par(mar = c(0.5, 1, 2.6, 1))
image(1:30, 1:20, t(leaf[20:1, ]), col = gray(0:255 / 255), zlim = c(0, 255), asp = 1, axes = FALSE, xlab = "", ylab = "",
      main = "20 x 30 pixels, 15:30 h", cex.main = 1.8)
par(mar = c(1, 1, 2.6, 1))
plot(NULL, xlim = c(0, 660), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i",
     main = "one row of X: 600 pixels, sin, cos", cex.main = 1.8)
rect(0:599, 0, 1:600, 1, col = gray(pixels), border = NA)
rect(c(606, 633), 0, c(633, 660), 1, col = "#FFCC00", border = "white", lwd = 2)


# Checking the Activity With Code ---------------------------------------------

units <- c(bands = 24, hour = 2, day = 2, habitat = 4, brand = 3, rain = 1,
           log_road = 1, wind = 1, wind_missing = 1)
sizes <- c(sum(units), 32, 16, 5)
sizes
c(n_par(sizes), total = sum(n_par(sizes)))

bird_net <- nn_init(sizes, seed = 6000)
length(unlist(bird_net))
fake_clips <- matrix(rnorm(8 * sizes[1]), 8, sizes[1])     # eight made-up records
dim(nn_forward(bird_net, fake_clips)$output)


# Into the Package: SciComp 0.0.24 --------------------------------------------

# (not run on the slide)
# test_that("nn_forward reproduces the XOR network computed by hand", {
#   fwd <- nn_forward(xor_net, rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 1)))
#   expect_equal(fwd$cache$A[[2]], cbind(c(0, 1, 1, 2), c(0, 0, 0, 1)))
#   expect_equal(as.vector(fwd$output), c(0, 1, 1, 0))
# })

