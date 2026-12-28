# MSSC 6000 Scientific Computing: Reproducible Projects
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/02-projects.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# An Ordinary Email -----------------------------------------------------------

old_dir <- file.path(tempdir(), "sensor paper"); dir.create(old_dir, showWarnings = FALSE)
invisible(file.create(file.path(old_dir, c("analysis.R", "analysis_v2.R", "analysis_final.R", "analysis_final_JM.R",
  "sensors.csv", "sensors_fixed.csv", "sensors_fixed2.csv", "table1.csv", "table1_new.csv", "plots.pptx", ".RData"))))

list.files(old_dir, all.files = TRUE, no.. = TRUE)


# Failure 1: Hidden State -----------------------------------------------------

clean_run <- function(file, dir = dirname(file)) {
  old <- setwd(dir); on.exit(setwd(old))
  out <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", basename(file)), stdout = TRUE, stderr = TRUE)
  cat(out, sep = "\n")
}

threshold <- 3                             # typed in the console last week
script <- c("x <- c(1, 2, 6, 9)",
            "mean(x[x > threshold]) |> print()")
report <- file.path(tempdir(), "report.R")
writeLines(script, report)
source(report)                             # my computer, today

clean_run(report)                          # helper: calls  Rscript --vanilla report.R


# The Quiet Version: No Error at All ------------------------------------------

temp <- c(59, 68, 77)                      # degrees Fahrenheit
temp <- (temp - 32) * 5 / 9                # convert to Celsius
temp
temp <- (temp - 32) * 5 / 9                # Ctrl+Enter once too often
temp


# Failure 2: A Path That Exists Only at Home ----------------------------------

try(setwd("C:/Users/ana/Desktop/thesis/final"))

# (not run on the slide)
# sensors <- read.csv(file.path("data", "sensors.csv"))      # works on every computer


# Failure 3: Loose Randomness -------------------------------------------------

x <- c(12, 15, 9, 22, 17, 30, 11, 14)
boot_ci <- function(x, B = 500)
  quantile(replicate(B, mean(sample(x, replace = TRUE))), c(0.025, 0.975))
rbind(monday = boot_ci(x), tuesday = boot_ci(x))

set.seed(6000); a <- boot_ci(x)
set.seed(6000); b <- boot_ci(x)
identical(a, b)


# A Seed Starts a Stream ------------------------------------------------------

set.seed(1); u <- runif(10)
par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(-1.75, 10.2), ylim = c(0.3, 3.75), axes = FALSE, xlab = "", ylab = "")
lane <- function(y, col, tc, lab) {
  rect(seq_along(col) - 1 + .04, y - .33, seq_along(col) - .04, y + .33, col = col, border = NA)
  text(seq_along(col) - .5, y, sprintf("%.3f", u[seq_along(col)]), cex = 1.7, col = tc, font = 2)
  text(-0.1, y, lab, adj = 1, cex = 1.55)
}
nv <- "#003366"; lb <- "#A7D5E8"; og <- "#e36414"; gr <- "#E0E0E0"
lane(2.55, c(rep(nv, 3), rep(lb, 5), gr, gr), c(rep("white", 3), rep("black", 5), "grey55", "grey55"), "original script")
lane(1.0, c(rep(nv, 3), og, rep(lb, 5), gr), c(rep("white", 4), rep("black", 5), "grey55"), "one line added")
text(c(1.5, 5.5), 3.25, c("simulate data", "bootstrap"), cex = 1.55, font = 2, col = c(nv, "#2a7fa0"))
text(c(1.5, 3.5, 6.5), 1.7, c("simulate data", "jitter", "bootstrap"), cex = 1.55, font = 2, col = c(nv, og, "#2a7fa0"))

set.seed(1); data <- runif(3);              boot <- runif(5); boot
set.seed(1); data <- runif(3); j <- runif(1); boot <- runif(5); boot


# Two Seed Mistakes -----------------------------------------------------------

one_mean <- function() mean(rnorm(20))
bad <- replicate(1000, {
  set.seed(1); one_mean() })
set.seed(6000)
good <- replicate(1000, one_mean())
c(bad = sd(bad), good = sd(good),
  theory = 1 / sqrt(20))

p_value <- function(seed) {
  set.seed(seed)
  t.test(rnorm(20))$p.value
}
p <- sapply(1:500, p_value)
cat("seed", which.min(p),
    "gives p =", signif(min(p), 2))


# One Stream per Task ---------------------------------------------------------

RNGkind("L'Ecuyer-CMRG"); set.seed(6000)              # a generator with streams
streams <- list(.Random.seed)
for (t in 2:4) streams[[t]] <- parallel::nextRNGStream(streams[[t - 1]])

run_task <- function(t) {
  assign(".Random.seed", streams[[t]], envir = globalenv())
  mean(rnorm(100))
}
rbind(laptop = sapply(1:4, run_task), cluster = rev(sapply(4:1, run_task)))

RNGkind("default")


# A Place for Everything ------------------------------------------------------

create_analysis <- function(path) {
  if (dir.exists(path)) stop("Folder exists: ", path)          # never overwrite work
  for (d in c("R", "data", "output"))
    dir.create(file.path(path, d), recursive = TRUE)
  writeLines(c("# My analysis", "", "In this folder: `Rscript run.R`"),
             file.path(path, "README.md"))
  writeLines(c("set.seed(6000)", "for (f in dir('R', full.names = TRUE)) source(f)"),
             file.path(path, "run.R"))
  invisible(path)
}
root <- file.path(tempdir(), "sensors")
create_analysis(root)
list.files(root)


# The Whole Analysis Is One Command -------------------------------------------

set.seed(6014)
sensors <- data.frame(sensor = 1:20, value = round(rnorm(20, 20, 2), 1)); sensors$value[14] <- 85
write.csv(sensors, file.path(root, "data", "sensors.csv"), row.names = FALSE)
writeLines(c(
  "clean_data <- function(d, drop) d[!d$sensor %in% drop, ]",
  "boot_mean  <- function(x, B) {",
  "  b <- replicate(B, mean(sample(x, replace = TRUE)))",
  "  c(mean = mean(x), lower = quantile(b, .025, names = FALSE), upper = quantile(b, .975, names = FALSE))",
  "}"), file.path(root, "R", "steps.R"))
run_lines <- c(
  'set.seed(6000)',
  'source("R/steps.R")                            # clean_data(), boot_mean()',
  'drop    <- integer(0)                          # sensors to leave out',
  'sensors <- read.csv("data/sensors.csv")',
  'kept    <- clean_data(sensors, drop)',
  'table1  <- round(boot_mean(kept$value, B = 2000), 2)',
  'write.csv(t(table1), "output/table1.csv", row.names = FALSE)',
  'print(table1)')
writeLines(run_lines, file.path(root, "run.R"))

cat(readLines(file.path(root, "run.R")), sep = "\n")

clean_run(file.path(root, "run.R"))

writeLines(sub("integer(0)  ", "14          ", run_lines, fixed = TRUE), file.path(root, "run.R"))

clean_run(file.path(root, "run.R"))


# Raw Data Is Read-Only -------------------------------------------------------

raw <- file.path(root, "data", "sensors.csv")
before <- unname(tools::md5sum(raw))                    # a fingerprint of the file
txt <- readLines(raw); writeLines(sub("85", "20", txt), raw)
c(before = before, after = unname(tools::md5sum(raw)))

writeLines(txt, raw)


# Something Changed. What Must Be Re-Run? -------------------------------------

needs <- list(
  raw = NULL,       style  = NULL,
  clean = "raw",    model  = "clean",
  fig1  = c("clean", "style"),
  fig2  = c("model", "style"),
  table = "model",
  report = c("fig1", "fig2", "table"))
minutes <- c(raw = 0, style = 0,
  clean = 2, model = 60, fig1 = 1,
  fig2 = 1, table = 1, report = 3)

pos <- rbind(raw = c(0, 3), style = c(0, 0.6), clean = c(1, 3), model = c(2, 3.6), fig1 = c(3.05, 0.6),
             fig2 = c(3.05, 2.1), table = c(3.05, 3.6), report = c(4.1, 2.1))
node_col <- c(ok = "#003366", stale = "#e36414", run = "#FFCC00", input = "#A7D5E8")
draw_graph <- function(state, title = "", cex = 1.5) {
  par(mar = c(0.3, 0.3, 2.6, 0.3))
  plot(NULL, xlim = c(-0.45, 4.55), ylim = c(0.1, 4.1), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.6)
  for (to in names(needs)) for (from in needs[[to]]) {
    a <- pos[from, ]; b <- pos[to, ]; v <- b - a
    edge <- min(.4 / abs(v[1]), .27 / abs(v[2]))               # where the line leaves the box
    late <- state[to] == "stale" && state[from] %in% c("stale", "run")
    p1 <- a + v * edge; p2 <- b - v * (edge + .03)
    arrows(p1[1], p1[2], p2[1], p2[2], lwd = 3, length = .13, col = if (late) "#e36414" else "grey60")
  }
  rect(pos[, 1] - .4, pos[, 2] - .27, pos[, 1] + .4, pos[, 2] + .27, col = node_col[state[rownames(pos)]], border = NA)
  text(pos, labels = rownames(pos), cex = cex, font = 2,
       col = ifelse(state[rownames(pos)] %in% c("run", "input"), "black", "white"))
}
st0 <- setNames(rep("ok", 8), names(needs)); st0[c("raw", "style")] <- "input"
draw_graph(st0, "An arrow means: is needed by")


# Invalidate, Then Rebuild in Order -------------------------------------------

stale <- function(changed, needs) {
  repeat {
    hit <- names(needs)[sapply(needs, function(d) any(d %in% changed))]
    if (all(hit %in% changed)) return(changed)
    changed <- union(changed, hit)
  }
}
run_order <- function(needs) {
  done <- character(0)
  while (length(done) < length(needs)) {
    ready <- names(needs)[sapply(needs, function(d) all(d %in% done))]
    if (all(ready %in% done)) stop("circular dependency")
    done <- union(done, ready)
  }
  done
}
scenario <- function(input, text) {
  state <- setNames(rep("ok", 8), names(needs)); state[c("raw", "style")] <- "input"
  state[input] <- "stale"; draw_graph(state, text)
  wave <- input
  repeat {                                                     # spread one arrow at a time
    nxt <- setdiff(names(needs)[sapply(needs, function(d) any(d %in% wave))], names(state)[state == "stale"])
    if (length(nxt) == 0) break
    state[nxt] <- "stale"; wave <- nxt
    draw_graph(state, sprintf("Out of date, because something they need is out of date: %s", paste(nxt, collapse = ", ")))
  }
  todo <- intersect(run_order(needs), setdiff(stale(input, needs), input)); clock <- 0
  state[input] <- "input"
  for (s in todo) {
    state[s] <- "run"; clock <- clock + minutes[s]
    draw_graph(state, sprintf("Run '%s': everything it needs is up to date.  Clock: %d min", s, clock)); state[s] <- "ok"
  }
  draw_graph(state, sprintf("Up to date again after %d minutes. Untouched: %s", clock,
    { u <- setdiff(names(needs), c(todo, "raw", "style")); if (length(u)) paste(u, collapse = ", ") else "nothing" }))
}
scenario("raw", "A raw value was corrected. Every number that depends on it is now suspect.")
scenario("style", "New color palette. The data and the model do not care.")


# The Invalidation Rule in Code -----------------------------------------------

stale <- function(changed, needs) {
  repeat {
    hit <- names(needs)[sapply(needs, function(d) any(d %in% changed))]
    if (all(hit %in% changed)) return(changed)        # nothing new: stop
    changed <- union(changed, hit)                    # spread one arrow further
  }
}

sapply(c("raw", "style", "model", "fig2"), function(s) sum(minutes[stale(s, needs)]))


# In Which Order? -------------------------------------------------------------

run_order <- function(needs) {
  done <- character(0)
  while (length(done) < length(needs)) {
    ready <- names(needs)[sapply(needs, function(d) all(d %in% done))]
    if (all(ready %in% done)) stop("circular dependency")
    done <- union(done, ready)
  }
  done
}
run_order(needs)

try(run_order(list(a = "b", b = "c", c = "a")))


# Your Code Did Not Change. R Did. --------------------------------------------

set.seed(1, sample.kind = "Rounding");  r_35 <- sample(100, 6)   # R before 3.6.0
set.seed(1, sample.kind = "Rejection"); r_36 <- sample(100, 6)   # R since 2019
rbind(r_35, r_36)

# (not run on the slide)
# renv::init()       # once per project
# renv::snapshot()   # after adding packages
# renv::restore()    # on a new computer

cat(sprintf('```json
"R": { "Version": "%s" },
"Packages": {
  "ggplot2": {
    "Package": "ggplot2",
    "Version": "%s",
    "Source": "Repository" } }
```', getRversion(), packageVersion("ggplot2")))


# Checking the Activity With Code ---------------------------------------------

set.seed(6000); d <- data.frame(plot = 1:12, yield = round(rnorm(12, 180, 15)))
b <- replicate(999, { set.seed(1); mean(sample(d$yield, replace = TRUE)) })
quantile(b, c(0.025, 0.975))                          # width zero!

analysis <- function(d, drop = 7, kg_per_ha = 62.77, seed = 6000, B = 999) {
  set.seed(seed)
  yield_kg <- d$yield[!d$plot %in% drop] * kg_per_ha  # new name, named constant
  quantile(replicate(B, mean(sample(yield_kg, replace = TRUE))), c(0.025, 0.975))
}
rbind(first = analysis(d), second = analysis(d))


# A Package Is the Strictest Kind of Project ----------------------------------

# (not run on the slide)
# usethis::create_package("SciComp")
# usethis::use_r("lec01-centers")
# usethis::use_testthat()
# usethis::use_test("lec01")
# devtools::load_all()   # try it
# devtools::document()   # write help
# devtools::test()       # run tests


# Into the Package: SciComp 0.0.2 ---------------------------------------------

run_info <- function() {
  ships_with_r <- function(p) identical(packageDescription(p)$Priority, "base")
  pkgs <- Filter(Negate(ships_with_r), .packages())
  list(r_version = R.version.string, platform = R.version$platform, rng = RNGkind(),
       packages = sapply(pkgs, function(p) as.character(packageVersion(p))))
}
str(run_info(), vec.len = 2)

