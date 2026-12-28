# MSSC 6000 Scientific Computing: Version Control with Git
# R code from the slides: https://mmadoliat.github.io/scicomp-s27/slides/04-git.html
# Run it from top to bottom in a fresh session.

library(ggplot2)
options(digits = 4)
dev.new(width = 13, height = 6)      # the plots are drawn for a wide window

# Lecture 4: Version Control with Git -----------------------------------------

blank <- tempfile("gitconfig"); invisible(file.create(blank))
Sys.setenv(GIT_CONFIG_GLOBAL = blank, GIT_CONFIG_NOSYSTEM = "1", GIT_TERMINAL_PROMPT = "0")   # this session only
clock <- as.POSIXct("2027-01-28 20:00:00", tz = "UTC")
me    <- "Ana"
new_repo <- function(name) {
  path <- file.path(tempdir(), name); unlink(path, recursive = TRUE); dir.create(path); path
}
repo <- new_repo("SciComp")
git <- function(cmd, show = TRUE, dir = repo) {
  clock <<- clock + 60
  when <- format(clock, "%Y-%m-%dT%H:%M:%S+0000")
  Sys.setenv(GIT_AUTHOR_DATE = when, GIT_COMMITTER_DATE = when)
  cfg <- paste("-c", c(paste0("user.name=", me), paste0("user.email=", tolower(me), "@example.org"),
    "commit.gpgsign=false", "core.autocrlf=false", "init.defaultBranch=main", "advice.detachedHead=false",
    "advice.pushUpdateRejected=false", "core.abbrev=7", "color.ui=false", "merge.conflictStyle=merge", "pull.rebase=false"))
  out <- suppressWarnings(system2("git", c("--no-pager", "-C", shQuote(dir), cfg, cmd), stdout = TRUE, stderr = TRUE))
  attributes(out) <- NULL
  if (show && length(out)) cat(out, sep = "\n")
  invisible(out)
}
write_file <- function(name, lines, dir = repo) {
  path <- file.path(dir, name); dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  con <- file(path, "wb"); on.exit(close(con)); writeLines(lines, con, sep = "\n")
}
show_file <- function(name, dir = repo, n = -1L) cat(readLines(file.path(dir, name), n), sep = "\n")
run_tests <- function(dir = repo) {                 # clean environment: all of R/, then all of tests/
  env <- new.env()
  msg <- tryCatch({
    for (f in list.files(file.path(dir, c("R", "tests")), full.names = TRUE)) sys.source(f, env)
    "all tests passed"
  }, error = function(e) paste("TEST FAILED:", conditionMessage(e)))
  cat(msg, "\n")
}
run_code <- function(code, dir = repo) {            # evaluate one line with the functions of the repository
  env <- new.env()
  for (f in list.files(file.path(dir, "R"), full.names = TRUE)) sys.source(f, env)
  eval(parse(text = code), env)
}


# Three Places on Your Computer, One Elsewhere --------------------------------

par(mar = c(0, 0, 0, 0))
plot(NULL, xlim = c(0.4, 4.6), ylim = c(-0.75, 1.75), axes = FALSE, xlab = "", ylab = "")
rect(0.42, -0.72, 3.5, 1.72, col = "#F5F5F5", border = NA); text(0.47, 1.55, "your computer", adj = 0, cex = 1.5, col = "grey40")
bx <- c("#A7D5E8", "#FFCC00", "#003366", "#e36414"); tx <- c("black", "black", "white", "white")
rect(1:4 - .3, 0.1, 1:4 + .3, 0.95, col = bx, border = NA)
text(1:4, 0.66, c("working files", "staging area", "commits", "GitHub"), cex = 1.75, font = 2, col = tx)
text(1:4, 0.33, c("what you edit", "the next snapshot", "all snapshots", "a shared copy"), cex = 1.4, col = tx)
arrows(1:3 + .31, 0.75, 2:4 - .32, 0.75, lwd = 4, length = .13, col = "#003366")
text(1:3 + .5, 1.12, c("git add", "git commit", "git push"), cex = 1.5, font = 2, col = "#003366", family = "mono")
arrows(2:4 - .32, 0.3, 1:3 + .31, 0.3, lwd = 3, length = .13, col = "grey55", lty = 1)
arrows(c(3, 3), c(0.05, -0.3), c(3, 1), c(-0.3, -0.3), lwd = 3, length = c(0, .13), col = "grey55")
arrows(1, -0.3, 1, 0.05, lwd = 3, length = .13, col = "grey55")
text(c(1.5, 2.5, 3.5), -0.08, c("git restore", "restore --staged", "git fetch"), cex = 1.25, col = "grey35", family = "mono")
text(2.2, -0.5, "git switch: put another snapshot into the working files", cex = 1.35, col = "grey35", family = "mono")


# The First Snapshot ----------------------------------------------------------

git("init --quiet")                          # once per project
write_file("R/spread.R", c("spread <- function(x) {", "  max(x) - min(x)", "}"))
git("status --short")                        # ?? = Git does not know this yet

git("add R/spread.R")
git("status --short")                        # A = will be added by the next commit

git('commit -m "Add spread(), the range of a sample"')


# What Is in a Commit? --------------------------------------------------------

git("cat-file -p HEAD")                      # HEAD = the commit I am standing on


# Look Before You Commit ------------------------------------------------------

write_file("README.md", c("# SciComp", "Teaching functions for MSSC 6000."))
write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)", "  max(x) - min(x)", "}"))

git("status --short")
git("diff")

git("add R/spread.R")
git('commit -m "Stop when x is empty"')
git("add README.md")
git('commit -m "Add a README"')

git("log --oneline")


# A Branch Is a Label ---------------------------------------------------------

git("branch robust")                         # make a new branch
git("branch -v")                             # * marks where I am

git("switch robust")
write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)",
                           "  diff(range(x, na.rm = TRUE))", "}"))
git('commit -am "Ignore missing values"')    # -a: stage all changed known files
git("branch -v")


# The Graph Grows -------------------------------------------------------------

ops <- list(
  list("commit", "A"), list("commit", "B"), list("commit", "C"), list("branch", "robust"), list("switch", "robust"),
  list("commit", "D"), list("commit", "E"), list("switch", "main"), list("commit", "F"), list("base", "robust"),
  list("merge", "robust", "M"), list("delete", "robust"))
g <- list(parents = list(), lane = character(0), refs = c(main = NA), head = "main")
ancestors <- function(id, parents) {
  seen <- character(0); todo <- id
  while (length(todo)) { v <- todo[1]; todo <- todo[-1]
    if (!v %in% seen) { seen <- c(seen, v); todo <- c(todo, parents[[v]]) } }
  seen
}
merge_base <- function(a, b, parents) {
  both <- intersect(ancestors(a, parents), ancestors(b, parents))
  both[!sapply(both, function(v) any(sapply(setdiff(both, v), function(w) v %in% ancestors(w, parents))))]
}
apply_op <- function(g, op) {
  here <- g$refs[[g$head]]
  switch(op[[1]],
    commit = { g$parents[[op[[2]]]] <- if (is.na(here)) character(0) else here
               g$lane[op[[2]]] <- g$head; g$refs[g$head] <- op[[2]] },
    branch = g$refs[op[[2]]] <- here,
    switch = g$head <- op[[2]],
    merge  = { g$parents[[op[[3]]]] <- c(here, g$refs[[op[[2]]]]); g$lane[op[[3]]] <- g$head; g$refs[g$head] <- op[[3]] },
    delete = g$refs <- g$refs[names(g$refs) != op[[2]]])
  g
}
say <- function(op, g) {
  now <- g$refs[[g$head]]; p <- g$parents[[now]]
  switch(op[[1]],
    commit = if (length(p) == 0) sprintf("git commit: snapshot %s, the first one. The label '%s' points to it.", now, g$head)
             else sprintf("git commit: new snapshot %s with parent %s. The label '%s' moves to %s.", now, p, g$head, now),
    branch = sprintf("git branch %s: a second label on the same commit. No file is copied.", op[[2]]),
    switch = sprintf("git switch %s: only HEAD moves. The working files now show snapshot %s.", op[[2]], now),
    base   = "git merge starts: which commit do both branches come from? The merge base, C.",
    merge  = sprintf("git merge %s: new snapshot %s with two parents, %s and %s.", op[[2]], now, p[1], p[2]),
    delete = sprintf("git branch -d %s: the label is gone. The commits stay, %s still reaches them.", op[[2]], now))
}
draw_history <- function(g, title, glow = character(0), base = character(0)) {
  par(mar = c(0.3, 0.3, 3, 0.3))
  plot(NULL, xlim = c(0.4, 7.9), ylim = c(-1.35, 2.35), axes = FALSE, xlab = "", ylab = "", main = title, cex.main = 1.6)
  ids <- names(g$parents); px <- setNames(seq_along(ids), ids); py <- setNames(ifelse(g$lane[ids] == "main", 0, 1.1), ids)
  for (v in ids) for (p in g$parents[[v]]) {
    d <- c(px[p] - px[v], py[p] - py[v]); u <- d / sqrt(sum(d^2)) * c(.27, .27)
    arrows(px[v] + u[1], py[v] + u[2], px[p] - u[1], py[p] - u[2], lwd = 3.5, length = .14, col = "grey45")
  }
  points(px, py, pch = 21, cex = 8.5, lwd = 3, col = ifelse(ids %in% base, "#e36414", "white"),
         bg = ifelse(ids %in% base, "#FFCC00", ifelse(ids %in% glow, "#e36414", ifelse(py > 0, "#A7D5E8", "#003366"))))
  text(px, py, ids, cex = 1.9, font = 2, col = ifelse(ids %in% base | (py > 0 & !ids %in% glow), "black", "white"))
  for (r in names(g$refs)) if (!is.na(g$refs[[r]])) {
    at <- g$refs[[r]]; up <- if (r == "main") -1 else 1; y <- py[at] + up * 0.85
    cur <- r == g$head
    rect(px[at] - .42, y - .2, px[at] + .42, y + .2, col = if (cur) "#FFCC00" else "white", border = "grey30", lwd = 2)
    text(px[at], y, r, cex = 1.55, font = 2)
    arrows(px[at], y - up * .22, px[at], py[at] + up * .33, lwd = 2.5, length = .1)
    if (cur) text(px[at] + .47, y, "HEAD", adj = 0, cex = 1.35, font = 2, col = "#e36414")
  }
}
for (op in ops) {
  g <- apply_op(g, op)
  now <- g$refs[[g$head]]
  base <- if (op[[1]] %in% c("base", "merge")) merge_base(if (op[[1]] == "base") now else g$parents[[now]][1], g$refs[["robust"]], g$parents) else character(0)
  draw_history(g, say(op, g), glow = if (op[[1]] %in% c("commit", "merge")) now, base = base)
}


# The Same History, in Real Git -----------------------------------------------

write_file("tests/test-spread.R", "stopifnot(spread(c(1, NA, 4)) == 3)")

git("add tests"); git('commit -m "Test spread() with missing values"')          # E
git("switch main")
write_file("README.md", c("# SciComp", "Functions for MSSC 6000, Spring 2027."))
git('commit -am "Mention the semester"')                                        # F
git('merge robust -m "Merge branch robust"')                                    # M

git("log --oneline --graph")


# A Conflict, Live ------------------------------------------------------------

git("switch -c halves")
write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)", "  diff(range(x, na.rm = TRUE)) / 2", "}"))
git('commit -am "Return half the range"')
git("switch main")
write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)", "  diff(range(x[is.finite(x)]))", "}"))
git('commit -am "Ignore infinite values too"')

git("merge halves")
show_file("R/spread.R")


# Resolve, Test, Commit -------------------------------------------------------

write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)",
                           "  diff(range(x[is.finite(x)])) / 2", "}"))
run_tests()

write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)",
                           "  diff(range(x[is.finite(x)]))", "}"))
run_tests()
git("add R/spread.R")                              # add = "this conflict is resolved"
git('commit -m "Merge halves, but keep the full range (contract)"')


# Checking the Activity: What Git Does ----------------------------------------

act  <- new_repo("activity")
base <- c("report <- function(x, digits = 2) {", "  x <- x[!is.na(x)]", "  center <- mean(x)", "  n <- length(x)",
          "  spread <- sd(x)", "  out <- c(n, center, spread)", "  round(out, digits)", "}")
ana <- base; ana[1] <- sub("digits", "places", base[1]); ana[3] <- "  center <- median(x)"; ana[7] <- "  round(out, places)"
ben <- base; ben[3] <- "  center <- mean(x, trim = 0.1)"; ben[5] <- "  spread <- mad(x)"
git("init --quiet", dir = act)
write_file("R/report.R", base, act); git("add .", dir = act); git('commit -m "Add report()"', dir = act)
git("switch -c ben", dir = act)
write_file("R/report.R", ben, act); write_file("R/short.R", "short <- function(x) report(x, digits = 1)", act)
git("add .", dir = act); git('commit -m "Robust spread, add short()"', dir = act)
git("switch main", dir = act); git("switch -c ana", dir = act)
write_file("R/report.R", ana, act); git('commit -am "Use the median, rename digits"', dir = act)

git("merge ben", dir = act)
show_file("R/report.R", dir = act, n = 11)            # all but the closing brace


# The Conflict That Git Did Not Report ----------------------------------------

merged <- ana; merged[5] <- ben[5]                    # median(x) and mad(x)
write_file("R/report.R", merged, act)
write_file("tests/test-report.R", "stopifnot(length(short(c(1, 5, 9))) == 3)", act)
git("add .", dir = act)
git("status --short", dir = act)                      # no conflict left
run_tests(act)


# Revert: History Is Not Erased, It Is Corrected ------------------------------

write_file("R/spread.R", c("spread <- function(x) {", "  stopifnot(length(x) > 0)", "  x[length(x)] - x[1]", "}"))

git('commit -am "Make spread() faster"', show = FALSE)
run_tests()
run_code("spread(c(4, 1, 9))")                     # "this should be 8"

git("revert --no-edit HEAD", show = FALSE)
run_code("spread(c(4, 1, 9))")
git("log --oneline -2")


# Let Git Find the Culprit ----------------------------------------------------

bis <- new_repo("area"); git("init --quiet", dir = bis)
for (k in 1:13) {
  body <- if (k < 9) "circle_area <- function(r) pi * r^2" else "circle_area <- function(r) 3.14 * r^2"
  write_file("R/area.R", c(sprintf("# revision %d", k), body), bis)
  git("add .", dir = bis); git(sprintf('commit -m "%s"', if (k == 9) "Use a simpler constant" else paste("Revision", k)), dir = bis)
}

git("bisect start HEAD HEAD~12", dir = bis, show = FALSE)        # bad, then good
repeat {
  source(file.path(bis, "R", "area.R"))                          # current version
  verdict <- if (isTRUE(all.equal(circle_area(2), 4 * pi))) "good" else "bad"
  answer  <- git(paste("bisect", verdict), dir = bis, show = FALSE)
  cat(verdict, "->", answer[1], "\n")
  if (grepl("first bad commit", answer[1])) break
}
git(paste("show --oneline --no-patch", substr(answer[1], 1, 7)), dir = bis)


# What Does Not Belong in Git -------------------------------------------------

write_file("output/figure1.png", "x"); write_file(".Rhistory", "x"); write_file(".Renviron", "API_KEY=123"); write_file("data/sensors.csv", "x")

git("status --short")
write_file(".gitignore",
  c(".Rhistory", ".RData", ".Renviron",
    "output/"))
git("status --short")


# GitHub Is One More Copy -----------------------------------------------------

git("add .gitignore data"); git('commit -m "Add data and .gitignore"')
git("init --bare --quiet ../hub.git"); git("remote add origin ../hub.git"); git("push --quiet -u origin main")
git("clone --quiet hub.git ben", dir = tempdir()); ben_dir <- file.path(tempdir(), "ben")
me <- "Ben"
write_file("R/iqr.R", "iqr <- function(x) diff(quantile(x, c(0.25, 0.75), names = FALSE))", ben_dir)
git("add .", dir = ben_dir); git('commit -m "Add iqr()"', dir = ben_dir); git("push --quiet", dir = ben_dir)
me <- "Ana"
write_file("README.md", c("# SciComp", "Functions for MSSC 6000, Spring 2027.", "Install: remotes::install_github()"))

git('commit -am "Explain the installation"', show = FALSE)
git("push")

git("pull --no-edit", show = FALSE)
run_tests()
git("push")


# Your First Pull Request to SciComp ------------------------------------------

# (not run on the slide)
# library(usethis)
# create_from_github("mmadoliat/SciComp",
#                    fork = TRUE)
# pr_init("group3-trim-mean")  # branch
# # write R/, tests/, #' help
# devtools::test()
# # commit in the Git pane
# pr_push()                    # opens GitHub
# # answer the review, commit, pr_push()
# pr_finish()                  # after merge


# SciComp 0.0.3 ---------------------------------------------------------------

# (not run on the slide)
# usethis::use_news_md()
# usethis::use_version("patch")
# remotes::install_github(
#   "mmadoliat/SciComp@v0.0.4")

