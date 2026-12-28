# scicomp-s27

Course webpage for MSSC 6000 - Scientific Computing, Marquette University, Spring 2027  
Site: https://mmadoliat.github.io/scicomp-s27/

## Structure
- `_quarto.yml` - website configuration (style follows compstat-s27 and RegAna-f26)
- `index.qmd` - schedule, read from the Google Sheet "MSSC 6000 - Spring 2027 - Schedule"
- `prep.qmd` - weekly preparation: readings and questions for the Tuesday quizzes
- `slides/` - Quarto revealjs decks, one per lecture (`NN-topic.qmd`; there is no 15, the midterm)
  - `slides/slides.scss` - house theme, plus the activity, package and preparation boxes
  - `slides/R/stepper.R`, `slides/stepper.html` - step-by-step animations and the activity timer
- `code/` - R code of each deck (extracted with `knitr::purl`)
- `python/` - optional Python version of each lecture
- `hw/` - homework assignments (no solutions are posted in this repository)
- `_freeze/` - cached execution results, so GitHub Actions does not re-run the decks

The companion R package lives in https://github.com/mmadoliat/SciComp

## Animations
Any chunk that draws several plots becomes an animation with play, pause and step buttons:

````
```{r}
#| label: my-anim
#| opts.label: anim
#| interval: 1.5
#| fig-asp: 0.45
for (s in steps) draw(s)     # one plot = one frame
```
````

## Rendering
```r
renv::restore()              # once
```
Then `quarto render` (or Render in RStudio/Positron), commit, and push. GitHub Actions publishes the site to the `gh-pages` branch.
After changing a deck, update its R script with `Rscript code/purl.R`.
