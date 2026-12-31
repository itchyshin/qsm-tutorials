Quantitative systematic mapping (QSM)

Open https://itchyshin.github.io/qsm-tutorials/ to read the tutorial.
To run the examples, download the repository and unzip it first.
https://github.com/itchyshin/qsm-tutorials/archive/refs/heads/gh-pages.zip

1. Start with the results

Open R in the top folder and run these two lines.

    setwd("assets")
    source("rank-scores.R")

This reproduces Tables S1 and S4 from the saved fold scores and simulation
counts. You need only base R. Return to the top folder with setwd("..").
To check the simulation counts directly from the individual results, run

    setwd("simulation")
    source("summary.R")
    setwd("..")

For both maps we used mean absolute error (MAE) to choose the number of
latent variables. The four-outcome Brier score gave us a second way to
check our choice. The mean scores favoured two latent variables for WASH
and three for food policy. For food policy, three and four gave very
similar Brier scores.

2. Find the example you want

index.html                       Chapter guide
foundations.html                 Fictional forest-restoration example
wash.html                        WASH, one record per study
food-policy.html                 Food policy, one record per article
assets/rank.html                 Choosing the number of latent variables
methods-reference.html           Model checks and optional examples

The HTML pages contain the code alongside the explanations. The directories
ending in _files supply their formatting and navigation. Keep them together.
For the interactive plot, open food-policy.html and follow the link to
rotate the ordination. The table below it gives the same 11 sets of loadings.

3. Work with the data

first-fit.R and qsm-workflow.R contain the introductory R examples.
assets/restoration-practice.csv and assets/wash-practice.xlsx are fictional.
assets/food-rank3.R fits the food-policy example. The two score files in
assets, wash-scores.csv and food-scores.csv, give results by fold. The file
counts.csv summarises the simulation.

worked-examples/README.txt explains the two source workbooks, packages,
data preparation, fresh fits, cross-validation, penalties, bootstrap and
additional checks. Start in that folder to work with the included data.
See worked-examples/original/SOURCES.txt for credits and reuse terms.
The saved-fit route in the web chapters refers to the authors' local
analysis archive. Use the fresh-fit route with the public files.

simulation/README.txt explains the R scripts, seeds and numerical results
for 300 simulated maps and a separate exploration with 12 smaller maps.
Two of the 300 maps lacked a usable fit in one fold. The files retain
both failures. We compared the criteria using the other 298 maps.
The long fitting scripts are optional. Read the instructions before
starting them. New numerical fits can differ across software versions.

food-figures/README.txt explains how to draw the food-policy figures.
The original WASH and conceptual artwork is shown in the tutorial.
The data and analysis scripts do not reproduce every typesetting step.

Please report problems at https://github.com/itchyshin/qsm-tutorials/issues
and include the chapter, step, package versions and error message.
