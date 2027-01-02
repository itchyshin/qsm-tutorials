Quantitative systematic mapping (QSM)

Open https://itchyshin.github.io/qsm-tutorials/ to read the tutorial.
To run the examples, download the repository and unzip it first.
https://github.com/itchyshin/qsm-tutorials/archive/refs/heads/gh-pages.zip

1. Before you start

Unzip the whole download. Keep the files together. In RStudio, choose
Session > Set Working Directory > Choose Directory and select the folder
containing this README.txt and qsm-workflow.R. In R, check for two TRUEs.

    file.exists(c("qsm-workflow.R", "assets/restoration-practice.csv"))

If either answer is FALSE, use getwd() to check the current folder.
Both workbooks are included. The WASH copy omits the published abstracts.
Install the packages once. Allow 10–20 minutes if R compiles from source.

    install.packages(c("readxl", "glmmTMB", "mvtnorm", "remotes"), repos = "https://cloud.r-project.org")

For the rank chapter, install gllvmCV once as well.

    remotes::install_github("itchyshin/qsm-tutorials", subdir = "gllvmCV", upgrade = "never")

Run one command at a time in a fresh R session in the same folder.
The times below are rough guides after installation. The food-policy
example took about two minutes on our test Mac. Your computer may differ.

    source("assets/foundations.R", echo = TRUE)       # about 1 minute
    source("assets/wash.R", echo = TRUE)              # a few minutes
    source("assets/food-policy.R", echo = TRUE)       # about 2–5 minutes
    source("worked-examples/forest-cv.R")             # 10 training fits with gllvmCV
    source("assets/methods-reference.R", echo = TRUE) # a few minutes

To check Tables S1 and S4 without fitting models, use the saved scores.
This shortcut takes a few seconds and uses only base R.

    source("assets/rank-scores.R", echo = TRUE)

Check the simulation counts from the individual records in base R with

    source("simulation/summary.R", chdir = TRUE)

R returns to the top folder automatically. None of these five chapters
starts a full bootstrap or repeats the simulation campaign.

For both maps we used mean absolute error (MAE) to choose the number of
latent variables. The four-outcome Brier score gave us a second way to
check our choice. The mean scores favoured two latent variables for WASH
and three for food policy. For food policy, three and four gave very
similar Brier scores.

Compare ranks using gllvmCV

The forest script fits a model to 240 fictional studies. cv_gllvm()
keeps each study's six responses together and tests both ranks on the
same five groups. Look for five successful fits per rank, then compare
mae_pp and brier. For these unpenalised models we also request AIC and BIC.
If installing from the ZIP, use remotes::install_local("gllvmCV",
upgrade = "never") in place of install_github() above.

For your own map, make a copy of worked-examples/forest-cv.R. Before
running it, specify the study ID, predictor and item columns. If several
studies belong to the same project, use group_col to keep them together
when predicting for new projects. The example requires complete binary
codes. Keep unknown codes distinct from zeros. See the Methods reference
for missing values and gllvmCV/USAGE.md for supported models.

For WASH and food policy, the rank chapter shows how to run cv_gllvm() with the original groups.
Start with the ten food-policy fits before trying all 500.

https://itchyshin.github.io/qsm-tutorials/assets/rank.html#refit-maps

The gllvmCV package code is licensed under GPL-3. This does not change
the terms for the tutorial or the original data.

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
assets/food-rank3.R supplies functions used by assets/food-policy.R. The two score files in
assets, wash-scores.csv and food-scores.csv, give results by fold. The file
counts.csv summarises the simulation.

worked-examples/README.txt explains the two source workbooks, packages,
data preparation, fresh fits, cross-validation, penalties, bootstrap and
additional checks. These optional terminal scripts run from the worked-examples folder.
See worked-examples/original/SOURCES.txt for credits and reuse terms.
The chapter scripts above need no saved model objects.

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
