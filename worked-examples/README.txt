WASH and food policy

In the WASH example, we are interested in which outcomes a study reported.
Several publications can describe the same study. In the food-policy
example, we are interested in what an article reported. One article can
describe several interventions. Consequently, we need to do a little work
before fitting either GLLVM. We first show how we obtained one row per
study for WASH and one row per article for food policy.

Getting the data

For the chapter examples, follow the top-level README.txt in R. The
commands below are for optional reproduction of the longer analyses.
Use a terminal in worked-examples for these commands only. The original subfolder already contains the two
Excel files below. We omitted the WASH abstracts. See original/SOURCES.txt.
The R scripts prepare the data supplied by the authors of the two maps.

1. Macura et al., supplemental file 6 (Evidence database)
   original/wash-original-supplement-S6.xlsx
   https://pmc-oa-opendata.s3.amazonaws.com/PMC9884933.1/bmjgh-2022-010850supp008.xlsx
   https://pmc.ncbi.nlm.nih.gov/articles/PMC9884933/

2. Ran et al., additional file 5 (sheet 5.Database)
   original/ran-2024-map.xlsx
   https://ndownloader.figshare.com/files/48547791
   https://doi.org/10.6084/m9.figshare.26705739

In R, install the packages once. Use a version of glmmTMB that supports
priors on reduced-rank random effects. The supplement gives the versions used for
the WASH model. Record your own versions with sessionInfo() in R.

    install.packages(c("readxl", "glmmTMB", "mvtnorm"), repos = "https://cloud.r-project.org")

Run the following commands in a terminal, starting in this folder.

    Rscript prepare-wash.R
    Rscript prepare-food.R

The first script checks the summaries for studies with several publications.
Of the 25 themes, we retained the 21 coded for at least ten studies.
The second script combines 267 intervention records into 227 articles.
Check the counts printed by the scripts (463 studies and 227 articles).
The prepared files remain in the prepared subfolder.

Fitting the GLLVMs

Allow several minutes per model. The full food-policy analysis tries
30 starting values. The web chapter uses 12 for the sensitivity fit.

    Rscript examples.R wash
    Rscript examples.R food

The first command fits a GLLVM with two latent variables. Consider the
two percentages printed at the end. Among studies coded for WASH knowledge,
how often was service quality also coded? We give this percentage for
studies without and with a recorded inclusion component, respectively.
The second command fits a GLLVM with three latent variables. For each year
we give the probability (as a percentage) of emissions coding among articles
with and without the animal-source food code, respectively.

After the adjusted analyses, obtain correlations before accounting for
the predictor by running

    Rscript examples.R wash free
    Rscript examples.R food free

Each command saves a fit in results. Here, free means that we omitted
the predictor. We retained the penalties. In models.R, fit_once() fits
the GLLVM from one set of initial values. We use fit_map() to compare
solutions from several sets of initial values (starts). For example,
in R you can examine the WASH results as follows.

    u <- readRDS("results/wash-adjusted.rds")
    u$passed
    u$attempts[[1]]$g
    u$attempts[[1]]$warnings

The second value printed is the largest absolute gradient for the first
start. We stop if none of the starts pass the checks in the supplement.

Predicting co-occurrence (Table S1)

To compare ranks with cv_gllvm(), follow the rank chapter in R.
Start in the top folder of the unzipped tutorial, one level above
worked-examples. Install gllvmCV as described in the top-level README.txt.
The chapter starts with a short exercise and shows how to reuse the
original groups for WASH and food policy.

https://itchyshin.github.io/qsm-tutorials/assets/rank.html#refit-maps

The scripts below use the same groups as the rank chapter. Use them
if you also want to save individual fits or examine the additional
predictions described here. Run these commands in a terminal from
worked-examples.

    # A complete comparison fits 250 models per map. Allow hours.
    Rscript cross-validation.R wash 1
    Rscript cross-validation.R food 1

Each command divides the records into five groups and fits ranks zero
to four, leaving out one group at a time (25 fits per map). For all ten
divisions used in Table S1, replace 1 by 10. These fits can take a long
time. The scripts run serially and save each fit. A new run with the same
arguments overwrites the previous results. Keep a separate copy if needed.

In predictions.R, score_pairs() first compares the predicted and observed
percentages of records containing both items. We average the absolute
differences over pairs (MAE, in percentage points). Brier4 gives the
mean sum of squared errors for all four outcomes of a pair per record.
Brier11 uses only the event that both items are present. The column
conditional averages the two directions of prediction across pairs.
For focal we predict service quality among studies coded for knowledge
or emissions given year and the animal-source food code. The column
focal_n gives the corresponding number of records. The column focal11
gives the absolute error in co-occurrence for that pair. The score files
in results give one row per map, repetition (split), fold and rank.

Changing the penalties (Tables S2 and S3)

    Rscript sensitivity.R wash
    Rscript sensitivity.R food

Here we fitted each GLLVM to all the records in the map. Thus, the last
column gives the error for the records used to fit the GLLVM. In Table S1
we used records left out of the fit. The food-policy row with an infinite
loading SD omits the penalty altogether (Box 3). Differences between
probabilities are the first percentage minus the second.

Obtaining confidence intervals

First run examples.R for the map and predictor setting of interest.
For example, to see what happens in one bootstrap sample, run

    Rscript bootstrap.R wash adjusted 1

For the full calculations use the following commands. Each requires
thousands of optimisations. Check time and disk space on a short run
before attempting these. Save earlier results separately before rerunning.

    # A thousand refits can take many hours or days. Time one first.
    Rscript bootstrap.R wash adjusted 1000
    Rscript bootstrap.R wash free 1000
    Rscript bootstrap.R food adjusted 1000
    Rscript bootstrap.R food free 1000

We retain the predictor values and draw new latent scores and binary
responses. For each dataset we then refit the GLLVM and calculate the
quantities of interest. For instance, we subtract the two probabilities
in each bootstrap sample before calculating the limits for the difference.
The results folder contains the individual fits, estimates for each
replicate, an item key and, for 1,000 or more datasets, percentile intervals.
In the output, r_i_j is the latent-response correlation between items i
and j and h2_i is the communality of item i. For food policy the two
probabilities refer to 2018 and changes refer to 2015 to 2020.

Preparing the figures

After examples.R, run

    Rscript figure-data.R wash
    Rscript figure-data.R food

For the ordination, we used stats::varimax() on a factor of the fitted
covariance matrix. For food policy, we made the largest loading in
absolute value on each axis positive. We obtained the article scores by
finding the conditional mode for each article. For WASH we expressed
the fitted random effects in terms of the two rotated axes. The tables
in results contain the coordinates for the arrows (loadings), the points
(scores), the communalities and correlations. We also print the observed
counts for the two comparisons. The food-policy script writes the fitted
probabilities for 2015 to 2020 and prepares the files for SciPy below.

An arrow can point in a different direction when we refit a GLLVM, even
if the correlations have changed very little. Before calculating intervals
for loadings, we therefore align the axes for each bootstrap sample with
those of the original fit (orthogonal Procrustes rotation in rotation.R).
In the adjusted bootstrap output, LV_j_i gives the loading of item i
on axis j. We use all items for this calculation, including the WASH
themes omitted from the main figure.

Checks on numerical integration (optional)

For WASH we used a development version of gllvmTMB. The later check used
version 0.9.3. A different build may lack the necessary controls. Run
these commands after fitting the adjusted WASH GLLVM.

    Rscript wash-quadrature.R 0
    Rscript wash-quadrature.R 9
    Rscript wash-quadrature.R 15

Zero selects the Laplace approximation. The other two numbers specify
the number of adaptive Gauss--Hermite quadrature (AGHQ) nodes in each
dimension. Read the warnings as well as the numerical checks. In our
application, for example, we received a warning about a large loading.
The probabilities in these files are percentages. After the 1,000
adjusted bootstrap samples, the following command compares the two
approximations on a random sample of 64 datasets. We average errors
only for paired estimates that passed the checks.

    Rscript wash-quadrature.R pilot

For food policy we used a separate implementation in Python 3 with
NumPy and SciPy. The file fit.py calculates the objective and gradient.
We used fixed.py to fix three loadings at zero for identification.
Run figure-data.R food before changing to the food-quadrature folder.
In that folder, run

    python3 fixed.py 0.75 0
    python3 fixed.py 0.75 1
    python3 fixed.py 0.75 2
    python3 health.py
    python3 outputs.py

The final argument to fixed.py identifies the starting values. Compare
the objectives and gradients printed for all three starts. In the paper,
the three starts agreed on the objective for the Laplace and 13-node
fits. The summary uses start 0. The health check examines the numerical
Hessians for these two fits and increases the number of nodes to 17.
In estimates.csv, k1 gives the Laplace result. Compare it with k13
and k17. These calculations can be slow, particularly the Hessians.

For the paired comparison, first run the 1,000 adjusted food-policy
bootstrap samples. From worked-examples, run

    Rscript export-pilot.R

Then in food-quadrature, after the observed-data checks above, run

    python3 paired.py
    Rscript summary.R

We compared one and nine nodes for the same 64 simulated datasets,
using five nodes to initialise the nine-node fit. The two starts were
the bootstrap fit and a perturbed version of the observed-data nine-node
fit. We screened on the gradient and compared the objectives. We did
not check the Hessians for this exploratory comparison. The script uses
one worker, so allow considerably more time than for a single fit.

What can change on refitting

These scripts give fresh fits. We retained the original fold seeds and
the successive sets of starts used in cross-validation (six, a further
12 if necessary and then six using BFGS). For the adjusted food-policy
point estimate we try 30 starts. The sensitivity analysis uses a separate
set of 12, adding 12 BFGS starts for loading SDs of 1.5, 2 and infinity.
For WASH with the inclusion indicator, we start at the package defaults
and then perturb the first finite solution (seeds 101, 202, 303, 404,
505 and 606). Without the indicator, the three starts use the
adjusted parameters and two small perturbations. Bootstrap refits for
WASH start at the fitted parameters and then vary them. We used the
original random seeds for generating the bootstrap samples. A change in
the fitted parameters, the orientation of the eigenvectors or the software
can change the draws, the selected solution and the intervals. We have
not included historical fit objects or the separate audits of extra
starts on selected samples. The code prepares numerical inputs to the
figures. For the plots and worked explanations see
https://itchyshin.github.io/qsm-tutorials/
