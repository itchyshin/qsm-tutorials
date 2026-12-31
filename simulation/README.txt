Choosing the number of latent variables

We know how many latent variables we used to simulate a map. We can therefore
ask how often we would have chosen this number had we seen only the map.
We simulated 100 maps with one latent variable, 100 with two and 100 with
three. Each map contained 2,000 records and 20 binary items.

Start here

From this directory, run

    Rscript --vanilla summary.R

This takes a few seconds and requires only base R. It compares the five
candidate ranks (0 to 4) using the saved results, checks the choices against
the published tables and reports the two fits for which none of the starts
passed our numerical checks. All 300 maps are included in the files. We
compared the four criteria on the same 298 maps with complete results.

For example, in final-choices.csv, map 1001 has one latent variable (truth).
AIC and cross-validated mean absolute error (MAE) both favoured four latent
variables, whereas BIC and the Brier score favoured one. The difference in
MAE between the two best ranks (margin) was only 0.019 percentage points.
Such small differences are worth bearing in mind when interpreting a choice
of rank.

What we compared

We divided the records of a map into five groups (folds). We left out one
group at a time and fitted each candidate GLLVM to the remaining records.
For each of the 190 pairs of items we predicted the percentage of records
in the group left out that would contain both items. We averaged the absolute
differences between predicted and observed percentages over pairs and folds
to obtain the MAE. The Brier score uses all four possibilities for each
record (both items, either one alone or neither). We summed the four squared
errors and averaged over records, pairs and folds. We used one division
per simulated map and the same folds for all ranks. AIC and BIC use the
approximate log likelihood from the fit to the full map.

Reading the files

manifest.csv gives the map identifier (id), generating rank (truth),
replicate number, data seed (seed) and seed for forming the folds (fold).
In R, run source("design.R") and then x = make(1001) to obtain the binary
responses (x$Y), loadings (x$L), fold assignments (x$fold) and probabilities
of presence (x$target). No original study data are needed.

fits.csv contains 30 rows per map. Each fitted rank (r) has one row for
the full map (h = 0) and five for cross-validation (h identifies the fold
left out). The columns first and pass count acceptable starts among the
first six and among all attempts, respectively. For each fit we retained
the acceptable start giving the lowest negative log likelihood (nll).
The largest communality (maxh2) can approach one even when the numerical
checks pass. maxlen is the largest length of an item's loading vector.
spread is the range of acceptable objective values, df the number of
parameters and matrixrank the numerical rank of the fitted shared covariance.

pair_mae and prevalence_mae give average absolute errors in percentage
points for pairs and individual items, respectively. maxprev gives the
largest item error. For h = 0 we compare predictions with observations in
the full map. popprev and popjoint use known generating probabilities.
brier is available for held-out folds. saturated gives the lower bound
on the negative log likelihood from the observed frequencies of response
patterns. slack is nll minus this bound. A positive pair_excess would
indicate a violation of the stronger bound based on pairs (bounds.R).

starts.csv records all 54,780 attempts. k identifies the fit within a map
(1 + r + 5h) and s identifies the start. We used nlminb for starts 1 to 6.
If none passed, we used BFGS for starts 7 to 12. ok records the decision.
We required finite estimates and objective, no warnings, convergence
(code = 0), a positive definite Hessian (pd) and a maximum absolute
gradient (g) no greater than 0.001. The start seed was
8000000 + 1000 times id + 20 times r + s, shared across folds.

scores.csv gives each criterion by map and candidate rank. cv_complete
counts usable folds. NA indicates an unavailable value. final-failures.csv
identifies the two missing fits. In final-choices.csv, agree3 records
agreement among AIC, BIC and MAE. agree4 also includes the Brier score.

final-diagnostics.csv gives full-map results. delta is fitted rank minus
generating rank. extreme indicates at least one communality above 0.99.
errR and errH are mean absolute errors for latent-response correlations
and communalities, respectively.

final-recovery.csv gives correct choices (k) among complete maps (n),
their proportion (p), its Monte Carlo standard error (mcse) and a 95%
Wilson interval (lo, hi). truth = 0 pools the three generating ranks.
all_rate retains incomplete maps in the denominator. low and high count
underestimates and overestimates of rank. The final three columns summarise
extreme fits (count) and the two mean errors at the selected rank.
final-paired.csv compares recovery for two criteria on the same maps.
difference is the first proportion minus the second. agree counts identical
choices, including cases in which both criteria chose an incorrect rank.

Refitting a map (optional)

    Rscript --vanilla refit.R 1001

This is computationally demanding. Each call runs one map in sequence,
writes a new refit-1001 folder and leaves the supplied results untouched.
Use the identifiers in manifest.csv for other maps. The refit script
calls score.R, bounds.R and brier.R. For complete maps, independent.R
checks joint probabilities by a second integration method. We used R 4.6.1,
glmmTMB 1.1.15.2 and TMB 1.9.25 on Linux. Other versions and platforms
may differ, particularly for fits close to the gradient threshold.

An earlier exploration

The pilot folder contains a separate comparison of 12 smaller maps with
12 items, some occurring with probability 0.05. We include the unpenalised
fits (pen = 0) reported in the supplement. From the pilot directory, run

    Rscript --vanilla refit.R 1

Use identifiers 1 to 12. The data seed is 629000 + id. We assigned folds
using the same random number stream. Each start uses 12345 + 100 times
rank + start number. In diagnostics.csv, fold = 0 compares predictions
with the generating probabilities. The other rows use held-out records.
candidate.csv includes the averages across folds (cvmae, cvbrier).
choices.csv gives selected ranks, and starts.csv includes the initial
and additional attempts. In three maps the rank-four approximation gave
a log likelihood larger than the maximum possible for the observed
response patterns. summary.R checks this directly from the simulated
records. We therefore report this exploration separately.
