# Cross-validation for binary GLLVMs

Install the package from the tutorial repository in R. GPL-3 applies to the package code. The original datasets and tutorial retain their existing terms.

```r
install.packages("remotes")
remotes::install_github("itchyshin/qsm-tutorials", subdir="gllvmCV", upgrade="never")
```

If you downloaded the repository, run `remotes::install_local("gllvmCV", upgrade="never")` from its top directory. Install the modelling package you use separately.

Use a fitted model as a template. The function refits each rank on the training records, then averages predictions over the latent variables for new records. It keeps all items for a record together.

```r
library(gllvmCV)
# Replace fit with your fitted object. Start with one division.
result <- cv_gllvm(fit, ranks=0:1, folds=5, repeats=1, seed=71, ic=TRUE)
print(result)
subset(result$diagnostics, !passed | retry)
```

For a runnable example with fictional forest studies, see `?cv_gllvm`. From the source directory you can run tests/driver.R. To check a specific engine, run e.g. `Rscript --vanilla tests/engines.R glmmTMB`. Each engine needs its own installation. The engine tests are in the repository source directory.

## How do I compare AIC and BIC?

Use `result$information` after requesting `ic=TRUE`. Each candidate rank is fitted once more on all records. AIC and BIC use the full-data log likelihood. If the fitted model has k parameters and log likelihood L, AIC is −2L + 2k and BIC is −2L + k log(n). Compare lower values across eligible ranks for the same data, engine, link and fitting method.

Here n counts independent records. For example, the practice map has 240 studies with six binary items each. Using `bic_n="cells"` instead counts 1,440 responses, matching the default BIC in the three tested engine versions. This gives a larger penalty for adding parameters and can change the preferred rank. The output reports the convention and n.

For a penalised model, use MAE and Brier. The function leaves ordinary AIC and BIC blank across the comparison, including rank zero. Check `eligible` and `message` for failed full-data fits. A full-data fit can pass even if a fold fails, and vice versa.

## Which models can I use?

Use independent records, complete numeric 0/1 responses, and a probit or logit link. The tested models use Laplace estimation.

* glmmTMB uses long data with a factor for item and a formula like `y ~ 0 + item + item:programme + rr(0 + item | study, d=1)`. The numeric predictor is optional. Named normal penalties on fixed effects and a normal penalty on the reduced-rank term are supported.
* gllvmTMB uses `value ~ 0 + trait + trait:programme + latent(0 + trait | study, d=1, unique=FALSE)`. Use one numeric predictor and a factor for trait. Normal fixed-effect and global ridge loading penalties must be stored in the prior table.
* gllvm uses a response matrix and optional additive numeric predictors with `scale.X=FALSE` and `method="LA"`. Use unpenalised fits. The optional id vector specifies the record names in matrix row order.

For rank zero there are no loadings to penalise. Any supported fixed-effect penalty remains. The engines have different penalty definitions. Compare ranks within an engine using the same penalty settings.

## What does the output mean?

By default each pair gets equal weight. MAE compares predicted and observed percentages with both items present. A value of 1 means an average absolute error of one percentage point. The categorical Brier score sums squared errors over the four possibilities for each record, then averages over records and pairs. Lower values indicate better predictions. MAE weights folds equally. Brier weights them by record count.

Use `order=1:4` for separate summaries by set size, or `sets=list(c("survival","cover"))` for a specific pair. For a single item the two-category sum is twice the conventional binary Brier score. Larger sets can take much longer. Use the same set size when comparing scores.

Supply `fold_id=result$fold_id` to reuse divisions. Rows must be named by record ID. Each column contains fold numbers 1 to K. Use custom divisions for related records that must stay together. Check that predictors vary within each training sample. Prepare any data-dependent transformations within the training folds before using them. This prototype does not fit preprocessing steps.

Check diagnostics before comparing ranks. If any training fit fails, its rank has missing summary scores. Inspect the message for constant items, convergence or integration problems. Successful checks do not rule out a local optimum or extreme loadings. The function leaves the choice of rank to you.


## How do I repeat the worked examples?

From worked-examples run the two preparation scripts and source package-cv.R. Start with `check_map("food", divisions=1, ranks=0:1)`. For the complete comparison run `check_map("wash")` and `check_map("food")`. Each comparison uses the ten original divisions. The template rank supplies the model structure. The ranks argument specifies which ranks to fit.

The examples set `qsm_starts=TRUE` for glmmTMB. Each training fit tries six starting values and keeps the passing fit with the lowest objective. If all six fail, it tries twelve more and, if needed, six with BFGS. The diagnostics show how many starts were tried and which one was selected. The seed column refers to the fold fit. The starting values use fixed seeds indexed by rank and start, as in the original worked examples. Optional full-data information criteria use the standard fitting settings.
