#' Compare ranks by cross-validation on whole records
#'
#' Fit each rank to the same training records. Predict responses for records
#' set aside, integrating over their latent scores. Each item set and fold
#' receives equal weight for mean absolute error (percentage points for joint
#' presence). The categorical Brier score weights records equally and sums
#' squared errors over all patterns. For one item it is twice binary MSE.
#'
#' @param model A fitted binary probit or logit Laplace model from glmmTMB,
#'   gllvmTMB or gllvm. See Details for supported structures.
#' @param ranks Distinct nonnegative candidate ranks.
#' @param folds Number of groups per division.
#' @param repeats Number of random divisions.
#' @param order Sizes of the item sets to score, from one to four.
#' @param sets Optional list of character vectors of item names instead of order.
#' @param fold_id Optional named integer vector or matrix with record IDs as
#'   row names. Columns are divisions with fold numbers from one to K.
#' @param seed Nonnegative integer random seed.
#' @param data Optional long data for the TMB engines. Use the original records.
#' @param id Record column name for long data or vector of row IDs for gllvm.
#' @param qsm_starts For glmmTMB only, use the worked examples' six
#'   starting values per training fit. Keep the lowest objective among
#'   passing fits. If none pass, try twelve more and then six with BFGS.
#'   This uses fixed starting seeds by rank, independent of the fold seed.
#' @param verbose Print progress for each training fit.
#' @param ic Also refit each unpenalised rank on all records for AIC and BIC.
#' @param bic_n Use independent records or binary cells as the BIC sample size.
#' @details Use complete data and independent records. For glmmTMB use
#'   \code{y ~ 0 + item + item:x + rr(0 + item | study, d=1)} with optional
#'   numeric predictor x and factor item. For gllvmTMB use
#'   \code{y ~ 0 + item + item:x + latent(0 + item | study, d=1, unique=FALSE)}.
#'   Use named normal fixed-effect priors and normal (glmmTMB) or global
#'   ridge (gllvmTMB) loading penalties. For gllvm use unpenalised LA with
#'   optional additive numeric predictors and scale.X set to FALSE.
#'   The fit is a template. Optimiser settings are controlled internally.
#'   For penalised comparisons, ordinary information criteria are withheld
#'   throughout, including rank zero. BIC uses log(n) times the number of
#'   fitted parameters as its penalty. The default n counts records.
#' @return A gllvm_cv list with summary, divisions, per-set scores,
#'   fold_id, diagnostics, model metadata and optional information.
#'   Failed folds leave the corresponding rank summary incomplete.
#' @examples
#' \dontrun{
#' d <- read.csv(system.file("extdata", "forest-rank.csv", package="gllvmCV"))
#' items <- names(d)[3:8]
#' long <- data.frame(y=c(as.matrix(d[items])), study=factor(rep(d$study,6)),
#'                    item=factor(rep(items,each=nrow(d))), x=rep(d$programme,6))
#' fit <- glmmTMB::glmmTMB(y ~ 0 + item + item:x + rr(0 + item | study,d=1),
#'                          family=binomial("probit"), data=long)
#' ans <- cv_gllvm(fit, ranks=0:1, folds=5, ic=TRUE)
#' ans$information
#' }
#' @export
# Complete, independent binary records. One fit per training fold and rank
# supplies all requested item sets. No rank is selected automatically.
cv_gllvm <- function(model, ranks=0:1, folds=5L, repeats=1L, order=2L,
                     sets=NULL, fold_id=NULL, seed=988L, data=NULL, id=NULL,
                     verbose=interactive(), ic=FALSE, bic_n=c("records","cells"),
                     qsm_starts=FALSE) {
  bic_n <- match.arg(bic_n)
  if (!is.logical(ic) || length(ic)!=1L || is.na(ic)) stop("ic must be TRUE or FALSE.")
  scalar <- function(x,min=1) is.numeric(x) && length(x)==1L &&
    is.finite(x) && x==floor(x) && x>=min && x<.Machine$integer.max
  if (!scalar(seed,0) || !scalar(repeats)) stop("Check seed and repeats.")
  old <- get0(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  on.exit({
    if (!is.null(old)) assign(".Random.seed",old,envir=.GlobalEnv)
    else if (exists(".Random.seed",.GlobalEnv,inherits=FALSE))
      rm(".Random.seed",envir=.GlobalEnv)
  })
  set.seed(seed)
  engine <- if (inherits(model,"gllvmTMB")) "gllvmTMB" else
    if (inherits(model,"glmmTMB")) "glmmTMB" else
    if (inherits(model,"gllvm")) "gllvm" else stop("Unsupported model class.")
  if (!is.logical(qsm_starts) || length(qsm_starts)!=1L || is.na(qsm_starts) ||
      (qsm_starts && engine!="glmmTMB")) stop("qsm_starts requires glmmTMB.")
  a <- switch(engine,glmmTMB=.glmm_spec(model,data,id,qsm_starts),
              gllvmTMB=.gt_spec(model,data,id),gllvm=.gg_spec(model,data,id))
  Y <- a$Y
  n <- nrow(Y)
  p <- ncol(Y)
  ids <- rownames(Y)
  nm <- colnames(Y)
  valid <- function(x) length(x)>0 && !anyNA(x) && all(nzchar(trimws(x))) && !anyDuplicated(x)
  if (!is.matrix(Y) || !is.numeric(Y) || !all(Y %in% 0:1) ||
      !valid(ids) || !valid(nm)) stop("Need complete 0/1 items with unique names and record IDs.")
  if (!length(ranks) || !is.numeric(ranks) || anyDuplicated(ranks) ||
      !all(vapply(ranks,scalar,logical(1),min=0)) || any(ranks>=p) ||
      any(p*ranks-ranks*(ranks-1)/2>choose(p,2)))
    stop("Invalid ranks or too many free loadings for the available item pairs.")
  if (is.null(sets)) {
    if (!length(order) || !is.numeric(order) || !all(order %in% seq_len(min(4,p))) ||
        anyDuplicated(order)) stop("Choose distinct item orders from 1 to min(4, number of items).")
    sets <- do.call(c,lapply(order,function(k)utils::combn(nm,k,simplify=FALSE)))
  } else if (!missing(order)) stop("Specify order or sets, not both.")
  # Validate the sets before fitting, using a single rank-zero row.
  .joint_probs(Y[1,,drop=FALSE]*0,matrix(0,p,0,dimnames=list(nm,NULL)),a$link,sets)
  orders <- sort(unique(lengths(sets)))
  if (is.null(fold_id)) {
    if (!scalar(folds,2) || folds>n) stop("folds must be an integer from 2 to the number of records.")
    groups <- matrix(NA_integer_,n,repeats,dimnames=list(ids,NULL))
    for (r in seq_len(repeats)) groups[,r] <- sample(rep_len(seq_len(folds),n))
  } else {
    groups <- if (is.matrix(fold_id)) fold_id else
      matrix(fold_id,ncol=1,dimnames=list(names(fold_id),NULL))
    if (!valid(rownames(groups)) || !setequal(rownames(groups),ids) ||
        !is.numeric(groups) || any(!is.finite(groups)) || !ncol(groups))
      stop("fold_id needs one named entry or matrix row per record ID.")
    groups <- groups[ids,,drop=FALSE]
    k <- length(unique(groups[,1]))
    if (k<2L || any(!apply(groups,2,function(x)setequal(x,seq_len(k)))) ||
        (!missing(folds) && !identical(as.numeric(folds),as.numeric(k))) ||
        (!missing(repeats) && repeats!=ncol(groups)))
      stop("Use consecutive fold IDs 1 to K in each division. Check folds and repeats.")
    folds <- k
    repeats <- ncol(groups)
  }
  if (verbose) message(engine, " ",a$link,", ",n," records, ",length(sets),
      " sets. ",folds*repeats*length(ranks)," training fits.")
  log <- scores <- divisions <- list()
  for (q in ranks) for (r in seq_len(repeats)) {
    run <- vector("list",folds)
    for (h in seq_len(folds)) {
      test <- which(groups[,r]==h)
      train <- which(groups[,r]!=h)
      key <- paste(q,r,h,sep="/")
      s <- as.integer((as.double(seed)+100003*(r-1)+h-1) %% .Machine$integer.max)
      set.seed(s)
      if (verbose) message("Rank / division / fold ",key)
      notes <- character()
      u <- NULL
      res <- tryCatch(withCallingHandlers({
        totals <- colSums(Y[train,,drop=FALSE])
        bad <- nm[totals==0 | totals==length(train)]
        if(length(bad)) stop("Constant training items: ",paste(bad,collapse=", "))
        u <- a$fit(train,test,q,s)
        if (!identical(dimnames(u$eta),list(ids[test],nm)) || ncol(u$L)!=q ||
            !is.finite(u$objective) || !is.finite(u$gradient))
          stop("Prediction labels, rank or diagnostics did not match.")
        pr <- .joint_probs(u$eta,u$L,a$link,sets)
        .score_fold(pr,Y[test,,drop=FALSE])
      },warning=function(w){
        notes <<- unique(c(notes,conditionMessage(w)))
        invokeRestart("muffleWarning")
      }),error=function(e)e)
      ok <- !inherits(res,"error")
      if (ok) {
        run[[h]] <- res
        scores[[key]] <- data.frame(rank=q,division=r,fold=h,res)
      } else notes <- c(notes,conditionMessage(res))
      log[[key]] <- data.frame(rank=q,division=r,fold=h,n_test=length(test),
        seed=s,passed=ok,retry=isTRUE(u$retry) || any(startsWith(notes, 'Retrying with ')),
        starts=if(length(u$starts))u$starts else NA_integer_,
        selected=if(length(u$selected))u$selected else NA_integer_,
        objective=if(length(u$objective))u$objective else NA_real_,
        gradient=if(length(u$gradient))u$gradient else NA_real_,
        message=paste(notes,collapse=" | "))
    }
    z <- if (all(lengths(run)>0)) .score_division(run) else
      data.frame(order=orders,sets=tabulate(match(lengths(sets),orders)),
                 folds=folds,mae_pp=NA_real_,brier=NA_real_)
    divisions[[length(divisions)+1L]] <- data.frame(rank=q,division=r,z)
  }
  diag <- do.call(rbind,log)
  div <- do.call(rbind,divisions)
  summary <- do.call(rbind,lapply(ranks,function(q)
    do.call(rbind,lapply(orders,function(k) {
      z <- div[div$rank==q & div$order==k,]
      data.frame(rank=q,order=k,sets=z$sets[1],passed=sum(diag$passed[diag$rank==q]),
         total=folds*repeats,mae_pp=mean(z$mae_pp),brier=mean(z$brier))
    }))))
  if (!all(diag$passed)) warning("Incomplete comparison. Inspect $diagnostics. Do not rank incomplete results.")
  info <- if (ic) .information(a,ranks,seed,bic_n)
  structure(list(summary=summary,information=info,divisions=div,diagnostics=diag,
    scores=do.call(rbind,scores),fold_id=groups,sets=sets,engine=engine,link=a$link,
    penalty=a$penalty,priors=a$priors,seed=seed),class="gllvm_cv")
}
#' @export
print.gllvm_cv <- function(x,...) {
  cat(x$engine, x$link, " | New records | MAE in percentage points | categorical Brier\n")
  print(x$summary,row.names=FALSE)
  if (!all(x$diagnostics$passed)) cat("Incomplete folds. Inspect $diagnostics.\n")
  if (!is.null(x$information)) {
    cat("Full-data information criteria\n")
    print(x$information,row.names=FALSE)
  }
  invisible(x)
}
#' @export
summary.gllvm_cv <- function(object,...) object$summary
