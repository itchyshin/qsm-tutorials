# Tools for the two worked examples. Input data are supplied separately.
make_long <- function(Y, x, ids = seq_len(nrow(Y))) {
  stopifnot(is.matrix(Y), nrow(Y)==length(x), nrow(Y)==length(ids),
            !anyNA(ids), all(nzchar(trimws(ids))), !anyDuplicated(as.character(ids)),
            !is.null(colnames(Y)), !anyNA(colnames(Y)),
            all(nzchar(trimws(colnames(Y)))), !anyDuplicated(colnames(Y)),
            !anyNA(Y), all(Y %in% 0:1), !anyNA(x))
  n <- nrow(Y); p <- ncol(Y)
  # Preserve input order even when i100 would sort before i11.
  codes <- sprintf('i%02d', seq_len(p))
  data.frame(value=as.vector(Y), item=factor(rep(codes, each=n), levels=codes),
             record=factor(rep(seq_len(n),times=p)), x=rep(x,times=p),
             record_id=rep(as.character(ids),times=p),
             item_name=rep(colnames(Y),each=n))
}

# Show the original labels beside the model's record and item codes.
show_record <- function(long, record = long$record[1L]) {
  rows <- long[long$record == record,
               c("record", "record_id", "item", "item_name", "value", "x")]
  rownames(rows) <- NULL
  rows
}

# Read older saved fits without changing their data or formulas.
check_saved_records <- function(fit, long, predictor = TRUE) {
  frame <- fit$frame
  stopifnot(
    identical(as.numeric(frame$value), as.numeric(long$value)),
    identical(as.character(frame[["trait"]]), as.character(long$item)),
    identical(as.character(frame[["unit"]]), as.character(long$record))
  )
  if (predictor) stopifnot(identical(as.numeric(frame$x), as.numeric(long$x)))
  invisible(fit)
}

record_covariance <- function(fit) {
  groups <- glmmTMB::VarCorr(fit)$cond
  stopifnot(length(groups) == 1L, names(groups) %in% c("record", "unit"))
  as.matrix(groups[[1L]])
}

# Put the item names and denominators directly on the displayed result.
label_pair_probabilities <- function(probabilities, first_item, second_item) {
  columns <- c("first_item_across_records", "second_item_across_records", "both_items",
               "second_item_when_first_present", "second_item_when_first_absent")
  labels <- c(first_item, second_item, "Both items",
              paste(second_item, "among records with", first_item),
              paste(second_item, "among records without", first_item))
  data.frame(Question = labels, Percent = round(100 * probabilities[columns], 1),
             row.names = NULL)
}

name_food_emissions_probabilities <- function(probabilities) {
  food_names <- c(
    first_item_across_records = "food_across_articles",
    second_item_across_records = "emissions_across_articles",
    both_items = "food_and_emissions",
    second_item_when_first_present = "emissions_among_food_articles",
    second_item_when_first_absent = "emissions_among_articles_without_food"
  )
  stopifnot(all(names(probabilities) %in% names(food_names)))
  setNames(probabilities, unname(food_names[names(probabilities)]))
}

name_wash_knowledge_service_probabilities <- function(probabilities) {
  wash_names <- c(
    first_item_across_records = "wash_knowledge_across_studies",
    second_item_across_records = "service_quality_across_studies",
    both_items = "wash_knowledge_and_service_quality",
    second_item_when_first_present = "service_quality_among_studies_with_wash_knowledge",
    second_item_when_first_absent = "service_quality_among_studies_without_wash_knowledge"
  )
  stopifnot(all(names(probabilities) %in% names(wash_names)))
  setNames(probabilities, unname(wash_names[names(probabilities)]))
}

make_priors <- function(d, fixed_sd = NULL, loading_sd = .75, predictor=TRUE) {
  X <- model.matrix(if(predictor) ~ 0 + item + item:x else ~0 + item, data=d)
  if (is.null(fixed_sd)) return(data.frame(prior=sprintf('normal(0,%s)',loading_sd),class='ranef',coef='record'))
  data.frame(prior=c(rep(sprintf('normal(0,%s)',fixed_sd),ncol(X)),sprintf('normal(0,%s)',loading_sd)),
             class=c(rep('fixef',ncol(X)),'ranef'),coef=c(colnames(X),'record'))
}

fit_glmmtmb <- function(d, q, fixed_sd=NULL, loading_sd=.75, seeds=c(101L,202L,303L,404L,505L,606L), predictor=TRUE) {
  stopifnot(requireNamespace('glmmTMB',quietly=TRUE))
  priors <- make_priors(d,fixed_sd,loading_sd,predictor); results <- vector('list',length(seeds)); anchor <- NULL
  formula <- if(predictor) value~0+item+item:x+rr(0+item|record,d=q) else value~0+item+rr(0+item|record,d=q)
  template <- glmmTMB::glmmTMB(formula,data=d,family=binomial('probit'),priors=priors,doFit=FALSE)$parameters
  for (j in seq_along(seeds)) {
    set.seed(seeds[j]); warns <- character(); start <- NULL
    if (j > 1L) {
      b <- if(is.null(anchor)) template$beta else anchor$fit$par[names(anchor$fit$par)=='beta']
      th <- if(is.null(anchor)) template$theta else anchor$fit$par[names(anchor$fit$par)=='theta']
      start <- list(beta=unname(b+rnorm(length(b),0,.15)),theta=unname(th+rnorm(length(th),0,.15)))
    }
    fit <- tryCatch(withCallingHandlers(glmmTMB::glmmTMB(formula,
      data=d, family=binomial('probit'),priors=priors,start=start,
      control=glmmTMB::glmmTMBControl(optCtrl=list(iter.max=3000L,eval.max=6000L,rel.tol=1e-11))),
      warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
    if (inherits(fit,'error')) { results[[j]]<-list(seed=seeds[j],qualified=FALSE,error=conditionMessage(fit),warnings=warns); next }
    gradient <- tryCatch(max(abs(fit$obj$gr(fit$fit$par))),error=function(e)NA_real_)
    severe <- any(grepl('false convergence|non-positive-definite|NaN|NA/NaN|failed|Hessian|convergence problem',warns,ignore.case=TRUE))
    qualified <- fit$fit$convergence==0L && isTRUE(fit$sdr$pdHess) && is.finite(gradient) && gradient<=.001 && !severe
    if (is.null(anchor) && all(is.finite(fit$fit$par))) anchor <- fit
    results[[j]]<-list(seed=seeds[j],qualified=qualified,objective=fit$fit$objective,gradient=gradient,pd=isTRUE(fit$sdr$pdHess),warnings=warns,fit=fit)
  }
  valid<-which(vapply(results,function(z)isTRUE(z$qualified),logical(1)))
  if(!length(valid)) return(list(selected=NULL,attempts=results))
  best<-valid[which.min(vapply(results[valid],function(z)z$objective,numeric(1)))]
  list(selected=results[[best]]$fit,attempts=results)
}

latent_cor_glmmtmb <- function(fit) {
  S<-record_covariance(fit)
  R<-S/outer(sqrt(diag(S)+1),sqrt(diag(S)+1));diag(R)<-1;R
}

# Joint and conditional coding probabilities at a specified predictor value.
# For probit responses, integrating over the normal latent variables yields a
# bivariate normal distribution for a selected pair of latent responses.
pair_probabilities <- function(fit, s, t, x=0, predictor=TRUE) {
  S<-record_covariance(fit);beta<-glmmTMB::fixef(fit)$cond
  n <- nrow(S); expected <- rownames(S)
  expected_beta<-if(predictor)c(expected,paste0(expected,':x')) else expected
  stopifnot(s!=t,s>=1,t>=1,s<=n,t<=n,length(beta)==length(expected_beta),
            identical(names(beta),expected_beta))
  eta<-if(predictor)unname(beta[seq_len(n)]+x*beta[n+seq_len(n)]) else unname(beta); v<-sqrt(diag(S)+1)
  rho<-S[s,t]/(v[s]*v[t]);stopifnot(abs(rho)<1)
  a<-eta[s]/v[s];b<-eta[t]/v[t]
  joint<-integrate(function(z) dnorm(z)*pnorm((b+rho*z)/sqrt(1-rho^2)),lower=-a,upper=Inf,rel.tol=1e-10)$value
  ps<-pnorm(a);pt<-pnorm(b)
  if(!is.finite(ps) || ps<=0 || ps>=1) stop('Conditioning probability is zero or numerically one; conditional probabilities are unavailable.')
  setNames(
    unname(c(ps, pt, joint, joint / ps, (pt - joint) / (1 - ps))),
    c("first_item_across_records", "second_item_across_records", "both_items",
      "second_item_when_first_present", "second_item_when_first_absent")
  )
}

read_food <- function(path) {
  a<-readRDS(path);stopifnot(all(c('Y','X','year') %in% names(a)),nrow(a$Y)==227L,ncol(a$Y)==11L,
                            all(abs(a$X$year_dec-(a$year-2018)/10)<1e-10))
  if(!is.null(rownames(a$Y))) stopifnot(!anyDuplicated(rownames(a$Y)))
  if(!is.null(rownames(a$Y)) && !is.null(names(a$year))) stopifnot(identical(rownames(a$Y),names(a$year)))
  ids <- if (is.null(rownames(a$Y))) seq_len(nrow(a$Y)) else rownames(a$Y)
  list(Y=a$Y,x=a$X$year_dec,ids=ids,name=colnames(a$Y))
}

read_wash <- function(outcomes_path,inclusion_path) {
  a<-read.csv(outcomes_path,check.names=FALSE,stringsAsFactors=FALSE)
  b<-read.csv(inclusion_path,check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(a$record_id),!anyDuplicated(b$record_id),setequal(a$record_id,b$record_id))
  b<-b[match(a$record_id,b$record_id),,drop=FALSE];stopifnot(identical(a$record_id,b$record_id),all(b$gesi %in% 0:1))
  Y<-as.matrix(a[,setdiff(names(a),c('record_id','source_publication_ids')),drop=FALSE]);stopifnot(!anyNA(Y),all(Y %in% 0:1))
  Y<-Y[,colSums(Y)>=10,drop=FALSE];stopifnot(nrow(Y)==463L,ncol(Y)==21L)
  list(Y=Y,x=b$gesi,ids=a$record_id,name=colnames(Y))
}

fit_gllvm_comparison <- function(a,q,link='probit') {
  stopifnot(requireNamespace('gllvm',quietly=TRUE));warnings<-character()
  fit<-withCallingHandlers(gllvm::gllvm(y=a$Y,X=data.frame(x=a$x),family=binomial(link),
    formula=~x,num.lv=q,num.lv.c=0L,scale.X=FALSE,method='LA',link=link,seed=101,sd.errors=FALSE),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  gradient<-tryCatch(max(abs(fit$TMBfn$gr(fit$TMBfn$par))),error=function(e)NA_real_)
  severe<-any(grepl('large gradients|false convergence|non-positive-definite|NaN|failed|Hessian',warnings,ignore.case=TRUE))
  qualified<-isTRUE(fit$convergence)&&is.finite(gradient)&&gradient<=.05&&!severe
  list(fit=fit,warnings=warnings,gradient=gradient,qualified=qualified)
}

pair_probabilities_gllvm <- function(fit,s,t,x,nodes=c(45L,81L,161L), tolerance=1e-6) {
  stopifnot(fit$num.lv.c==0L,fit$num.RR==0L,fit$num.lv %in% c(1L,2L),
            length(unique(fit$link))==1L,unique(fit$link) %in% c('probit','logit'),s!=t,ncol(fit$params$Xcoef)==1L)
  L<-sweep(fit$params$theta,2,fit$params$sigma.lv,'*')
  eta<-unname(fit$params$beta0+fit$params$Xcoef[,1]*x)
  if(unique(fit$link)=='probit') {
    S<-tcrossprod(L[c(s,t),,drop=FALSE]);v<-sqrt(diag(S)+1);rho<-S[1,2]/(v[1]*v[2])
    a<-eta[s]/v[1];b<-eta[t]/v[2];ps<-pnorm(a);pt<-pnorm(b)
    if(!is.finite(ps) || ps<=0 || ps>=1) stop('Conditioning probability is zero or numerically one; conditional probabilities are unavailable.')
    joint<-integrate(function(z)dnorm(z)*pnorm((b+rho*z)/sqrt(1-rho^2)),lower=-a,upper=Inf,rel.tol=1e-10)$value
    answer <- setNames(
      c(ps, pt, joint, joint / ps, (pt - joint) / (1 - ps)),
      c("first_item_across_records", "second_item_across_records", "both_items",
        "second_item_when_first_present", "second_item_when_first_absent")
    )
    attr(answer,'integration')<-'bivariate normal integral';return(answer)
  }
  inv<-plogis
  calc<-function(n) {
    J<-matrix(0,n,n);ii<-seq_len(n-1L);J[cbind(ii,ii+1L)]<-sqrt(ii);J[cbind(ii+1L,ii)]<-sqrt(ii)
    e<-eigen(J,symmetric=TRUE);g<-e$values;w<-e$vectors[1,]^2
    Z<-if(fit$num.lv==1L) matrix(g,ncol=1) else as.matrix(expand.grid(g,g))
    weights<-if(fit$num.lv==1L) w else as.vector(outer(w,w))
    P<-inv(sweep(Z%*%t(L[c(s,t),,drop=FALSE]),2,eta[c(s,t)],'+'))
    ps<-sum(weights*P[,1]);pt<-sum(weights*P[,2]);joint<-sum(weights*P[,1]*P[,2])
    if(!is.finite(ps) || ps<=0 || ps>=1) stop('Conditioning probability is zero or numerically one; conditional probabilities are unavailable.')
    setNames(
      c(ps, pt, joint, joint / ps, (pt - joint) / (1 - ps)),
      c("first_item_across_records", "second_item_across_records", "both_items",
        "second_item_when_first_present", "second_item_when_first_absent")
    )
  }
  stopifnot(length(nodes)>=2L,all(nodes>=2L),all(diff(nodes)>0),is.finite(tolerance),tolerance>0)
  previous<-calc(nodes[1]);change<-Inf
  for(n in nodes[-1]) {current<-calc(n);change<-max(abs(current-previous));if(change<tolerance) break;previous<-current}
  attr(current,'quadrature_nodes')<-n;attr(current,'max_refinement_change')<-change
  if(change>=tolerance) warning('Probability integration did not meet the requested refinement tolerance; increase the node sequence before interpreting it.')
  current
}

check_gllvmtmb_settings <- function(fit, loading_sd, fixed_sd = NULL, coefficients = NULL) {
  if(!isFALSE(fit$aghq$used) || !identical(fit$control$integration,'laplace') || !isFALSE(fit$control$laplace_auto_refit))
    stop('Could not verify that the fitted model used the requested Laplace approximation.')
  if(!isTRUE(all.equal(fit$control$loading_ridge,loading_sd))) stop('Fitted loading penalty differs from the requested value.')
  if(!is.null(fixed_sd)) {
    p<-fit$fixed_effect_priors$specification
    if(is.null(p) || !identical(as.character(p$coefficient),coefficients) || any(p$mean!=0) || any(p$sd!=fixed_sd))
      stop('Could not verify the requested fixed-effect penalties.')
  }
  invisible(fit)
}

fit_gllvmtmb_comparison <- function(d,q,fixed_sd=NULL,loading_sd=.75,predictor=TRUE,n_init=1L) {
  stopifnot(requireNamespace('gllvmTMB',quietly=TRUE))
  X<-model.matrix(if(predictor) ~0+item+item:x else ~0+item,d)
  control_args<-list(integration='laplace',aghq=FALSE,laplace_auto_refit=FALSE,loading_ridge=loading_sd,n_init=n_init,se=TRUE)
  if(!is.null(fixed_sd)) control_args$fixed_effect_priors<-data.frame(coefficient=colnames(X),mean=0,sd=fixed_sd)
  formula<-if(predictor) value~0+item+item:x+latent(0+item|record,d=q,unique=FALSE) else value~0+item+latent(0+item|record,d=q,unique=FALSE)
  fit<-gllvmTMB::gllvmTMB(formula,
    data=d,trait = "item", unit = "record",family=binomial('probit'),
    control=do.call(gllvmTMB::gllvmTMBcontrol,control_args))
  check_gllvmtmb_settings(fit, loading_sd, fixed_sd, colnames(X))
  fit
}

# The matched comparison uses item-specific intercepts and slopes, a probit
# link and standard-normal latent scores, as in the two examples.
pair_probabilities_gllvmtmb <- function(fit, s, t, x=0, predictor=TRUE) {
  L <- fit$report$Lambda_B; S <- tcrossprod(L); n <- nrow(S)
  beta <- unname(fit$opt$par[names(fit$opt$par)=='b_fix'])
  stopifnot(length(beta)==if(predictor) 2*n else n, s!=t, s>=1, t>=1, s<=n, t<=n)
  eta <- if(predictor) beta[seq_len(n)] + x*beta[n+seq_len(n)] else beta
  v <- sqrt(diag(S)+1); rho <- S[s,t]/(v[s]*v[t]); stopifnot(abs(rho)<1)
  a <- eta[s]/v[s]; b <- eta[t]/v[t]
  joint <- integrate(function(z) dnorm(z)*pnorm((b+rho*z)/sqrt(1-rho^2)),
                     lower=-a,upper=Inf,rel.tol=1e-10)$value
  ps <- pnorm(a); pt <- pnorm(b)
  if(!is.finite(ps) || ps<=0 || ps>=1) stop('Conditioning probability is numerically zero or one.')
  c(second_item_when_first_present = unname(joint / ps),
    second_item_when_first_absent = unname((pt - joint) / (1 - ps)))
}

fit_checks <- function(model) {
  data.frame(
    code = model$fit$convergence,
    positive_hessian = isTRUE(model$sdr$pdHess),
    max_gradient = max(abs(model$obj$gr(model$fit$par)))
  )
}

# Stop the lesson if the numerical checks fail, before using the estimates.
require_usable_fit <- function(model) {
  checks <- fit_checks(model)
  if (!isTRUE(checks$code == 0 && checks$positive_hessian &&
              is.finite(checks$max_gradient) && checks$max_gradient <= 0.001)) {
    stop("The fit did not pass the numerical checks. Read any warnings and see 'Is the fit ready?' in the Methods reference.", call. = FALSE)
  }
  invisible(checks)
}

# A paired conditional probability comparison for two predictor values.
qsm_pair_contrast <- function(fit, s, t, x_values) {
  stopifnot(length(x_values) == 2L, all(is.finite(x_values)))
  vapply(x_values, function(x) {
    pair_probabilities(fit, s, t, x = x)[["second_item_when_first_present"]]
  }, numeric(1))
}

qsm_known_refit_failure <- function(outcome) {
  outcome == "Refit failed numerical checks" |
    startsWith(outcome, "Model convergence problem; singular convergence (7).")
}

# Simulate under one fitted model, retaining every attempted dataset.
# "qualified" means the refit passed the numerical screen. Inspect estimates too.
qsm_pair_refits <- function(fit, long, s, t, x_values, B, seed = 20261204,
                            retry_control = NULL) {
  stopifnot(length(B) == 1L, is.finite(B), B >= 1L, B == as.integer(B))
  set.seed(seed)
  results <- data.frame(
    difference_pp = rep(NA_real_, B), outcome = rep("qualified", B),
    retried = rep(FALSE, B)
  )

  read_refit <- function(make_fit) {
    tryCatch({
      refit <- make_fit()
      checks <- fit_checks(refit)
      if (checks$code != 0 || !checks$positive_hessian ||
          !is.finite(checks$max_gradient) || checks$max_gradient > 0.001) {
        stop("Refit failed numerical checks")
      }
      100 * diff(qsm_pair_contrast(refit, s, t, x_values))
    }, error = conditionMessage, warning = conditionMessage)
  }

  draws <- stats::simulate(fit, nsim = B)
  for (i in seq_len(B)) {
    draw <- draws[[i]]
    stopifnot(is.matrix(draw), ncol(draw) == 2L,
              nrow(draw) == nrow(long), all(rowSums(draw) == 1))
    data_i <- long
    data_i$value <- draw[, 1]
    refit_result <- read_refit(function() update(fit, data = data_i))
    if (!is.null(retry_control) && is.character(refit_result) &&
        qsm_known_refit_failure(refit_result)) {
      results$retried[i] <- TRUE
      refit_result <- read_refit(function() update(fit, data = data_i, control = retry_control))
    }
    if (is.numeric(refit_result) && is.finite(refit_result)) {
      results$difference_pp[i] <- refit_result
    } else {
      results$outcome[i] <- as.character(refit_result)
    }
  }
  results
}

# Reproduce summaries of archived runs only. The screen does not validate a refit
# or an interval. The current teaching path uses a single illustrative refit.
qsm_pair_interval <- function(refits) {
  qualified <- is.finite(refits$difference_pp)
  known_outcome <- refits$outcome == "qualified" | qsm_known_refit_failure(refits$outcome)
  if (nrow(refits) < 100L) {
    stop("This archived summary requires at least 100 attempted refits.")
  }
  if (mean(qualified) < 0.9 || !all(known_outcome)) {
    stop("Inspect failed refits before reporting an interval.")
  }
  unname(stats::quantile(refits$difference_pp[qualified], c(0.025, 0.975)))
}
