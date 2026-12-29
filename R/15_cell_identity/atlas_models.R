# 15_cell_identity/atlas_models.R
# Shared biological model for a single score measured on the Bap1 libraries.
# See 15e for the Eomes versus UBC comparison.
adult_sample_strata <- function(m) {
  with(m,paste(sex,age_days,birth_date,collection_date,sep = "/"))
}
score_model <- function(y,metadata,adjust = TRUE) {
  m <- metadata
  m$mutant <- as.integer(m$condition == "mut")
  m$day <- factor(m$age_days)
  m$sex <- factor(m$sex)
  m$stratum <- factor(m$stratum)
  X <- if (!adjust) model.matrix(~mutant,m) else if (all(m$stage == "p12")) {
    model.matrix(~sex + day + mutant,m)
  } else {
    model.matrix(~stratum + mutant,m)
  }
  stopifnot(all(is.finite(y)),qr(X)$rank == ncol(X))
  # Re-estimate using the fixed design after each animal omission.
  estimate <- function(X,y) {
    d <- nrow(X) - ncol(X)
    inv <- solve(crossprod(X))
    beta <- inv %*% crossprod(X,y)
    se <- sqrt(sum((y-X %*% beta)^2) / d * inv[ncol(X),ncol(X)])
    list(delta = unname(beta[ncol(X),1]),se = unname(se),df = d)
  }
  whole <- estimate(X,y)
  omissions <- vapply(seq_along(y),function(i) estimate(X[-i, ,drop = FALSE],y[-i])$delta,numeric(1))
  half <- qt(.975,whole$df)*whole$se
  data.frame(delta = whole$delta,se = whole$se,df = whole$df,
             lo = whole$delta-half,hi = whole$delta+half,
             p = 2*pt(-abs(whole$delta/whole$se),whole$df),
             min_omit = min(omissions),max_omit = max(omissions))
}
