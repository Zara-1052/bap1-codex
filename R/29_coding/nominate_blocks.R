# 29_coding/nominate_blocks.R
# Separate measurements nominate a high and low position, supply
# control covariates and test the ordering in the unused pairs.
source("29_coding/block_balance.R")

nominate_blocks <- function(data,area,driver,index) {
  d <- data$blocks
  control <- NULL
  if (driver=="me1") {
    half <- names(halves)[index]
    split <- selected <- half
    baseline <- "none"
    checked <- opposite[[half]]
    assigned <- d[[paste0("me1_effect_",half)]]
    test <- d[[paste0("me1_effect_",checked)]]
  } else {
    plan <- k36_roles()[[index]]
    samples <- unlist(plan,use.names=FALSE)
    stopifnot(setequal(samples,1:6),length(samples)==6L)
    k36 <- data$logs$k36
    initial <- k36[,1:6]
    change <- k36[,7:12]-initial
    assigned <- rowMeans(change[,plan$selected])
    control <- rowMeans(initial[,plan$control])
    test <- rowMeans(change[,plan$checked])
    split <- as.character(index-1L)
    selected <- paste(plan$selected,collapse=",")
    baseline <- paste(plan$control,collapse=",")
    checked <- paste(plan$checked,collapse=",")
  }
  pair <- block_pair(d,area,assigned)
  header <- data.table(split,selected,control=baseline,checked,
                       tie_high=pair$tie_high,tie_low=pair$tie_low)
  list(header=header,assigned=assigned,control=control,validation=test,pair=pair)
}

# The initial specifications compare adjustment for position,
# measured control levels and the two other active marks. Stand-alone
# raw and sequence controls were added for H3K36me2. Further archived
# code branches add H2AK119ub or developmental H3K27me1.
orientation_rules <- function(driver,mode,stage) {
  alt <- if (driver=="k36") "me1" else "k36"
  rules <- list(baseline=character(),ac="ac",both=c("ac",alt))
  rules[[alt]] <- alt
  rules <- rules[c("baseline","ac",alt,"both")]
  if (stage %in% c("ub","all")) rules <- c(rules,list(ub="ub",activity=c("ac","ub"),
                                                        combined=c("ac",alt,"ub")))
  if (stage %in% c("normal","all")) rules$development <- "normal"
  if (stage=="all") rules$complete <- c("ac",alt,"ub","normal")
  if (mode=="unique") rules <- rules[intersect(names(rules),c("baseline","both","combined"))]
  if (driver=="me1") rules$baseline <- NULL
  table <- CJ(baseline=names(halves),match=names(rules),sorted=FALSE)
  if (driver=="k36") table <- rbind(data.table(baseline="none",match=c("raw","sequence")),table)
  list(grid=table,terms=rules)
}

# The high-minus-low coefficient of a selected feature is measured
# in native units. The maximum residual SMD checks the standardized
# feature used to estimate overlap weights. Both are retained.
fit_nomination <- function(data,policy,area,driver,index,stage) {
  d <- data$blocks
  choice <- nominate_blocks(data,area,driver,index)
  h <- choice$pair$h
  l <- choice$pair$l
  fields <- intersect(c("me1_effect","early_effect","adult_effect","k36_effect",
               "ac_effect","ub_effect","normal_effect","midpoint","hidden"),names(d))
  measured <- cbind(assigned=choice$assigned,validation=choice$validation,as.matrix(d[,..fields]))
  differences <- measured[h,,drop=FALSE]-measured[l,,drop=FALSE]
  rules <- orientation_rules(driver,policy,stage)
  results <- failed <- pairs <- case_weights <- list()
  for (i in seq_len(nrow(rules$grid))) {
    rule <- rules$grid$match[i]
    half <- rules$grid$baseline[i]
    tag <- cbind(data.table(mode=policy,area=area,driver=driver,match=rule,baseline=half),choice$header)
    terms <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last")
    if (half!="none") terms <- c(terms,paste0(c("early_ctrl_","adult_ctrl_"),half))
    for (marker in rules$terms[[rule]])
      terms <- c(terms,paste0(marker,c("_ctrl","_effect")))
    x <- features(d,terms,choice$control)
    fit <- tryCatch(orientation_fit(d,choice$pair,x,uniform=rule=="raw"),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      failed[[length(failed)+1L]] <- cbind(tag,reason=conditionMessage(fit))
      next
    }
    w <- fit$weight
    signed <- as.numeric(crossprod(w,differences))
    stopifnot(signed[1]>0)
    avg <- as.data.table(as.list(setNames(signed,colnames(differences))))
    record <- data.table(n=length(h),n_nearer=sum(h<l),mass_nearer=sum(w[h<l]),ess=fit$ess,
         max_weight=max(w),smd=fit$maximum,
         mean_separation=sum(w*abs(d$ordinal[h]-d$ordinal[l]))*block_width,
         held_greater=sum(differences[,"validation"]>0),held_equal=sum(differences[,"validation"]==0),
         held_rate=sum(w[differences[,"validation"]>0]),adult_lower=sum(differences[,"adult_effect"]<0),
         adult_lower_rate=sum(w[differences[,"adult_effect"]<0]))
    results[[length(results)+1L]] <- cbind(tag,record,avg)
    key <- paste(rule,half)
    case_weights[[key]] <- list(h=h,l=l,weight=w)
    if (policy=="map30" && driver=="k36" && area=="internal" && rule %in% c("sequence","complete")) {
      ids <- data.table(id=d$id[h],high=d$block[h],low=d$block[l],weight=w,
        selected_gap=differences[,"assigned"],held_gap=differences[,"validation"])
      pairs[[key]] <- cbind(ids,tag)
    }
  }
  list(records=rbindlist(results),failed=rbindlist(failed),pairs=rbindlist(pairs),
       weights=case_weights,choice=choice$header)
}
