# 29_position/section_29ps03_pair_weights.R
# Can each comparison library assign equal average signal to the two selected blocks?
# Unit    a within-gene block pair in one disjoint selection, balance and validation split
# Inputs  29c15–17 signals and assignments, 29c28 direct balances, 29k02 sample roles
# Outputs 29_position/tables/ pair_shares positions and support, failed fits and individual balance diagnostics
# From research/R in mariner_env run
# Rscript 29_position/section_29ps03_pair_weights.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_matching.R")
out <- position_root
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29ps03.1  Inspect the first pair selection and its balancing terms ----
# The selected pair changes when different H3K36me2 animals
# nominate the extremes. First match position, sequence and the
# H3K36me2 level in two other controls. Then match acetylation
# in every measured library, including its high-side share.
data <- position_data("initial")
selection <- nominate_blocks(data,"internal","k36",1L)
subset <- compact_pair(data,selection)
plans <- pair_settings("initial")
print(selection$header)
print(plans$grid)
plan <- plans$grid[rule=="ac"]
x <- matching_columns(subset,plan,plans$terms$ac)
example <- match_pairs(subset,x)
print(example$support)
print(example$diagnostics[endsWith(variable,"_share")])
print(subset$d[c(subset$pair$h[1L],subset$pair$l[1L]),.(id,name,ordinal,block,bp)])

# 29ps03.2  Keep all 36 assignments separate while fitting ----
# In the second group of comparisons two controls at each
# H3K27me3 age enter the design. In 04 the complementary
# halves then supply the outcomes.
one_rotation <- function(i,data,plans) {
  choice <- nominate_blocks(data,"internal","k36",i)
  compact <- compact_pair(data,choice)
  h <- choice$pair$h
  l <- choice$pair$l
  d <- data$blocks
  pair <- data.table(gene=d$id[h],split=i-1L,high=d$block[h],low=d$block[l],
                     validated=choice$validation[h]-choice$validation[l])
  stopifnot(all(d$internal[h] & d$internal[l]),all(d$id[h]==d$id[l]),!anyDuplicated(pair$gene))
  diagnostics <- support <- failed <- list()
  for (j in seq_len(nrow(plans$grid))) {
    plan <- plans$grid[j]
    design <- matching_columns(compact,plan,plans$terms[[plan$rule]])
    fit <- tryCatch(match_pairs(compact,design),BalanceFailure=function(e)e)
    label <- cbind(plan,choice$header)
    if (inherits(fit,"BalanceFailure")) {
      failed[[j]] <- cbind(label,reason=conditionMessage(fit))
      next
    }
    w <- fit$mass
    pair[,(plan$setting):=w]
    support[[j]] <- cbind(label,fit$support,n_covariates=ncol(design),
              assigned_gap=sum(w*(choice$assigned[h]-choice$assigned[l])),
              validation_gap=sum(w*pair$validated),share_gap=fit$share_gap)
    diagnostics[[j]] <- cbind(setting=plan$setting,split=i-1L,fit$diagnostics)
  }
  list(pair=pair,support=rbindlist(support),failed=rbindlist(failed),
       diagnostics=rbindlist(diagnostics))
}

# 29ps03.3  Restrict estimation to designs supported in all rotations ----
# Check sequence-only mass after putting weights back on
# blocks. The raw library designs must recover the earlier
# 29c28 comparison before fractions were added.
for (stage in pair_stages) {
  data <- position_data(stage)
  d <- data$blocks
  plans <- pair_settings(stage)
  combined <- parallel::mclapply(1:36,one_rotation,data=data,plans=plans,mc.cores=workers)
  if (any(vapply(combined,inherits,TRUE,"try-error"))) stop("Inspect ",stage," rotations")
  support <- rbindlist(lapply(combined,"[[","support"))
  failed <- rbindlist(lapply(combined,"[[","failed"),fill=TRUE)
  if (!nrow(failed)) failed <- data.table(setting=character(),split=integer(),reason=character())
  stopifnot(nrow(support)+nrow(failed)==36L*nrow(plans$grid))
  pairs <- rbindlist(lapply(combined,"[[","pair"),fill=TRUE)
  valid <- support[,.N,by=setting][N==36L,setting]
  pairs <- pairs[,c("gene","split","high","low","validated",valid),with=FALSE]
  stopifnot(nrow(pairs)==36L*1451L,identical(pairs$gene,rep(pairs[split==0L,gene],36L)))
  by_split <- pairs[,lapply(.SD,sum),by=split,.SDcols=valid]
  stopifnot(max(abs(as.matrix(by_split[,..valid])-1))<1e-9)
  folder <- if (stage=="all") file.path(study_tables,"extension") else study_tables
  before <- fread(file.path(folder,paste0("within_adjusted_",stage,"_pairs.tsv.gz")),dec=".")[balance=="library"]
  for (i in which(plans$grid$baseline!="none" & !plans$grid$share_adjustment)) {
    plan <- plans$grid[i]
    if (!plan$setting %in% valid) next
    q <- before[baseline==plan$baseline][pairs,on=c("split","id"="gene")]
    stopifnot(nrow(q)==nrow(pairs),identical(q$id,pairs$gene),all(q$high==pairs$high & q$low==pairs$low),
              max(abs(q$weight-pairs[[plan$setting]]))<1e-8)
  }
  reference <- block_assignments(d,orientation_weights("initial"))
  for (j in 1:2) {
    where <- pairs[[c("high","low")[j]]]
    total <- rowsum(pairs$sequence_none_raw/36,match(where,d$block))
    mass <- numeric(nrow(d))
    mass[as.integer(rownames(total))] <- total[,1L]
    stopifnot(max(abs(mass-reference[,j]))<1e-8)
  }
  print(support[,.(fits=.N,smallest_ess=min(ess),checked=mean(validation_gap),
          largest_share_gap=max(share_gap)),by=setting])
  prefix <- file.path(out,paste0("pair_shares_",stage,"_"))
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(failed,paste0(prefix,"failed.tsv"))
  write_precise(pairs,paste0(prefix,"positions.tsv.gz"))
  saveRDS(pairs,paste0(prefix,"positions.rds"))
  write_precise(rbindlist(lapply(combined,"[[","diagnostics")),paste0(prefix,"balance.tsv.gz"))
}
cat("Saved split assignments and individual share balance in",out,"\n")
