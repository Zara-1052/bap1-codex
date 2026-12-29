# Rscript verification/core/check_02de.R
# Reproduce all reported 41g and 42e/g measurements in the two relevant
# marks before judging either identity sensitivity. Verify each unbalanced
# estimate against individual Welch tests and all 35 explicit partitions.
source("verification/core/compare.R")
suppressPackageStartupMessages(library(dplyr))
data.table::setDTthreads(1L)
folder <- "02_chromatin_signals/identity"
original <- read_tsv("02_chromatin_signals/tables/chromatin_tracks.tsv")
exclude <- read_tsv(file.path(folder,"exclude.tsv"))
exchange <- read_tsv(file.path(folder,"exchange.tsv"))
suspect <- c("early_zac_mut_all_3","early_zub_mut_all_2")
i <- match(suspect,original$track)
swapped <- original
swapped$mark[i] <- swapped$mark[rev(i)]
ev <- list(exchange=compare_tables(exchange,swapped,"exchanged"),
           exclude=compare_tables(exclude,original[-i, ],"excluded"))
analysis <- read_tsv(file.path(folder,"development.tsv.gz"))
scores <- readRDS(file.path(folder,"scores.rds"))
fields <- c("panel","subset","first","second","window","n1","n0","method","mark","age")
values <- c("delta","se","df","lo","hi","p","n_ctrl","n_mut","wt","mut","min_pair","max_pair","n_perm","p_perm")
keep <- c(fields,values)
tested <- filter(analysis,version=="recorded")
study <- list()
for (panel in c("frank","zic")) {
  base <- file.path("41_development/tables",panel)
  main <- read_tsv(paste0(base,"_contrasts.tsv.gz")) %>% rename(age=stage)
  different <- read_tsv(paste0(base,"_interactions.tsv.gz")) %>% mutate(age=paste0("adult_minus_",younger_stage))
  study[[panel]] <- bind_rows(main,different) %>% mutate(first="late",second="early",n1=n_late,n0=n_early)
}
study$lineage <- read_tsv("42_lineage/tables/chromatin_effects.tsv.gz") %>%
   rename(first=numerator,second=denominator) %>% mutate(panel="lineage",window="near")
study$distance <- read_tsv("42_lineage/tables/distance_check_effects.tsv.gz") %>%
   rename(subset=mask) %>% mutate(panel="distance",method="ratio",window="near")
reference <- bind_rows(study) %>% filter(mark %in% c("zac","zub"))
stopifnot(!anyDuplicated(tested[fields]),!anyDuplicated(reference[fields]))
ev$recorded <- compare_tables(tested[keep],reference[keep],"recorded",fields,
     setdiff(values,c("n_ctrl","n_mut","n_perm","p_perm")),1e-11)
other <- list()
for (label in c("exchange","exclude")) {
  design <- if (label=="exchange") exchange else exclude
  for (name in names(scores)) for (mark in c("zac","zub")) {
    rows <- design[design$stage=="early" & design$role=="primary" & design$mark==mark, ]
    sample <- scores[[name]]
    mat <- sample$values[rows$track, ,drop=FALSE]
    mut <- rows$condition=="mut"
    obs <- colMeans(mat[mut, ])-colMeans(mat[!mut, ])
    t_stats <- t(apply(mat,2,function(y) {
      fit <- t.test(y[mut],y[!mut])
      c(delta=unname(diff(rev(fit$estimate))),df=unname(fit$parameter),se=fit$stderr,
        lo=fit$conf.int[1],hi=fit$conf.int[2],p=fit$p.value)
    }))
    null <- combn(seq_len(nrow(mat)),sum(mut),FUN=function(index)
       colMeans(mat[index, ,drop=FALSE])-colMeans(mat[-index, ,drop=FALSE]))
    other[[paste(label,name,mark)]] <- data.frame(version=label,sample$key,mark,age="early",
             t_stats,n_perm=ncol(null),p_perm=rowMeans(abs(null)>=abs(obs)-1e-10),row.names=NULL)
  }
}
alt <- bind_rows(other)
candidate <- filter(analysis,version!="recorded",age=="early")
ev$alternate <- compare_tables(candidate[names(alt)],alt,"independent_tests",c("version",fields),
                               c("delta","df","se","lo","hi","p"),1e-11)
save_comparison(do.call(rbind,ev),"verification/core/02de.tsv")
