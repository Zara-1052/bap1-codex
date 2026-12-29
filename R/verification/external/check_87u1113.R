# Rscript verification/external/check_87u1113.R
source("verification/external/limit_compare.R")
tests <- list()
tiles <- readRDS(file.path(limit_tables,"tile_weights.rds"))
original <- read_npz(file.path(capture,"tiles.npz"))
stopifnot(setequal(names(tiles),names(original)))
for (k in names(tiles)) {
  tab <- tiles[[k]][-1]
  tab$tile <- tab$tile-1L
  ref <- setNames(as.data.frame(original[[k]]),names(tab))
  tests[[k]] <- compare_tables(tab,ref,k,numeric_fields=c("high","low","common"),atol=2e-14)
}
regions <- c("target","age","mark","tile_bp","offset")
tests$geography <- check_profile("geography",regions)
tests$lib <- check_profile("geography_libraries",c(regions,"sample"))
tests$held <- check_profile("held_controls",c("target","model","c","h","age","mark","zone"))
samples <- limits_table("held_samples")
stopifnot(all(samples$arm==1-samples$c))
z <- limits_table("age_reference")
tests$reference <- check_profile("age_reference",c("target","model","p7","p60","age"),
                       x=z[setdiff(names(z),"held_Frank_full")])
counts <- limits_table("exchange_libraries")
ref <- limits_table("exchange_reference")
prev <- limits_table("specificity_balance")
idx <- subset(prev,target=="Zhao" & subset=="all" & feature %in% ref$feature,select=c(feature,high,low))
tests$normal <- compare_tables(ref,idx,"normal summaries","feature",c("high","low"),2e-12)
ac <- subset(counts,mark=="ac")
sets <- limits_table("assignments")
stopifnot(nrow(sets)==72,!anyDuplicated(sets$controls),sum(sets$original)==1L,sum(sets$as_extreme)==2L)
for (i in seq_len(nrow(sets))) {
  ctrl <- ac$sample %in% strsplit(sets$controls[i],"|",fixed=TRUE)[[1]]
  stopifnot(all(table(ac$date[ctrl])==table(ac$date[!ctrl])))
}
tests$ordinary <- compare_tables(limits_table("adult_contrasts"),data.frame(mark=c("ac","ub"),
   high_log=c(-.2518948200112252,.3401196708460773),low_log=c(-.526614178522979,.36375668173878306),
   ratio=c(.27471935851175433,-.02363701089270598)),"printed genotype contrasts","mark",
   c("high_log","low_log","ratio"),2e-12)
bound <- limits_table("adult_check")
terms <- subset(limits_table("history_intervals"),target=="Zhao" & age=="adult" &
                 model=="all_measured" & parameter=="gap_upper",select=c(delta,se,df,lo,hi))
tests$controls <- compare_tables(bound[names(terms)],terms,"LP and regression limits",
          numeric_fields=c("delta","se","lo","hi"),atol=2e-12)
stopifnot(abs(bound$max_control-.26012289703)<5e-12,abs(bound$min_mutant-.37243564243911714)<2e-12)
cat("Compared all",sum(vapply(tiles,nrow,1L)),"tiled weights,",nrow(samples),"held samples,",
    nrow(sets),"label assignments.\n")
save_comparison(do.call(rbind,tests),"verification/external/87u1113.tsv")
