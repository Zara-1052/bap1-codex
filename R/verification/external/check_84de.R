# Rscript verification/external/check_84de.R
# Compare thresholds, support and each label exactly. For signals and
# nomination log2 values allow 1e-12 absolute across reduction orders.
# Check all reparsed multipliers exactly against the historical reader.
source("84_spatial_recount/scale_choices.R")
source("verification/core/compare.R")
source("shared/decimal_input.R")
data.table::setDTthreads(1L)
root <- "verification/external/iterations/84"
old <- "../reviews/synthesis_recount/results"
capture <- function(label,stage="current")
  read_parquet(file.path(root,"fits",stage,paste0(label,".parquet")))
tests <- list()
support <- read_tsv(file.path(audit_tables,"support.tsv.gz"))
reported <- read.delim(file.path(old,"support.tsv.gz"))
for (field in c("main","no_overlap","prom","island")) reported[[field]] <- as.logical(reported[[field]])
tests$text <- compare_tables(support,reported,"reported support")
map <- subset(read_panel_map(),panel=="element")
limits <- readRDS(file.path(audit_tables,"limits.rds"))
common <- c("chrom","start","end","center","n_atac","active25","prom","island")
tests$map <- compare_tables(support[common],map[common],"81d geometry")
stopifnot(identical(limits$clean,map$clean),all(support$main==panel_masks()$main[map$row+1L]))
numbers <- read_tsv(file.path(audit_tables,"scale_screens.tsv"))
keys <- c("split","rule","method")
tests$screens <- compare_tables(numbers,file.path(old,"scale_screens.tsv"),"reported classifications",keys)
for (stage in c("current","refit","four","early_pair","pairs")) {
  tests[[paste0(stage,"_support")]] <- compare_tables(support,capture("support",stage),paste(stage,"positions"))
  tests[[stage]] <- compare_tables(numbers,capture("scale_screens",stage),paste(stage,"screens"),keys)
}
scales <- read_tsv(file.path(audit_tables,"scale_libraries.tsv"))
adult <- subset(tsv_decimal("../reviews/opus_audit/offset_marks/results/p99_own.tsv"),
                set_id %in% c("adult_ac","adult_ub") & layer=="plotted")
cols <- c("track","condition","batch","T_read")
tests$totals <- compare_tables(scales[cols],adult[cols],"T_read","track")
signals <- readRDS(file.path(audit_tables,"signal.rds"))
tests$signals <- compare_tables(signals,capture("signals"),"signals",NULL,names(signals),1e-12)
labels <- readRDS(file.path(audit_tables,"classified.rds"))
tests$labels <- compare_tables(labels,capture("classifications"),"classifications",c(keys,"row"))
scores <- readRDS(file.path(audit_tables,"screen_scores.rds"))
splits <- read.delim(file.path(discord_tables,"splits.tsv"))
s <- splits[match(scores$split,splits$split), ]
scores$dates <- paste(s$ub_sel,s$ac_sel,sep="|")
scores$split <- NULL
tests$scores <- compare_tables(scores,read_parquet(file.path(root,"scale/scores.parquet")),"screen inputs",
                               c("dates","row","method"),c("u","a"),1e-12)
stopifnot(nrow(labels)==951624,ncol(signals)==160,nrow(signals)==19105)
save_comparison(do.call(rbind,tests),"verification/external/84de.tsv")
