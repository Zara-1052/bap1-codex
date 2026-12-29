# Rscript verification/contacts/check_94q46a.R
# Require exact stored precision and ranks. For the unrounded ESC file
# use 1e-11 absolute error after converting its log shifts back to fold.
source("verification/contacts/compare.R")
read_first <- function(name) fread(file.path("94_claims/tables/first",paste0(name,".tsv")))
prior <- "../investigations/ub_composition"
checks <- list()
measured <- fread(file.path(prior,"other_assays/results/class_overlay_pair_effects.tsv"))[
   assay == "H3K27me3_adult", .(pair,down=me3_only__down, up=me3_only__up,
     none=me3_only__none, invariant=me3_only__invariant)]
current <- read_first("me3_within_domains")[version == "previous"]
for (field in names(measured)[-1]) set(current,j=field,value=signif(current[[field]],5))
checks$within <- check_columns(current,measured,"within H3K27me3-only domains","pair")
control <- fread("../reviews/opus_audit/code_delegates_2/results/ring1b_raw_enrichment.tsv")
control[, `:=`(pair = as.integer(sub("^.*([0-9])$","\\1",sample)),
              group=ifelse(grepl("ctrl",sample),"ctrl","mut"))]
control <- dcast(control, date + pair ~ group, value.var = c("e_hox","e_quiet"))
ring <- read_first("Hox_enrichment_by_pair")
for (field in names(control)[-(1:2)]) set(ring,j=field,value=round(ring[[field]],4))
checks$ring <- check_columns(ring,control,"RING1B Hox and quiet ratios",c("date","pair"))
esc <- fread(file.path(prior,"esc_control/results/pair_effects.tsv"))[
    mark == "ub" & mode == "all" & mask == "esc" &
    group %in% c("me3_only","active","quiet","bivalent","ub_other","flank","readable"),
    .(pair,group,share=log2_share,calibrated=log2_rx,fold=exp(log(2)*log2_rx))]
checks$esc <- check_columns(read_first("ESC_ub_estimates"),esc,"calibrated ESC pairs",
                 c("group","pair"),tolerance=1e-11)
rows <- rbindlist(list(named=esc[group %in% c("me3_only","active","quiet")],extended=esc[group!="readable"]),
                  idcol="classes")
rows[, rank:=rank(calibrated,ties.method="min"),by=.(classes,pair)]
checks$ranks <- check_columns(read_first("ESC_ub_ranks"),rows,"competing definitions",
   c("classes","pair","group"),"rank")
write_comparisons(checks,"94q46a.tsv")
