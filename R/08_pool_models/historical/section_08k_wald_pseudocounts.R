# 08_pool_models/historical/section_08k_wald_pseudocounts.R
# Which early calls depend on the two added observations in the Wald fit?
# Historical comparison only. Neither calculation models pool overdispersion.
# Unit: an eligible P12 gene or summit, separately for 5mCG and 5hmCG.
# Inputs: the two count definitions in 08c, original P12 names in 06a.
# Outputs: historical/pseudocount_impact.tsv and pseudocount_switches.tsv.gz.
# Working directory: research/R
# Rscript 08_pool_models/historical/section_08k_wald_pseudocounts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
folder <- "08_pool_models/historical"
labels <- "06_reported_regions/historical"
alpha <- .05
read <- function(path) data.table::fread(path,data.table=FALSE)

# 1. In the first reconstruction the response was observed successes
# out of observed trials. The historical software added one success and
# one failure per pool. Hold the autosomal adjustment family fixed.
compare_p12 <- function(unit) {
    prefix <- paste0("P12_",unit)
    raw <- read(file.path(folder,paste0(prefix,"_wald.tsv.gz")))
    corrected <- read(file.path(folder,paste0(prefix,"_published_wald.tsv.gz")))
    original <- read(file.path(labels,paste0(prefix,".tsv.gz"))) %>%
        mutate(source_idx=row_number()-1L) %>%
        filter(autosome) %>% select(source_idx,chrom,start,end,Annotation,name)
    fields <- c("source_idx","mark","ok","beta","q_fixed","auto_q","delta")
    common <- inner_join(raw[fields],corrected[fields],by=c("source_idx","mark"),
        suffix=c("_raw","_added"),relationship="one-to-one") %>%
        left_join(original,by="source_idx",relationship="many-to-one")
    if(nrow(common)!=nrow(raw) || nrow(common)!=nrow(corrected) || anyNA(common$chrom))
        stop("Review ",unit," membership")
    stopifnot(all(common$delta_raw==common$delta_added),all(common$auto_q_raw==common$auto_q_added))
    common %>% mutate(unit=unit,
        raw_call=ok_raw & q_fixed_raw<alpha,
        added_call=ok_added & q_fixed_added<alpha,
        published=auto_q_added<alpha,
        switched=raw_call!=added_call,
        reversal=raw_call & added_call & sign(beta_raw)!=sign(beta_added))
}
genes <- compare_p12("genes")
print(table(raw=genes$raw_call,added=genes$added_call,mark=genes$mark))
print(head(filter(genes,switched) %>% select(name,chrom,start,end,mark,q_fixed_raw,q_fixed_added)))
peaks <- compare_p12("peaks")

# 2. Separate changes at the q cutoff from sign changes among calls
# that pass under both definitions. Descriptive means do not change.
all <- bind_rows(genes,peaks)
impact <- all %>% group_by(unit,mark) %>% summarise(
    tested=n(),raw=sum(raw_call),added=sum(added_call),released_autosomal=sum(published),
    lost=sum(raw_call & !added_call),gained=sum(!raw_call & added_call),
    reversed=sum(reversal),unestimable_raw=sum(!ok_raw),
    unestimable_added=sum(!ok_added),different_from_release=sum(added_call!=published),
    .groups="drop")
print(impact)
write_precise(impact,file.path(folder,"pseudocount_impact.tsv"))
write_precise(filter(all,switched | reversal),file.path(folder,"pseudocount_switches.tsv.gz"))
cat("Saved list sizes and changed row identities in",folder,"\n")
