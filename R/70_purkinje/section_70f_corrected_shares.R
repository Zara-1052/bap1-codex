# 70_purkinje/section_70f_corrected_shares.R
# Which conclusions survive removing the coverage threshold and matching positions?
# Unit: a matched gene with positive summed M + H on each contributing track.
# Inputs: 70b per-strand grid and full-precision gene sums, 70c lab values.
# Outputs: 70_purkinje/tables/{common_body.tsv.gz,share_changes.tsv.gz,
# share_sensitivity.tsv,corrected_states.tsv,share_comparisons.rds}
# Working directory: research/R
# Rscript 70_purkinje/section_70f_corrected_shares.R

suppressPackageStartupMessages(library(dplyr))
source("70_purkinje/strand_profiles.R")
source("70_purkinje/share_comparison.R")
source("shared/precision.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
body <- read.delim(file.path(tables,"body_signals.tsv.gz"))
lab <- readRDS(file.path(tables,"lab_shares.rds"))
original <- read.delim(file.path(root,"historical/tet_ko_gene_signal.tsv"))
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. For Lypla1, dividing WT and TKO H by the respective M + H
# sums already cancels gene length. A cutoff per gene base reintroduces
# dependence on the number of recorded cytosines. Remove that cutoff
# first. A zero total leaves the composition undefined.
per_track <- body %>% transmute(gene,chr,start,end,n_wt,n_ko,
  ratio_wt=if_else(re_mc_wt+re_hmc_wt>0,re_hmc_wt/(re_mc_wt+re_hmc_wt),NA_real_),
  ratio_ko=if_else(re_mc_ko+re_hmc_ko>0,re_hmc_ko/(re_mc_ko+re_hmc_ko),NA_real_),
  delta_ratio_tet=ratio_ko-ratio_wt)
print(filter(per_track,gene=="Lypla1"))

# 2. Separately align the adult Purkinje measurements to one another.
# The first restriction uses exactly the same measured cytosine strands.
# A stricter comparison counts a dyad only if both strands are shared.
# No Bap1 effect enters either coverage decision.
measure_chromosome <- function(chr) {
  grid <- pc_grid(chr)
  gene <- body[body$chr==chr, ]
  n <- length(grid$pos)
  pos <- as.vector(rbind(grid$pos,grid$pos+1L))
  score <- function(age,mark) as.vector(t(grid$raw[,,age,mark]))
  x <- cbind(wt_m=score("wt","m"),wt_h=score("wt","h"),ko_m=score("tk","m"),ko_h=score("tk","h"))
  observed <- complete.cases(x)
  both <- rep(colSums(matrix(observed,2L))==2L,each=2L)
  stopifnot(length(pos)==2L*n,all(!both | observed),min(x[observed, ])> -1e-12)
  # Numerical negative inputs near zero were clamped for the matched
  # Purkinje comparisons. The historical branch preserves the raw values.
  x[x<0 & !is.na(x)] <- 0
  measure <- function(keep,rule) {
    totals <- region_totals(pos[keep],x[keep, ,drop=FALSE],gene$start-1L,gene$end)
    s <- totals$sums
    wt <- s[,"wt_h"]+s[,"wt_m"]
    ko <- s[,"ko_h"]+s[,"ko_m"]
    data.frame(gene=gene$gene,chr,start=gene$start,end=gene$end,rule,n=totals$n,s,
        ratio_wt=ifelse(wt>0,s[,"wt_h"]/wt,NA_real_),
        ratio_ko=ifelse(ko>0,s[,"ko_h"]/ko,NA_real_))
  }
  cat(chr,sum(observed),"shared strand positions,",sum(both)/2,"complete dyads\n")
  bind_rows(measure(observed,"shared_strands"),measure(both,"both_strands"))
}
parts <- parallel::mclapply(auto,measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
shared <- bind_rows(parts) %>% mutate(delta_ratio_tet=ratio_ko-ratio_wt)
write_precise(shared,file.path(tables,"common_body.tsv.gz"))

# 3. Repeat each numerical comparison on every eligible gene and
# on the subset where the two lab marks and the Purkinje gene agree
# in position. The legacy second denominator of 0.01 on WT share
# stays fixed in this sensitivity to isolate the first cutoff.
metadata <- inner_join(select(lab,gene,chr,start,end,same_locus),
          select(per_track,gene,chr,start,end),by="gene",suffix=c("_lab","_pc"),
          relationship="one-to-one") %>%
  mutate(same_interval=chr_lab==chr_pc & start_lab+1L==start_pc & end_lab==end_pc,
         all_agree=same_interval & same_locus)
lab_input <- read.delim(file.path(root,"historical/demethylation_ratio_all_genes.tsv"))
methods <- list(floor_all=original,unfloored_all=per_track,
    floor_auto=filter(original,chr %in% auto),unfloored_auto=filter(per_track,chr %in% auto),
    shared_strands=filter(shared,rule=="shared_strands"),both_strands=filter(shared,rule=="both_strands"))
estimates <- records <- state_tests <- list()
for (name in names(methods)) {
  tet <- methods[[name]]
  for (coordinates in c("by_name","same_interval")) {
    include <- if (coordinates=="by_name") rep(TRUE,nrow(metadata)) else metadata$all_agree
    bap1 <- lab_input[lab_input$gene %in% metadata$gene[include], ]
    d <- join_shares(bap1,tet)
    stopifnot(!anyDuplicated(d$gene),all(is.finite(d$delta_ratio_tet)))
    fit <- compare_shares(d)
    tag <- paste(name,coordinates)
    estimates[[tag]] <- list(genes=d,fit=fit)
    records[[tag]] <- data.frame(spec=name,coordinates,as.list(fit$summary),
          positive_ko=dplyr::n_distinct(d$gene[d$delta_ratio_tet>0]),relative_minus_one=fit$counts[["minus_one"]])
    state_tests[[tag]] <- data.frame(spec=name,coordinates,fit$states)
  }
}
summary <- bind_rows(records)
print(summary %>% filter(coordinates=="by_name") %>% select(spec,genes,tet_median,relative_minus_one,
                                      rho,relative_rho,ratio_of_medians))
write_precise(summary,file.path(tables,"share_sensitivity.tsv"))
write_precise(bind_rows(state_tests),file.path(tables,"corrected_states.tsv"))
saveRDS(estimates,file.path(tables,"share_comparisons.rds"))

# 4. Account for changes, including genes that become unevaluable.
# Keep the sign and unit of every reported estimate with its identifier.
changes <- metadata
for (method in names(methods)) {
  values <- estimates[[paste(method,"by_name")]]$genes
  j <- match(changes$gene,values$gene)
  changes[[paste0(method,"_delta")]] <- values$delta_ratio_tet[j]
  changes[[paste0(method,"_relative")]] <- values$relative_delta_tet[j]
}
print(with(changes,table(before=floor_all_relative== -1,after=unfloored_all_relative== -1,useNA="always")))
write_precise(changes,file.path(tables,"share_changes.tsv.gz"))
cat(nrow(changes),"matched or excluded records in",tables,"\n")
