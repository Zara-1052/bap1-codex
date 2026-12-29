# 24_consumers/section_24ad_etv1_anchors.R
# Does a global scale change alter the Bap1 response at ETV1-sensitive regions?
# Unit is an ED9c interval from 37k, then an independent assay library.
# Inputs are the 37k2 locus and signal tables and 24ac library totals.
# Outputs are tables/q1_ed9c.tsv, q1_membership.tsv.gz and q1_signals.rds.
# Working directory is research/R
# Rscript 24_consumers/section_24ad_etv1_anchors.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
source("37_nuclear/assay_design.R")
out <- "24_consumers/tables"
nuclear <- "37_nuclear/tables"
loci <- fread(file.path(nuclear,"etv_ac_loci.tsv.gz"))
signals <- as.data.table(readRDS(file.path(nuclear,"site_values.rds")))[panel=="etv_ac"]
## The historical site file printed 10 significant digits. Keep the
# unrounded RDS comparison under separate names as a sensitivity.
full_precision <- Sys.getenv("BAP1_NUCLEAR_FULL")=="yes"
suffix <- if (full_precision) "_full" else ""
if (!full_precision) signals <- printed_table(signals)
totals <- fread(file.path(out,"track_totals.tsv"))
design <- data.table(stage=c("adult","adult","P12","P12","adult","adult"),
                     mark=c("ac","ub","ac","ub","me3","atac"))

# 24ad.1  Restore the source interval before interpreting its direction ----
# Loss or gain refers to the reference ETV1 perturbation. The chromatin
# effect measured below is mutant minus control in the Bap1 experiment.
loci[,source_index:=.I-1L]
key <- c("source_index","chrom","start","end")
stopifnot(!anyDuplicated(loci,by=key),!anyDuplicated(signals,by=key))
joined <- loci[,.(source_index,chrom,start,end,direction,autosomal,clean_locus=clean)][signals,on=key]
unmatched <- loci[!signals,on=key]
stopifnot(!anyNA(joined$direction),all(joined$autosomal),all(joined$clean==joined$clean_locus))
print(joined[, .N,by=.(clean,direction)])
write_precise(unmatched,file.path(out,"q1_unmatched.tsv"))
write_precise(joined[,.(chrom,start,end,source_index,direction,clean)],file.path(out,"q1_membership.tsv.gz"))
selected <- joined[clean==TRUE]

# 24ad.2  Follow the H3K27ac loss regions first ----
# The common total is the geometric mean of all tracks in this panel.
# Every interval in a library receives the same multiplicative factor.
ids <- grep("^adult_ac_",names(selected),value=TRUE)
amount <- totals$autosomal_total[match(ids,totals$track)]
adjust <- exp(mean(log(amount)))/amount
control <- ids[grepl("_ctrl_",ids)]
mutant <- ids[grepl("_mut_",ids)]
example <- as.matrix(selected[direction=="loss",..ids])
plotted <- etv_effect(example,control,mutant,.25)
equal_total <- etv_effect(sweep(example,2L,adjust,"*"),control,mutant,.25)
cat("Negative H3K27ac sites on plotted and equal-total scales",
    sum(plotted$site<0),sum(equal_total$site<0),"of",nrow(example),"\n")
print(c(plotted=plotted$effect,equal_total=equal_total$effect))

# 24ad.3  Keep the site and library summaries separate for all six panels ----
summaries <- details <- list()
for (i in seq_len(nrow(design))) {
  age <- design$stage[i]
  assay <- design$mark[i]
  cols <- names(selected)[startsWith(names(selected),paste0(age,"_",assay,"_"))]
  c_id <- cols[grepl("_ctrl_",cols)]
  m_id <- cols[grepl("_mut_",cols)]
  mass <- setNames(totals$autosomal_total[match(cols,totals$track)],cols)
  stopifnot(all(mass>0),length(c_id)>0L,length(m_id)>0L)
  common <- exp(mean(log(mass)))
  offset <- mean(log2(mass[m_id]))-mean(log2(mass[c_id]))
  for (scale in c("lab","depth")) {
    factors <- if (scale=="lab") rep(1,length(cols)) else common/mass
    for (response in c("loss","gain")) {
      x <- selected[direction==response]
      raw <- as.matrix(x[,..cols])
      adjusted <- sweep(raw,2L,factors,"*")
      measured <- etv_effect(adjusted,c_id,m_id,.25)
      name <- paste(age,assay,scale,response,sep="_")
      details[[name]] <- list(indices=x$source_index,library=measured$level,
                              factor=setNames(factors,cols),site=measured$site)
      summaries[[name]] <- data.table(stage=age,mark=assay,scale=scale,direction=response,n=nrow(x),
                    n_negative=sum(measured$site<0),n_positive=sum(measured$site>0),
                    median_site_log2=median(measured$site),signal_effect_log2=measured$effect,
                    implied_offset=offset)
    }
  }
}
results <- rbindlist(summaries)
results[,loss_minus_gain:=signal_effect_log2[direction=="loss"]-signal_effect_log2[direction=="gain"],
        by=.(stage,mark,scale)]
print(results[,.(stage,mark,scale,direction,n_negative,signal_effect_log2,loss_minus_gain)])
saveRDS(details,file.path(out,paste0("q1_signals",suffix,".rds")))
write_precise(results,file.path(out,paste0("q1_ed9c",suffix,".tsv")))
cat("Saved ETV1 response and eligible intervals in",out,"\n")

