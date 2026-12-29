# From research/R after both allele replays   Rscript verification/rna/check_67k.R
source("verification/rna/snp_checks.R")
root <- "67_snp_blocks"
raw <- "verification/rna/iterations/67_ase_final"
subset_root <- "verification/rna/iterations/67_candidate_alleles_final"
summary <- file.path(root,"alleles_from_summary")
upper <- file.path(root,"alleles_from_candidates")
controls <- "verification/rna/iterations/67_ase_controls"
checks <- list()

# Recount the whole DNA region directly with the original BAM loop.
# The Python screen sees none of the R positions or allele totals.
dna <- read67("ase_possible_sites.tsv")
independent <- read67("candidates.tsv",raw)
checks$dna <- compare_sheet(dna[names(independent)],independent,"all DNA positions",atol=0,rtol=0)
observations <- read67("ase_rna_observations.tsv")
checks$rna <- compare_sheet(observations,read67("rna.tsv",raw),"candidate RNA support",
                             key=c("pos0","ref","alt","lib"),atol=0,rtol=0)
screen <- read67("ase_screen_depth.tsv")
source <- grep("^DNA ",readLines("logs/rna/replay_67_ase.3.log"),value=TRUE)
bases <- as.numeric(sub(".*'bases_tested': ([0-9]+),.*","\\1",source))
stopifnot(length(bases)==9L,sum(bases)==sum(screen$bases),sum(screen$positions)==25e6)

# The archive supplies site depth and pooled DNA fraction. Before
# consulting RNA, 67k9 predicted unique choices for some loci and
# several alternatives for others. Record how much information each
# additional constraint supplies. Never use the RNA numerator to select.
choices <- subset(read67("ase_dna_subsets.tsv"),compatible)
predictions <- read67("ase_predictions.tsv")
integer <- subset(read67("integer_solutions.tsv",summary),gene!="all")
pred <- merge(predictions,integer,by=c("start_mb","gene"))
consistent <- merge(choices,integer,by=c("start_mb","gene"))
conditional <- subset(consistent,rna_reads==reads)
stopifnot(nrow(conditional)==nrow(pred),!anyDuplicated(conditional[c("start_mb","gene")]))
pred$role <- ifelse(pred$compatible==1L,"DNA only","DNA and RNA depth")
pred <- merge(pred,conditional[c("start_mb","gene","sites","rna_reads","rna_alt")],by=c("start_mb","gene"))
print(table(pred$role))
checks$pred <- compare_sheet(data.frame(gene=pred$gene,reads=pred$rna_reads,alt=pred$rna_alt),
  pred[c("gene","reads","alt")],"conditional assignment",atol=0,rtol=0)
write_precise(pred,"verification/rna/67k_predictions.tsv")
limits <- read67("ase_limits.tsv")
both <- merge(subset(limits,!repaired),subset(limits,repaired),by=c("start_mb","end_mb","gene_id","gene_symbol"))
print(subset(both,positions.x!=positions.y))
stopifnot(all(both$upper_reads.x==both$upper_reads.y),nrow(both)*2==nrow(limits))
remaining <- merge(subset(limits,!repaired),integer,by.x=c("start_mb","gene_symbol"),by.y=c("start_mb","gene"),all.x=TRUE)
remaining$reported <- !is.na(remaining$reads)
print(with(remaining,table(start_mb,can_reach_20,reported)))
stopifnot(!any(remaining$reported & !remaining$can_reach_20))
write_precise(remaining,"verification/rna/67k_eligibility.tsv")
carrier <- read67("rna_carriers.tsv")
stopifnot(all(carrier$carrier==carrier$depth_carrier))
for (lo in c(49L,44L)) {
  suffix <- if (lo==49L) "" else "_44_69"
  cname <- paste0("carrier_control_expression_chr8",suffix,".tsv")
  aname <- paste0("ase_chr8_core",suffix,".tsv")
  dose <- read67(paste0("dosage",suffix,".tsv"),controls)
  x <- subset(carrier,start_mb==lo)
  checks[[paste("dose",lo)]] <- compare_sheet(data.frame(lib=x$lib,dose=x$mean_dose),dose,paste("carrier",lo))
  stopifnot(all((dose$dose>=.5)==x$carrier))
  checks[[paste("counts",lo)]] <- compare_sheet(read67(cname),read67(cname,controls),paste("control",lo))
  checks[[cname]] <- release67(cname,read67(cname))
  t <- read67(aname,summary)
  checks[[aname]] <- release67(aname,t)
  p <- read67(paste0("test",suffix,".tsv"),controls)
  totals <- subset(read67("ase_span.tsv",summary),start_mb==lo)
  expected <- merge(t,pred[pred$start_mb==lo,c("gene","reads","alt")],by="gene")
  x <- data.frame(expected[c("gene","reads","alt")],span_alt=totals$rna_alt,span_reads=totals$rna_reads,p=expected$p_vs_span)
  checks[[paste("exact",lo)]] <- compare_sheet(x,p,paste("conditional binomial",lo),
    key="gene",atol=1e-10,rtol=1e-10,hits="p")
  for (definition in c("historical","BED")) {
    variant <- if (definition=="BED") sub(".tsv$","_BED.tsv",aname) else aname
    d <- read67(variant,upper)
    checks[[paste("candidate",variant)]] <- compare_sheet(d,read67(aname,file.path(subset_root,definition)),
      paste("all candidates",variant),atol=1e-10,rtol=1e-10,hits=c("p_vs_span","padj"))
  }
}
write_checks(do.call(rbind,checks),"verification/rna/67k.tsv")
