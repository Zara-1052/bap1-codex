# 69_granule_dna/section_69gd06_strand_measurements.R
# Which laboratory-selected CpGs have comparable measurements in Laas et al.?
# Unit    One mm10 dyad, separate strands, ages and chemical treatments.
# Inputs  69gd05 sites and counts, 53d sequence scores, 56c screen definitions.
# Outputs 69_granule_dna/tables/{sites.rds,site_support.tsv,word_orientations.tsv}.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd06_strand_measurements.R

source("69_granule_dna/measurement_tables.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
screen <- "11"
a_cutoff <- 1
tet_cutoff <- 0.5
strong_cutoff <- 2
reference_depth <- 5L
sites <- read_granule_sites(panels)
scores <- read_preferences()
counts <- read_granule_counts(panels,"all","main")
stopifnot(nrow(counts)==nrow(sites$id))

# 1. Look up the forward and reverse NNNCGNNN measurements. Positive
# differences favor the physical cytosine on the forward strand. The SD
# is that of one orientation over 4,096 words, before taking differences.
delta <- orientation_scores(0:4095,scores)
word_table <- data.frame(code=0:4095,word=scores$words,opposite=scores$words[scores$complement+1L],
                         delta,row.names=NULL)
write_precise(word_table,file.path(out,"word_orientations.tsv"))
print(head(word_table))
direct <- delta[sites$id$code+1L,,drop=FALSE]
shift <- delta[sites$id$shift+1L,,drop=FALSE]
sites$design <- cbind(intercept=1,direct[,c("A","B","TM","D1")],
                      shiftA=shift[,"A"],shiftTM=shift[,"TM"])
rownames(sites$design) <- NULL

# 2. A positive sign indicates the proposed high side is plus. Zero
# excludes a site for this test. The shifted control uses the 21 bp
# downstream flanks from 53e with a fixed CG at the new center.
a <- direct[,"A"]
t <- direct[,"TM"]
b <- shift[,"A"]
sites$sign <- list(
  aligned=as.integer(sign(a)*(abs(a)>=a_cutoff & sign(a)*t>=tet_cutoff)),
  opposed=as.integer(sign(a)*(abs(a)>=a_cutoff & sign(a)*t<= -tet_cutoff)),
  strong=as.integer(sign(a)*(abs(a)>=strong_cutoff)),
  shifted=as.integer(sign(b)*(abs(b)>=a_cutoff & sign(b)*shift[,"TM"]>=tet_cutoff)))
print(lapply(sites$sign,table))
sites$reference <- percent_retained(sites$meth[,,"modified"],sites$meth[,,"depth"])
sites$reference_ok <- pmin(sites$meth[,"P7","depth"],sites$meth[,"P21","depth"])>=reference_depth

# 3. Trace a normal gain with a negative BS-minus-OxBS estimate. A
# single preparation per age makes such a difference especially noisy.
measure <- granule_rates(counts)
groups <- granule_populations(sites$masks,screen)
trace <- which(groups$gain & sites$sign$aligned==-1L & measure$minimum$both>=1L &
               measure$profile$H[,"P7","minus"]<0)[1]
print(sites$id[trace,])
print(sites$design[trace,])
print(counts[trace,,,])
print(measure$rate[trace,,])
print(measure$profile$H[trace,,])

# 4. Apply the minimum to each strand or to the merged dyad as specified.
# Splitting four ways refers to the laboratory selection. The same two
# Laas preparations are evaluated in every row.
support <- list()
for (split in granule_screens) {
  sets <- granule_populations(sites$masks,split)
  for (name in names(sets)) {
    use <- sets[[name]]
    support[[length(support)+1L]] <- data.frame(split,group=name,targets=sum(use),
      paired_BS=sum(use & measure$minimum$BS>=1L),paired_OxBS=sum(use & measure$minimum$OxBS>=1L),
      paired_both=sum(use & measure$minimum$both>=1L),
      paired_BS_aligned=sum(use & measure$minimum$BS>=1L & sites$sign$aligned!=0L),
      merged_all_and_reference=sum(use & measure$minimum$any>=1L & sites$reference_ok))
  }
}
site_support <- do.call(rbind,support)
print(site_support[site_support$group %in% c("gain","loss"),])
write_precise(site_support,file.path(out,"site_support.tsv"))
saveRDS(sites,file.path(out,"sites.rds"))
cat("Saved the design and all masks for",nrow(sites$id),"positions to",out,"\n")
