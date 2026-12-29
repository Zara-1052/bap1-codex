# 67_snp_blocks/section_67l2_ring_break.R
# Do the three August RING1B mutants remain B6 across the whole chr8:50–69 Mb interval?
# Unit    One library and 1 Mb window, then one tested animal or RING1B interval.
# Inputs  67h–i dosage and tests, 67p2 regional allele sums, 25w1 and 25ab RING1B intervals.
# Outputs 67_snp_blocks/tables/ring_{dosage,exceptions,genotype_linkage,feature_overlap}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l2_ring_break.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
assay <- "25_ring1b/tables"
samples <- read.delim(file.path(assay,"libraries.tsv"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
ancestry <- readRDS(file.path(out,"library_windows.rds"))
tests <- readRDS(file.path(out,"tests.rds"))
animals <- read.delim(file.path(out,"animal_dosage.tsv.gz"))
labels <- read.delim(file.path(out,"animals.tsv"))
review <- "67_snp_blocks/regional"
sums <- read.delim(file.path(review,"k6/window_calls.tsv.gz"))
outer <- 49:71
chr <- "chr8"
data.table::setDTthreads(1L)
l <- match(samples$sample,libraries$lib)
stopifnot(!anyNA(l),identical(samples$bamReads,libraries$bam[l]),identical(samples$cond,libraries$genotype[l]))

# 1. The original text describes the three August mutants as B6
# from 50 Mb onward. Preserve exactly what this would imply inside
# [50,69) and check it against each reported, depth-qualified call.
grid <- expand.grid(mb=outer,lib=samples$sample,stringsAsFactors=FALSE)
grid$chrom <- chr
grid$primary <- samples$primary[match(grid$lib,samples$sample)]
grid$genotype <- samples$cond[match(grid$lib,samples$sample)]
grid$inside_claim <- with(grid,mb>=50 & mb<69 & primary & genotype=="mut")
grid$prose_dose <- ifelse(grid$inside_claim,0L,NA_integer_)
i <- match(paste0(chr,":",grid$mb),rownames(ancestry$dose))
j <- match(grid$lib,colnames(ancestry$dose))
grid$shared_reads <- ancestry$depth[cbind(i,j)]
grid$dose <- ancestry$dose[cbind(i,j)]
grid$disagrees <- with(grid,inside_claim & !is.na(dose) & dose!=prose_dose)
print(with(subset(grid,inside_claim),table(lib,dose,useNA="always")))

# 2. The independent pileup check used a different depth cap and a
# different decision rule. Recompute the ratio from the retained ALT
# and expected-depth sums, excluding the previously assigned labels.
# Missing windows and insufficient coverage are never B6 evidence.
k <- subset(sums,chrom==chr & lib %in% samples$sample & mb %in% outer,
            select=c(lib,mb,a,nn,nq))
stopifnot(!anyDuplicated(k[c("lib","mb")]))
k$ratio <- (k$a/k$nn)/(.5*k$nq/k$nn)
k$decision <- with(k,ifelse(nn<20,"unmeasured",
                     ifelse(ratio>=.4,"carrier",ifelse(ratio<.15,"B6","ambiguous"))))
d <- merge(grid,k,by=c("lib","mb"),all.x=TRUE)
wrong <- subset(d,disagrees)
print(wrong)
write_precise(d,file.path(out,"ring_dosage.tsv"))
write_precise(wrong,file.path(out,"ring_exceptions.tsv"))

# 3. A carrier call at the same position in all three mutants and
# none of the August controls makes a local genotype and carrier
# effect inseparable in that comparison. Keep April separate.
summarize_pairs <- function(mb,primary_only) {
  x <- d[d$mb==mb & (!primary_only | d$primary),]
  m <- subset(x,genotype=="mut" & !is.na(dose))
  c <- subset(x,genotype=="ctrl" & !is.na(dose))
  a <- tests[tests$chrom==chr & tests$mb==mb,]
  external <- animals[animals$chrom==chr & animals$mb==mb,,drop=FALSE]
  control <- labels$animal[labels$genotype=="ctrl"]
  carriers <- if (!nrow(external)) character() else control[which(unlist(external[control])>0)]
  data.frame(chrom=chr,mb,cohort=if (primary_only) "August" else "all",
    measured_mut=nrow(m),carrier_mut=sum(m$dose>0),measured_ctrl=nrow(c),carrier_ctrl=sum(c$dose>0),
    perfect_separation=nrow(m)>0L && nrow(c)>0L && all(m$dose>0) && all(c$dose==0),
    animal_mut=a$mut_carriers[1],tested_mut=a$n_mut[1],animal_ctrl=a$ctrl_carriers[1],
    tested_ctrl=a$n_ctrl[1],control_carriers=paste(carriers,collapse=","),
    fisher_p=a$p_carrier[1],adjusted_p=a$p_carrier_fwer_perm[1])
}
by_window <- do.call(rbind,lapply(outer,function(mb)
  rbind(summarize_pairs(mb,TRUE),summarize_pairs(mb,FALSE))))
print(subset(by_window,mb %in% c(49,50,61,62,63,64,69)))
write_precise(by_window,file.path(out,"ring_genotype_linkage.tsv"))

# 4. The error is in the description. The original tests and RING1B
# models never imposed that prose label. Count exposed features before
# deciding how much it matters. DiffBind intervals are 1-based closed.
# The DNA screen uses [tile start - 250, tile start + 750) on mm10.
peaks <- read.delim(file.path(assay,"lab_call.tsv.gz"))
screen <- readRDS(file.path(assay,"windows/window_effects.rds"))
windows <- as.data.frame(screen$effects)
flags <- as.data.frame(screen$flags)
index <- sort(unique(wrong$mb))
impact <- do.call(rbind,lapply(index,function(mb) {
  lo <- mb*1e6
  hi <- lo+1e6
  in_peak <- with(peaks,seqnames==chr & end>lo & start-1L<hi)
  in_dna <- with(windows,chrom==chr & start+750L>lo & start-250L<hi)
  data.frame(chrom=chr,mb,lab_sites=sum(in_peak),lab_significant=sum(in_peak & peaks$FDR<.05),
    dna_screen=sum(in_dna),dna_selected=sum(in_dna & flags$orig_p1p2p3))
}))
print(impact)
write_precise(impact,file.path(out,"ring_feature_overlap.tsv"))
cat(nrow(wrong),"measured library-window exceptions in",length(index),"Mb. Results saved in",out,"\n")
