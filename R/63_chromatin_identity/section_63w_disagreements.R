# 63_chromatin_identity/section_63w_disagreements.R
# Which apparent disagreements survive a second count or an alternative denominator?
# Unit    A library, an age × mark × genotype dispersion estimate, or an observed file.
# Inputs  63c, 63g–i, 63m4, 63q and the 260812 file-size manifest.
# Outputs 63_chromatin_identity/tables/{adult_z_reads,zero_probability,dispersion,atac_proxy,fastq_yield}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63w_disagreements.R

source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
out <- "63_chromatin_identity/tables"
probes <- read.delim(file.path(out,"loxp_probe.tsv"))
observed <- read.delim(file.path(out,"observations.tsv"))
full <- read.delim("63_chromatin_identity/historical/genotype_chromatin_full.tsv")
fq <- read.delim(file.path(out,"fastq_counts.tsv"))
manifest <- read.delim("../manifests/prc1_batch.tsv")
junctions <- read.delim(file.path(out,"atac_junctions.tsv"))
data.table::setDTthreads(1L)

# 1. The adult H2A.Z control 5 has zero collapsed core fragments.
# Inspect both laboratory copies at any MAPQ, and use both promoter-free
# flanks (flank B) for the quality-restricted count.
copies <- subset(probes,grepl("^H2AZ_adult_ctrl|^gen1:H2AZ_ctrl_[0-9]_late",library))
read_check <- do.call(rbind,lapply(seq_len(nrow(copies)),function(i) {
  path <- copies$path[i]
  core <- scan_interval(path,"chr14",31254032L,31256791L,"flag")
  data.frame(library=copies$library[i],core_any_mapq=sum(bitwAnd(core$flag,4L)==0L),
             flankB_q30=count_reads(path,locus_windows[2,])+count_reads(path,locus_windows[4,]))
}))
print(read_check)
write_precise(read_check,file.path(out,"adult_z_reads.tsv"))
# Ask whether the historical control exclusion changed any verdict.
controls <- subset(observed,group=="H2AZ|adult|counts")
with_ctrl5 <- screen_libraries(controls,character())
earlier <- full[match(with_ctrl5$library,full$library),]
impact <- data.frame(library=with_ctrl5$library,exclude_retB=earlier$retB,include_retB=with_ctrl5$retB,
                     exclude_verdict=earlier$verdict,include_verdict=with_ctrl5$verdict)
write_precise(impact,file.path(out,"adult_z_reference.tsv"))
cat(sum(impact$exclude_verdict!=impact$include_verdict),"verdict changes when ctrl5 returns\n")

# 2. Condition on total core-plus-flank fragments as in the first
# screen. A core count of zero does not determine whether a library
# carried an intact allele. Also show the Poisson approximation at a
# fixed flank depth. The review did not specify which calculation it used.
target <- subset(full,library=="H2AZ_adult_ctrl5")
tested <- with(full,label=="ctrl" & !is.na(retB))
odds <- target$core_ref/target$flankB_ref*c(1,.5)
p_zero <- data.frame(retention=c(1,.5),core=target$core,flank=target$flank_B,
  control_count=sum(tested),observed_counts=sum(tested & !startsWith(full$count_source,"bigwig")),
  probability_binomial=dbinom(0,target$core+target$flank_B,odds/(1+odds)),
  probability_poisson=dpois(0,target$flank_B*odds))
print(p_zero)
write_precise(p_zero,file.path(out,"zero_probability.tsv"))

# 3. The approximate dosage calculations use different denominators.
# They cannot directly measure the proportion of cells that carry Cre.
atac <- subset(full,library=="ATAC_mut1")
reference <- subset(read.delim("63_chromatin_identity/historical/mark_levels.tsv"),group=="ATAC|adult|counts")
recombination <- 1-reference$pooled_mut_retB
proxy <- data.frame(method=c("pUC19 junctions","Atoh1 density","Bap1 depletion"),
  value=c(with(junctions,per_million[set=="mut1"]/per_million[set=="mut2-6"]),
          with(atac,(atoh1_ratio-atoh1_ctrl_median)/(atoh1_mut_median-atoh1_ctrl_median)),
          (1-atac$retB)/recombination),
  lo=c(NA,NA,(1-atac$retB_hi)/recombination),hi=c(NA,NA,(1-atac$retB_lo)/recombination))
print(proxy)
write_precise(proxy,file.path(out,"atac_proxy.tsv"))

# 4. Inspect scatter explicitly on both flanks. A pooled binomial
# estimate assumes equal core fractions within a group. Pearson
# dispersion greater than one suggests more heterogeneity than that.
grouped <- subset(full,label %in% c("ctrl","mut") & stage!="unknown")
sets <- split(grouped,interaction(grouped$group,grouped$label,drop=TRUE))
spread <- list()
for (set in sets) for (flank in c("A","B")) {
  y <- set$core
  n <- y+set[[paste0("flank_",flank)]]
  number <- sum(n>0)
  p <- sum(y)/sum(n)
  if (number<2L || !is.finite(p) || p==0 || p==1) next
  pearson <- sum(((y-n*p)^2/(n*p*(1-p)))[n>0])
  spread[[length(spread)+1L]] <- data.frame(group=set$group[1],label=set$label[1],flank,
    libraries=number,pooled_fraction=p,pearson=pearson,dispersion=pearson/(number-1))
}
write_precise(do.call(rbind,spread),file.path(out,"dispersion.tsv"))
robustness <- subset(full,verdict=="consistent")
transition <- as.data.frame(table(robustness$class2,robustness$class2_phi2))
names(transition) <- c("original","halved","n")
print(subset(transition,n>0))
write_precise(transition,file.path(out,"class_transitions.tsv"))

# 5. The 260812 file sizes can test the plausibility of the surviving
# totals. They cannot establish that the missing reads were all screened.
r1 <- subset(manifest,grepl("_R1_001",filename))
r1$index <- as.integer(sub("^260812_index_([0-9]+)_.*","\\1",r1$filename))
bytes <- aggregate(bytes~index,r1,sum)
yield <- fq[c("library","total_pairs")]
yield$index <- as.integer(sub("^.*_i([0-9]+)_.*","\\1",yield$library))
yield$r1_bytes <- bytes$bytes[match(yield$index,bytes$index)]
yield$million_pairs_per_GB <- 1e3*yield$total_pairs/yield$r1_bytes
training <- yield$index %in% c(13,18)
yield$predicted_pairs <- mean(yield$million_pairs_per_GB[training])*yield$r1_bytes/1e3
print(yield)
write_precise(yield,file.path(out,"fastq_yield.tsv"))
cat("Saved the disagreement checks to",out,"\n")
