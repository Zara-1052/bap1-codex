# 65_histones/01_runs/section_65f5_may_grouping.R
# What changes when the two inferred May assignments are exchanged back?
# Unit    A P12 library or a fixed summit window measured in those libraries.
# Inputs  65f2 sample evidence and split results, 65f3 independent ranking,
#         65c window tables, 65d sample sheets and the reconstructed 65b summit counts.
# Outputs 65_histones/01_runs/partitions/{group_assignments,chrX_calls,ac_omissions,
#         ub_label_sensitivity,release_switches}.tsv and both P12 H2AK119ub fits.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65f5_may_grouping.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
root <- "65_histones/01_runs"
out <- file.path(root,"partitions")
data.table::setDTthreads(1L)
runs <- readRDS(file.path(root,"tables/reports.rds"))
sheet <- read.delim(file.path(root,"consensus/sheets.tsv"))
rank <- read.delim(file.path(out,"ranked_groups.tsv"))
evidence <- read.delim(file.path(out,"orientation.tsv"))
sex <- read.delim("63_chromatin_identity/corrected/genotype_chromatin.tsv")
evidence$sex_call <- sex$sex_call_data[match(evidence$library,sex$library)]
old <- subset(rank,shift==0 & run=="r_may_concdiff" & rank==1)
new <- subset(rank,shift==0 & run=="r_aug" & rank==1)

# 1. Which libraries would change sides? Read the winning split
# independently for each mark. The deletion evidence differs in
# precision across marks. A zero with sparse support is inconclusive.
arm <- function(x,test) {
  m <- match(x$mark,test$mark)
  members <- strsplit(test$grouped_as_mut[m],"+",fixed=TRUE)
  assigned <- vapply(seq_along(m),function(i) x$column[i] %in% members[[i]],logical(1))
  ifelse(assigned,"mut","ctrl")
}
groups <- subset(evidence,mark %in% old$mark)
groups$may <- arm(groups,old)
groups$august <- arm(groups,new)
groups$switched <- groups$may!=groups$august
print(subset(groups,switched,select=c(library,sex_call,may,august,core,retA,stateA)))
print(with(groups,table(mark,may,sex_call)))
stopifnot(all(groups$august==groups$label))
write_precise(groups,file.path(out,"group_assignments.tsv"))

# 2. The May H3K27ac sheet instead omitted two libraries.
# Compare the actual peak filenames because sheet labels vary.
august <- subset(sheet,sheet=="p12ac")
may <- subset(sheet,sheet=="p12ac3")
j <- match(basename(august$peak),basename(may$peak))
ac <- data.frame(august=august$id,may=may$id[j],omitted=is.na(j),peak=basename(august$peak))
print(subset(ac,omitted))
write_precise(ac,file.path(out,"ac_omissions.tsv"))
x_only <- function(id) {
  d <- runs[[id]]$data
  x <- d$chr=="chrX"
  data.frame(id,x_up=sum(d$up & x),x_down=sum(d$down & x),
             other_up=sum(d$up & !x),other_down=sum(d$down & !x))
}
chromosome <- do.call(rbind,lapply(c("p12_me3_08052025_CT","p12_me3_early_2025-05","adult_me3_401"),x_only))
print(chromosome)
write_precise(chromosome,file.path(out,"chrX_calls.tsv"))

# 3. The result files preserve the actual consequences of the
# labeling difference for May and August, including unchanged
# positions with very different effects and adjusted probabilities.
releases <- list(H2AK119ub=c("p12_ub_early_2025-05","p12_ub_08052025"),
                 H3K27me3=c("p12_me3_early_2025-05","p12_me3_08052025_CT"))
summary <- list()
for (mark in names(releases)) {
  a <- runs[[releases[[mark]][1]]]$data
  b <- runs[[releases[[mark]][2]]]$data
  j <- match(a$coordinate,b$coordinate)
  stopifnot(!anyNA(j),!anyDuplicated(j),all(a$Conc==b$Conc[j]))
  d <- data.frame(position=a$coordinate,may=a$Fold,august=b$Fold[j],
                  q_may=a$FDR,q_august=b$FDR[j],first=a$significant,second=b$significant[j])
  write_precise(d,file.path(out,paste0(mark,"_changed_assignments.tsv.gz")))
  summary[[mark]] <- with(d,data.frame(mark,n=nrow(d),may_calls=sum(first),august_calls=sum(second),
     added=sum(!first & second),lost=sum(first & !second),remaining=sum(first & second),
     joint_opposite=sum(first & second & sign(may)!=sign(august)),
     correlation=cor(may,august),median_abs_change=median(abs(august-may))))
}
write_precise(do.call(rbind,summary),file.path(out,"release_switches.tsv"))

# 4. Separate label-only sensitivity on actual count data. Hold
# the 2026-reconstructed P12 H2AK119ub summit windows fixed.
# These BAMs do not establish what the May run used. The inferred
# grouping is a diagnostic, not a proposed change to the sheet.
data <- readRDS(file.path(root,"early_ub/direct/summit/fit.rds"))
libraries <- subset(groups,mark=="H2AK119ub")
stopifnot(identical(libraries$column,colnames(data$raw)))
compare <- function(assignment) {
  design <- data.frame(row.names=libraries$column,
                       Condition=factor(libraries[[assignment]],levels=c("ctrl","mut")))
  dds <- DESeq2::DESeqDataSetFromMatrix(data$raw,design,~Condition)
  DESeq2::sizeFactors(dds) <- data$scale
  dds <- DESeq2::estimateDispersions(dds,fitType="local",quiet=TRUE)
  dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  contrast <- c("Condition","mut","ctrl")
  wald <- DESeq2::results(dds,contrast=contrast)
  shrunk <- DESeq2::lfcShrink(dds,res=wald,type="ashr",contrast=contrast)
  keep <- !is.na(shrunk$padj) & shrunk$padj<.05
  saveRDS(list(samples=design,dispersion=DESeq2::dispersions(dds),
     wald=as.data.frame(wald),posterior=as.data.frame(shrunk)),
     file.path(out,paste0("ub_summit_",assignment,".rds")))
  data.frame(assignment,n=length(keep),calls=sum(keep),up=sum(keep & shrunk$log2FoldChange>0),
             down=sum(keep & shrunk$log2FoldChange<0),minimum_q=min(shrunk$padj,na.rm=TRUE))
}
result <- rbind(compare("may"),compare("august"))
print(result)
write_precise(result,file.path(out,"ub_label_sensitivity.tsv"))
cat("Saved both labelings, sex counts and every affected peak in",out,"\n")
