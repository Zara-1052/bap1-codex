# 64_atac/section_64n_offsets.R
# Do library-specific shifts track the fraction of reads in peaks or mitochondrial DNA?
# Unit    One animal, identified by its 251126 ATAC library.
# Inputs  64a index, 64b full report, 64c unique assignments, 64g pair counts, 64l/m fits.
# Outputs 64_atac/read_models/<coordinates>/{offset_library,offset_peaks,offset_uncertainty,
#         v6_library_offsets,v10_frip_offsets,normalization_shifts,effect_coverage}.tsv.
# From research/R in R_env run   Rscript 64_atac/section_64n_offsets.R

suppressPackageStartupMessages(library(edgeR))
source("shared/precision.R")
choice <- Sys.getenv("ATAC_COORDINATES","reported")
stopifnot(choice %in% c("reported","bed"))
folder <- "64_atac/tables"
out <- file.path("64_atac/read_models",choice)
counts <- readRDS(file.path(folder,"alignment_matrices.rds"))
index <- read.delim(file.path(folder,"idxstats_mapped.tsv"))
samples <- read.delim(file.path(folder,"libraries.tsv"))
lab <- readRDS(file.path(folder,"reports.rds"))$full
assignments <- if (choice=="reported") "64_atac/featurecounts" else "64_atac/featurecounts_bed"
records <- subset(read.delim(file.path(assignments,"assignments.tsv")),unit=="frags")
normalization <- read.delim(file.path(out,"normalization.tsv"))
data.table::setDTthreads(1L)
Fr <- if (choice=="reported") counts$frags else counts$bed_frags
stopifnot(identical(samples$library,index$library),identical(index$library,records$library),
          identical(index$library,normalization$library),identical(index$library,colnames(Fr)),
          identical(rownames(Fr),paste0("r",lab$rid)),all(colSums(Fr)==records$peak_assignments))

# 1. Keep autosomal peaks with mean CPM above one, then subtract
# each peak's mean log2 concentration from all its libraries.
# The denominator is all mapped reads. The pseudocount is per peak
# and library and is added only after selecting the peak set.
auto <- !lab$Peak_Chr %in% c("chrX","chrY")
pairs <- Fr[auto,]
cpm <- rowMeans(edgeR::cpm(pairs,lib.size=index$mapped))
eligible <- cpm>1
x <- log2(sweep(pairs[eligible,]+.5,2L,index$mapped,"/"))
deviation <- x-rowMeans(x)
offset <- apply(deviation,2L,median)
print(head(deviation))
print(table(eligible))
write_precise(data.frame(peak=rownames(pairs),mean_cpm=cpm,eligible),file.path(out,"offset_peaks.tsv"))

# 2. For FRiP count each pair with at least one assignment once,
# including chrX/Y. Division by mapped reads / 2 approximates the
# number of mapped pairs. This differs from summing peak counts.
library_data <- data.frame(library=index$library,date=samples$date,geno=samples$genotype,
  offset_libsize=offset,frip_frags_over_mapped_pairs=records$assigned/(index$mapped/2),
  chrM_share_mapped=index$chrM_mapped/index$mapped,peak_assignments=colSums(Fr),
  assigned_pairs=records$assigned)
print(library_data)
write_precise(library_data,file.path(out,"offset_library.tsv"))
rounded <- library_data
rounded[4:6] <- lapply(rounded[4:6],round,digits=4L)
write_precise(rounded[1:4],file.path(out,"v6_library_offsets.tsv"))
write_precise(rounded[c(1,5,6,4)],file.path(out,"v10_frip_offsets.tsv"))

# 3. Earlier summaries used unrounded offsets for Welch tests,
# followed by a second report on four-decimal offsets. Show both.
# The uncertainty uses animals, not peaks, as the units.
test_offset <- function(d,version,scope) {
  if (scope!="pooled") d <- d[d$date==scope,]
  mutant <- d$geno=="mut"
  a <- d$offset_libsize[mutant]
  b <- d$offset_libsize[!mutant]
  shift <- mean(a)-mean(b)
  va <- var(a)/length(a)
  vb <- var(b)/length(b)
  se <- sqrt(va+vb)
  df <- (va+vb)^2/(va^2/(length(a)-1)+vb^2/(length(b)-1))
  half <- qt(.975,df)*se
  chr <- log2(1-d$chrM_share_mapped)
  data.frame(version,scope,n_mut=length(a),n_ctrl=length(b),mut_minus_ctrl=shift,
       se,df,low=shift-half,high=shift+half,p=2*pt(-abs(shift)/se,df),
       r_frip=cor(d$offset_libsize,d$frip_frags_over_mapped_pairs,method="spearman"),
       r_chrM=cor(d$offset_libsize,d$chrM_share_mapped,method="spearman"),
       nonM_shift=mean(chr[mutant])-mean(chr[!mutant]))
}
estimates <- list()
for (scope in c("pooled","250310","250731")) {
  estimates[[scope]] <- test_offset(library_data,"full",scope)
  estimates[[paste0(scope,"_text")]] <- test_offset(rounded,"four_decimals",scope)
}
results <- do.call(rbind,estimates)
print(results)
write_precise(results,file.path(out,"offset_uncertainty.tsv"))

# 4. How much of a shift does peak-based normalization remove
# from the mutant libraries? Each factor multiplies the library
# size before fitting. Show this effect on the same log2 scale.
scales <- do.call(rbind,lapply(c("nf_TMM","nf_RLE"),function(field) {
  s <- log2(normalization[[field]])
  mutant <- samples$genotype=="mut"
  data.frame(field,mut_minus_ctrl=mean(s[mutant])-mean(s[!mutant]))
}))
print(scales)
write_precise(scales,file.path(out,"normalization_shifts.tsv"))

# 5. One full peak lacks an estimated effect in the historical
# DESeq2 runs. Preserve the missing correlation in the original
# printout, identify excluded keys and also use paired finite values.
effects <- missing <- list()
for (area in c("all","autosomal")) for (unit in c("reads","frags")) {
  tag <- paste(unit,area,sep="_")
  model <- readRDS(file.path(out,paste0("idxstats_mapped_",tag,".rds")))
  d <- if (area=="all") lab else lab[auto,]
  stopifnot(identical(model$rows,paste0("r",d$rid)))
  a <- model$values$log2FoldChange
  ok <- is.finite(a) & is.finite(d$Fold)
  if (any(!ok)) missing[[tag]] <- data.frame(unit,area,d[!ok,c("rid","Peak_Chr","Peak_Start","Peak_End")],
                                            lab=d$Fold[!ok],log2FC=a[!ok])
  effects[[tag]] <- data.frame(unit,area,n=length(a),usable=sum(ok),
        r_printed=cor(a,d$Fold),r_complete=cor(a[ok],d$Fold[ok]),
        finite_large_share=sum(a[ok]>1)/sum(abs(a[ok])>1))
}
write_precise(do.call(rbind,effects),file.path(out,"effect_coverage.tsv"))
if (length(missing)) write_precise(do.call(rbind,missing),file.path(out,"missing_effects.tsv"))
cat("Saved library coverage, offsets and per-animal uncertainty in",out,"\n")
