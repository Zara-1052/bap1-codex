# 25_assays/section_25q_domain_selection.R
# Does adult H3K27me3 fall in domains defined without the adult control libraries?
# Unit: a unique high-quality midpoint in one of four region definitions.
# Inputs: lab consensus and older experimental peaks, 22a control classes,
# 22d library key and retained adult H3K27me3 fragments.
# Outputs: tables/selection/ per-library, per-chromosome and date results.
# Working directory: research/R
# Rscript 25_assays/section_25q_domain_selection.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- "/data2/rs_256/workdir"
consensus <- file.path(root,"Func_annotation_v2/subtracted_bedfiles/consensus")
out <- "25_assays/tables/selection"
dir.create(out,showWarnings=FALSE)
definitions <- c(ctrl_adult=file.path(consensus,"Epi/K27me3_ctrl.bed"),
                 mut_adult=file.path(consensus,"Epi/K27me3_mut.bed"),
                 p12_ctrl=file.path(consensus,"P12/P12_K27me3_ctrl.bed"),
                 me3late2022=file.path(root,"DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed"))
sets <- lapply(definitions,read_bed)
libraries <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
     stage=="adult" & mark=="me3"]

# 25q.1  Exclude active and bivalent bins from every domain definition ----
# A control-defined set could select upward noise in the control signal.
# Use another age and an earlier experiment for alternative regions and
# mutant peaks for the mirror comparison. The same adult control activity
# and quiet definitions still enter all four comparisons.
masks <- areas <- list()
for (chr in mouse_autosomes) {
  label <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
  keep <- !label %in% c(4L,5L,7L)
  use <- lapply(sets,function(d)overlap_bins(d[chrom==chr],length(label)) & keep)
  stopifnot(identical(use$ctrl_adult,label==6L))
  regions <- c(list(readable=label<7L,quiet=label<2L),use)
  masks[[chr]] <- lapply(regions,as.raw)
  areas[[chr]] <- as.data.table(as.list(vapply(regions,sum,0)))
}
area <- rbindlist(areas,idcol="chrom")
print(area[,lapply(.SD,sum),.SDcols=names(sets)]*50/1e6)
fwrite(area,file.path(out,"bins.tsv"),sep="\t")

# 25q.2  Does the domain share fall more than quiet chromatin? ----
# Denominators include every readable bin. Use one log ratio per date
# regardless of whether the date contributed one or two animal pairs.
measured <- list()
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  f <- library_fragments(sample,work,pair_dir="")
  rows <- split(seq_len(nrow(f)),f$ch)
  for (j in 1:19) {
    d <- f[rows[[as.character(j)]]]
    selected <- quality_filters(d)$q30_dedup
    index <- (d$left[selected]+d$span[selected]%/%2L)%/%50L+1L
    n <- vapply(masks[[j]],function(mask)sum(as.integer(mask[index])),0)
    measured[[paste(i,j)]] <- cbind(sample[,.(name,date,genotype)],chrom=mouse_autosomes[j],
                                  as.data.table(as.list(n)))
  }
  cat(format(Sys.time()),sample$library,"\n")
  rm(f,rows)
  gc()
}
by_chrom <- rbindlist(measured)
totals <- by_chrom[,lapply(.SD,sum),by=.(name,date,genotype),.SDcols=c("readable","quiet",names(sets))]
long <- melt(totals,id.vars=c("name","date","genotype","readable","quiet"),measure.vars=names(sets),
             variable.name="set",value.name="count")
long[,c("domain_log","quiet_log"):=list(log2(count/readable),log2(quiet/readable))]
effects <- long[,.(domain=mean(domain_log[genotype=="mut"])-mean(domain_log[genotype=="ctrl"]),
                    quiet=mean(quiet_log[genotype=="mut"])-mean(quiet_log[genotype=="ctrl"])),by=.(date,set)]
effects[,domain_minus_quiet:=domain-quiet]
print(effects[,.(mean=mean(domain_minus_quiet),n_negative=sum(domain_minus_quiet<0)),by=set])
write_precise(by_chrom,file.path(out,"chromosome_counts.tsv"))
write_precise(totals,file.path(out,"me3_selection_counts.tsv"))
write_precise(effects,file.path(out,"me3_selection_check.tsv"))
cat("Saved all region choices and date contrasts in",out,"\n")
