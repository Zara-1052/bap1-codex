# 29_protocol/section_29pr11_consensus_versions.R
# Does a shared filename imply the same adult H2AK119ub control intervals?
# Unit    One full BED interval, grouped by autosome, sex chromosome or mitochondrial contig.
# Inputs  The four laboratory control BEDs, 65n sheets and 29m02 reconstructed replicate definitions.
# Outputs 29_protocol/tables/control_{assemblies,files,recovery}.tsv and control_versions.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr11_consensus_versions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "29_protocol/tables"
source_dir <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles")
consensus <- file.path(source_dir,"consensus/Epi")
choices <- c(ac="K27ac_ctrl.bed",adult="K27me3_ctrl.bed",ub="K119ub_ctrl.bed",ub4="K119ub_ctrl_v3.bed")
sheets <- read.delim("65_histones/03_adult/tables/sheets.tsv")
recovery <- read.delim("29_marker/tables/marker_consensus_recovery.tsv")

# 1. The count in a complete peak file includes X, Y and sometimes
# mitochondrial peaks. Keep all records before assigning the autosomal
# population. These are BED coordinates, zero-based and half-open.
read_peaks <- function(file) {
  x <- data.table::fread(file.path(consensus,file),header=FALSE,select=1:3,
    col.names=c("chrom","start","end"),data.table=FALSE)
  stopifnot(all(x$end>x$start),all(x$start>=0))
  x %>% mutate(file=file,autosomal=chrom %in% paste0("chr",1:19))
}
peaks <- bind_rows(lapply(choices,read_peaks),.id="mark")
composition <- peaks %>% group_by(mark,file) %>% summarise(rows=n(),
    autosomal=sum(autosomal),chrX=sum(chrom=="chrX"),chrY=sum(chrom=="chrY"),
    chrM=sum(chrom=="chrM"),other=rows-autosomal-chrX-chrY-chrM,.groups="drop")
print(composition)
write_precise(composition,file.path(out,"control_assemblies.tsv"))

# 2. Which exact intervals would change on switching the H2AK119ub
# file? Keep the full key so an altered endpoint counts as a change.
key <- c("chrom","start","end")
ub <- peaks %>% filter(mark %in% c("ub","ub4"),autosomal)
stopifnot(!anyDuplicated(ub[c("mark",key)]))
versions <- ub %>% select(mark,all_of(key)) %>% mutate(present=TRUE) %>%
   tidyr::pivot_wider(names_from=mark,values_from=present,values_fill=FALSE)
print(count(versions,ub,ub4))
print(head(filter(versions,ub & !ub4)))
write_precise(versions,file.path(out,"control_versions.tsv.gz"))

# 3. Twelve candidate files in the original search include both
# genotypes. A neighboring shell script retained spans supported by
# at least two sources, merged adjacent pieces and required 150 bp.
# 29a7 implements this rule. The recovered match for each autosomal
# BED in 29m02 can require a different population and threshold.
candidates <- sheets %>% filter(mark=="H2AK119ub") %>%
    select(sid,cond,date,peak_file,path)
stopifnot(!anyDuplicated(candidates$path),all(file.exists(candidates$path)),
   all(basename(candidates$path)==candidates$peak_file))
candidates$sha256 <- vapply(candidates$path,function(f) digest::digest(file=f,algo="sha256"),"")
print(count(candidates,date,cond))
write_precise(candidates,file.path(out,"control_files.tsv"))
roster <- recovery %>% filter(group=="ctrl",chromosomes=="autosomes",mark %in% names(choices)) %>%
  left_join(select(composition,mark,file,autosomal),by="mark",relationship="one-to-one")
stopifnot(nrow(roster)==length(choices),all(roster$autosomal==roster$reported))
print(select(roster,file,replicates,threshold,minimum_bp,exact,missed))
write_precise(roster,file.path(out,"control_recovery.tsv"))
cat("Saved control peak assembly and version checks in",out,"\n")
