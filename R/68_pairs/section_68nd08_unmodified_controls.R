# 68_pairs/section_68nd08_unmodified_controls.R
# How often does an unmodified standard yield an apparent H call?
# Unit: calls in one GC bin of each published WGA control, or the two pooled.
# Inputs: 68a source_files.tsv and two unmodified GC-bin count tables.
# Outputs: tables/wga_controls.tsv and illustrative_error.tsv.
# Working directory: research/R
# Rscript 68_pairs/section_68nd08_unmodified_controls.R

suppressPackageStartupMessages(library(dplyr))
source("68_pairs/direct_pairs.R")
manifest <- read.delim(file.path(nano_tables,"source_files.tsv"))
stem <- "publication_data_gc_controls_zymo_wga_unmodified_rep"
suffix <- ".sorted.bedMethyl.percentGC.bed.gcBinned.txt"
controls <- list()
# 1. The published tables report a separate call total per bin.
# Preserve the integer counts before combining either bins or replicates.
for (j in 1:2) {
  file <- paste0(stem,j,suffix)
  path <- file.path(nano_downloads,file)
  stopifnot(digest::digest(file=path,algo="sha256")==manifest$sha256[match(file,manifest$name)])
  raw <- read.delim(path,header=FALSE,col.names=c("gc_upper","calls","m","h","fpr"))
  stopifnot(all(raw$gc_upper==seq(5,100,5)),
            all(abs(raw$fpr-(raw$h+raw$m)/raw$calls)<=1e-10*abs(raw$fpr)))
  controls[[j]] <- transform(raw[1:4],standard=paste0("ZU",j))
}
separate <- bind_rows(controls)
pooled <- separate %>% group_by(gc_upper) %>% summarise(across(c(calls,m,h),sum),.groups="drop") %>%
  mutate(standard="both")
cells <- bind_rows(separate,pooled)
collapse <- function(df,label) {
  df %>% group_by(standard) %>% summarise(across(c(calls,m,h),sum),.groups="drop") %>%
         mutate(gc_upper=label)
}

# 2. Distinguish false H per call from H among calls classified as
# modified. The GC bins follow the public controls' definitions.
higher <- collapse(filter(cells,gc_upper>70),">70")
lower <- collapse(filter(cells,gc_upper<=70),"≤70")
all_gc <- collapse(cells,"all")
result <- bind_rows(mutate(cells,gc_upper=as.character(gc_upper)),higher,lower,all_gc) %>%
   mutate(M_per_100=100*m/calls,H_per_100=100*h/calls,
       modified_per_100=100*(m+h)/calls,H_per_100_modified=100*h/(m+h))
print(tail(result,9))
write_precise(result,file.path(pair_tables,"wga_controls.tsv"))

# 3. The paper's approximate methylated standard values are used for
# illustration only. Neither standard estimates a mouse correction.
illustration <- result %>% filter(standard=="both",gc_upper %in% c("all",">70","≤70")) %>%
    transmute(gc_upper,a=modified_per_100,b=H_per_100,standard_M=97,standard_H=1.1,
              lambda=(standard_H-b)/(standard_M+standard_H-a))
print(illustration)
write_precise(illustration,file.path(pair_tables,"illustrative_error.tsv"))
cat("Saved control fractions in",pair_tables,"\n")
