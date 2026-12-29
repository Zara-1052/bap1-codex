# 55_pool_review/section_55pr01_screen_universe.R
# Can a genotype exchange change the windows selected as normal gains?
# Unit: one clean 500 bp window with extended clearance, regardless of its original age trajectory.
# Inputs: 01a pool identities, 45a tile measurements, 45f annotations and 45h chromatin profiles.
# Outputs: grid/chr*.rds, tables/{sample_order,grid_sizes,assignments}.tsv.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr01_screen_universe.R

suppressPackageStartupMessages(library(dplyr))
source("55_pool_review/pool_assignments.R")
for (folder in c(pool_tables,"55_pool_review/grid")) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
registry <- read.delim("45_acquisition/tables/libraries.tsv")
donors <- read.delim("01_measurements/tables/adult_evoC.tsv")

# 1. Pair the entire columns. In adult DNA the two batches are
# distinct. P12 suffixes are labels and do not establish pairing
# of animals. Identify the three donors of each adult pool first.
expected <- unlist(lapply(c("P12","adult"),function(age) {
   unlist(lapply(c("ctrl","mut"),function(status) {
     prefix <- if (age=="P12") "evoC-Bap1-P12-" else "evoC-Bap1-"
     tail <- if (age=="P12") paste0("-",substr(pairs,2,2)) else rep(c("","-B2"),2)
     paste0(prefix,status,"-",substr(pairs,1,1),tail)
   }))
}))
stopifnot(identical(registry$sample_id,expected),all(registry$offset==0:15),
      n_distinct(donors$tag)==24L,all(table(donors$sample)==3L),setequal(donors$sample,expected[9:16]))
sample_order <- registry %>% mutate(pair=rep(pairs,4),index=offset+1L) %>%
   left_join(donors %>% group_by(sample_id=sample) %>% summarise(animals=paste(tag,collapse=","),.groups="drop"),
             by="sample_id",relationship="one-to-one")
print(sample_order)
write_precise(sample_order,file.path(pool_tables,"sample_order.tsv"))
write_precise(data.frame(bits=rownames(bit_matrix),bit_matrix),file.path(pool_tables,"assignments.tsv"))

# 2. Recover the full set of eligible windows. Reusing the original
# gain panel would preselect on the very labels about to be changed.
# Keep the four chromatin flags fixed under each DNA reassignment.
build_grid <- function(chr) {
  all <- read_500(chr)
  annotations <- readRDS(file.path("45_acquisition/annotations",paste0(chr,".rds")))
  marks <- readRDS(file.path("45_acquisition/profiles/base",paste0(chr,".rds")))
  columns <- c("chrom","start","n","nref","gc","visible",unlist(lapply(states,function(v) paste0(v,0:15))))
  selected <- all$clean & all$wide & all$n>=5L
  x <- all[selected,columns]
  stopifnot(all(x$chrom==chr),all(marks$chrom==chr),all(annotations$chrom==chr),
            identical(x$start,marks$start),!anyDuplicated(x$start),!anyDuplicated(annotations$start))
  x <- left_join(x,select(annotations,chrom,start,any_tss,island_unmasked,exon_bp,coding_body_bp,repeats_bp),
                  by=c("chrom","start"),relationship="one-to-one")
  if (anyNA(x)) {
    print(head(x[!complete.cases(x),]))
    stop("Missing annotations in ",chr)
  }
  for (mark in assays) {
    sign <- if (mark=="ac") -1 else 1
    x[[mark]] <- sign*marks[[paste0(mark,"_d")]]>.5 & marks[[paste0(mark,"_pool")]]>=10
  }
  # The main arms are mutually exclusive. Still retain windows with
  # both labels or neither because they can train the calibration.
  x <- mutate(x,log_n=log2(n),log_nref=log2(nref),log_tss=log2(1+any_tss),
       log_cgi=log2(1+island_unmasked),kr=k4 & ring,disjoint=kr!=ac)
  saveRDS(x,grid_file(chr))
  cat(chr,nrow(x),"windows,",sum(x$disjoint),"in disjoint chromatin groups\n")
  data.frame(chrom=chr,all_tiles=nrow(all),eligible=nrow(x),excluded=sum(!selected),
      KR=sum(x$kr & !x$ac),Ac=sum(x$ac & !x$kr),both=sum(x$kr & x$ac),neither=sum(!x$kr & !x$ac))
}
records <- parallel::mclapply(autosomes,build_grid,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(records,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",records[[bad[1]]])
summary <- bind_rows(records)
print(colSums(summary[-1]))
write_precise(summary,file.path(pool_tables,"grid_sizes.tsv"))
cat("Saved all eligible sites in 55_pool_review/grid\n")
