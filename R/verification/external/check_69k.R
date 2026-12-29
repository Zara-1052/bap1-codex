# Rscript verification/external/check_69k.R
# Require exact site counts, block keys and discrete read identities.
# Allow up to 5e-14 percentage points for subtraction and scaling.
source("verification/core/compare.R")
suppressPackageStartupMessages(library(dplyr))
out <- "69_strand_index/quality"
root <- "69_strand_index/controls"
old <- "../investigations/tet_reference"
ref <- file.path(old,"results")
checks <- list()
checks$blocks <- compare_tables(file.path(out,"q20_blocks.tsv"),file.path(ref,"q20_blocks.tsv"),
     "paired events",c("run","mate","block"),c("retainC","retainT","all","q20","shift_pp"),5e-14)
checks$controls <- compare_tables(file.path(out,"block_controls.tsv"),file.path(ref,"block_controls.tsv"),
     "control rates",c("run","block","state"),c("p","p20"),3e-16)
keys <- read_tsv(file.path(root,"labels.tsv"))
reads <- read_tsv(file.path(out,"modal_reads.tsv"))
observed <- read_tsv(file.path(out,"prefix_controls.tsv"))
for (run in unique(reads$run)) {
  raw <- readRDS(file.path(root,paste0(run,".rds")))
  # First reduced match anywhere on the 76-base read (69e) compared
  # to a fixed-position check on all reads (69k).
  modal <- filter(raw,start==0L)
  hits <- reads[reads$run==run, ]
  stopifnot(nrow(hits)==nrow(modal),all(hits$spot==modal$spot),all(hits$block==0L),
            all(hits$sequence==modal$sequence),all(hits$strand==modal$strand))
  stat <- grep("verified in prefix",readLines(file.path(old,"logs",paste0("rescan_pack_",substr(run,9,11),".log"))),value=TRUE)
  stopifnot(length(stat)==1L,as.integer(strsplit(stat," ")[[1]][5])==nrow(modal))
  data <- read_tsv(file.path(ref,paste0(run,"_offsets.tsv")))
  summary <- hits %>% count(run,sequence,strand,name="reads")
  checks[[run]] <- compare_tables(summary,data[data$start==0L,names(summary)],paste(run,"reads"),c("sequence","strand"))
  # Independently index each labelled base without expanding reads
  # through the within-control many-to-many join.
  result <- lapply(seq_len(nrow(keys)),function(j) {
    k <- keys[j, ]
    obs <- modal[modal$sequence==k$sequence & modal$strand==k$strand, ]
    position <- k$offset+1L
    nt <- substring(obs$bases,position,position)
    q <- utf8ToInt(paste0(substring(obs$quality,position,position),collapse=""))-33L
    ok <- nt %in% c("C","T")
    high <- ok & q>=20L & position>6L
    data.frame(run,control=k$sequence,strand=k$strand,pos=k$offset,state=k$state,cg=k$cg,
          block=0L,n=sum(ok),C=sum(nt=="C"),n_high=sum(high),C_high=sum(nt[high]=="C"))
  })
  checks[[paste(run,"sites")]] <- compare_tables(observed[observed$run==run, ],bind_rows(result),
                     paste(run,"sites"),c("control","strand","pos"))
}
first <- read_tsv(file.path(out,"first_pass.tsv"))
stopifnot(nrow(first)==2L*19L*16L*2L,!anyDuplicated(first[c("run","chrom","block","mate")]),
          all(first$hits==first$exact),all(first$n_C==first$Cs),all(first$paired==first$located))
save_comparison(bind_rows(checks),"verification/external/69k.tsv")
