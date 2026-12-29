# 71_purkinje_sites/section_71f_direct_queries.R
# What changes if one profile alone is measured on the opposite strand?
# Unit: a reference dyad in one of three independently selected regions per chromosome.
# Inputs: 71b/c coordinates, 71e library profiles, 01a and 70a BigWigs and mm10 FASTA.
# Outputs: 71_purkinje_sites/tables/{direct_rows,direct_checks}.tsv,
# {direct_dyads,direct_measurements}.tsv.gz
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71f_direct_queries.R

suppressPackageStartupMessages(library(dplyr))
source("71_purkinje_sites/region_means.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
pc <- read.delim("70_purkinje/tables/track_groups.tsv")
lab <- read.delim("01_measurements/tables/evoc_samples.tsv")
pc_files <- file.path(work,"retained/development/purkinje",pc$file)
lab_files <- file.path(repos,as.vector(rbind(lab$mc,lab$hmc)))
elements <- pc_elements()
genes <- pc_genes()
library_means <- pc_regions("libraries")
seed <- 1109L
auto <- paste0("chr",1:19)
data.table::setDTthreads(1L)

# 1. Draw the two anchors and then one gene or valley in original
# row order. IDs in the stored results start at zero. The random
# stream is regenerated with the original NumPy PCG64 implementation.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
pick <- function(x,chr) {
  eligible <- which(x$chrom==chr)-1L
  as.integer(reticulate::py_to_r(rng$choice(np$array(eligible))$item()))
}
draws <- bind_rows(lapply(auto,function(chr) {
  ids <- c(pick(elements,chr),pick(elements,chr),pick(genes,chr))
  centers <- elements$center[ids[1:2]+1L]
  body <- genes[ids[3]+1L, ]
  data.frame(chrom=chr,row=ids,unit=c("element","element",body$segment),
       start=c(centers-2000L,body$start),end=c(centers+2001L,body$end))
}))
print(head(draws))
write_precise(draws,file.path(pc_tables,"direct_rows.tsv"))

# 2. Search the FASTA directly. Include one extra base to determine
# whether a C at the last base of a half-open interval begins a CpG.
# Query all forty BigWigs separately, bypassing the packed grids.
reference <- Rsamtools::FaFile(fasta)
measure_draw <- function(i) {
  d <- draws[i, ]
  interval <- GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end+1L))
  sequence <- Rsamtools::scanFa(reference,param=interval)[[1]]
  pos <- BiocGenerics::start(Biostrings::matchPattern("CG",sequence))+d$start-1L
  query <- function(file) read_bigwig(file,d$chrom,d$start,d$end+1L)
  profiles <- lapply(pc_files,query)
  value <- function(table,at) table$value[match(at,table$start)]
  plus <- do.call(cbind,lapply(profiles,value,at=pos))
  minus <- do.call(cbind,lapply(profiles,value,at=pos+1L))
  samples <- do.call(cbind,lapply(lapply(lab_files,query),value,at=pos))
  same_plus <- complete.cases(plus)
  same_minus <- complete.cases(minus)
  observed <- complete.cases(samples)
  used <- observed & (same_plus | same_minus)

  # 3. The first check averaged an extra strand whenever one track
  # happened to have it. The corrected check averages only strands
  # jointly measured in every Purkinje profile. The eligibility set
  # of dyads and the lab values are identical in the two calculations.
  pair_mean <- function(a,b) {
    n <- is.finite(a)+is.finite(b)
    a[is.na(a)] <- 0
    b[is.na(b)] <- 0
    (a+b)/n
  }
  earlier <- pair_mean(plus,minus)
  plus[!same_plus, ] <- NA_real_
  minus[!same_minus, ] <- NA_real_
  revised <- pair_mean(plus,minus)
  part <- if (d$unit=="element") {
    distance <- abs(pos-d$start-2000L)
    ifelse(distance<=200L,"core",ifelse(distance>=501L,"flank","gap"))
  } else rep("gene",length(pos))
  sites <- data.frame(draw=i,chrom=d$chrom,row=d$row,pos,part,same_plus,same_minus,observed,used)
  windows <- if (d$unit=="element") c("core","flank") else "gene"
  estimates <- list()
  for (window in windows) {
    k <- used & part==window
    ref <- library_means[library_means$id==d$row & library_means$window==window, ]
    stopifnot(nrow(ref)==1L,ref$n==sum(k))
    if (!any(k)) next
    fields <- setdiff(names(ref),c("id","window","n"))
    current <- 100*colMeans(cbind(revised,samples)[k, ,drop=FALSE])
    first <- 100*colMeans(cbind(earlier,samples)[k, ,drop=FALSE])
    estimates[[window]] <- data.frame(draw=i,chrom=d$chrom,row=d$row,window,n=sum(k),field=fields,
           initial=first,direct=current,regional=as.numeric(ref[1,fields]))
  }
  list(dyads=sites,estimates=bind_rows(estimates))
}
parts <- lapply(seq_len(nrow(draws)),measure_draw)
sites <- bind_rows(lapply(parts,"[[","dyads"))
detail <- bind_rows(lapply(parts,"[[","estimates")) %>%
    mutate(first_error=abs(initial-regional),error_pp=abs(direct-regional))
checks <- detail %>% group_by(draw,chrom,row,window,n) %>%
    summarise(initial_max_pp=max(first_error),max_err_pp=max(error_pp),.groups="drop")
print(head(arrange(detail,desc(first_error))))
print(checks %>% group_by(window) %>% summarise(rows=n(),positions=sum(n),largest_error=max(max_err_pp)))
write_precise(sites,file.path(pc_tables,"direct_dyads.tsv.gz"))
write_precise(detail,file.path(pc_tables,"direct_measurements.tsv.gz"))
write_precise(checks,file.path(pc_tables,"direct_checks.tsv"))
cat(nrow(draws),"direct regions including those without common coverage in",pc_tables,"\n")
