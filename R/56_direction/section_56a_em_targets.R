# 56_direction/section_56a_em_targets.R
# Which CpGs were chosen before observing the deep adult strand measurements?
# Unit: a CpG with a complete flanking context, assigned to a clean 500 bp window.
# Inputs: 53g word populations, 01a pool donors and 50d positive-control identities.
# Outputs: 56_direction/tables/{em_panel.rds,sites.tsv.gz,panel.json,em_draws.tsv}
# Working directory: research/R
# Rscript 56_direction/section_56a_em_targets.R

source("53_sequence/window_groups.R")
source("56_direction/em_targets.R")
tables <- "56_direction/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
sample_map <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
controls <- read.delim("50_assay_controls/tables/em_inputs.tsv")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"new/puc19_cpg")
chromosomes <- paste0("chr",1:19)
seed <- 548109L
tail_rate <- .15
background_rate <- .005
groups <- c("gain","loss","stable","gain_ac_loss","loss_ac_loss","gain_both","gain_neither")
flags <- unlist(lapply(groups,function(group) paste0(group,age_screens)))
data.table::setDTthreads(1L)

# 1. Identify each library by its three animal tags and an independent
# control fingerprint. No adult genomic outcome enters this step.
library_record <- function(i) {
  control <- controls[i, ]
  path <- file.path(root,basename(control$path))
  stopifnot(digest::digest(file=path,algo="sha256")==control$sha256)
  meta <- sample_map[sample_map$em_sample==control$sample, ]
  prefix <- unique(meta$library)
  stopifnot(nrow(meta)==3,!anyDuplicated(meta$tag),length(prefix)==1,
            endsWith(prefix,sub("_pUC19_CpG.tsv$","",basename(path))))
  x <- read.delim(path,na.strings=character())
  stopifnot(identical(names(x),c("chrBase","chr","base","strand","coverage","freqC","freqT")),
            nrow(x)==346,all(x$chr=="plasmid_puc19c"))
  data.frame(sample=control$sample,prefix,plasmid=control_fingerprint(x))
}
libraries <- dplyr::bind_rows(lapply(seq_len(nrow(controls)),library_record))
stopifnot(nrow(libraries)==8L,!anyDuplicated(libraries$sample),!anyDuplicated(libraries$plasmid))
print(libraries[c("sample","prefix")])

# 2. Draw two independent numbers for every eligible dyad, even when
# outside the age tails. Advance one PCG64 stream in chromosome order.
# The second draw makes a background sample that can overlap the first.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
targets <- counts <- list()
for (chr in chromosomes) {
  x <- word_population(chr)
  eligible <- Reduce("|",x$masks[flags[1:8]])
  z <- array_from_file(rng$random(reticulate::tuple(length(x$region),2L)))
  tail <- eligible[x$region] & z[,1]<tail_rate
  background <- z[,2]<background_rate
  use <- which(tail | background)
  bin <- x$region[use]
  coordinates <- data.frame(chrom=chr,pos0=x$grid[x$sub[use]],start=x$windows$start[bin],
              code=x$code[use],shift=x$shift[use],tail=tail[use],background=background[use])
  coordinates[flags] <- lapply(x$masks[flags],function(v) v[bin])
  stopifnot(all(coordinates$pos0 %/% 500L*500L==coordinates$start),
            !anyDuplicated(coordinates$pos0),all(diff(coordinates$pos0)>=2L))
  targets[[chr]] <- coordinates
  counts[[chr]] <- data.frame(chrom=chr,common=nrow(z),tail_eligible=sum(eligible[x$region]),
                tail=sum(tail),background=sum(background),both=sum(tail & background),selected=length(use))
  cat(chr,length(use),"selected dyads\n")
}

# 3. Keep the rich table for the analysis. The compact request contains
# only a chromosome and a one-based base for each selected position.
panel <- dplyr::bind_rows(targets)
draws <- dplyr::bind_rows(counts)
print(colSums(draws[-1]))
print(head(panel[1:7]))
sites <- data.frame(chrom=panel$chrom,base=panel$pos0+1L)
request <- file.path(tables,"sites.tsv.gz")
write_request(sites,request)
manifest <- list(assembly="mm10",sites=nrow(sites),sha256=digest::digest(file=request,algo="sha256"),
                 libraries=libraries)
jsonlite::write_json(manifest,file.path(tables,"panel.json"),pretty=TRUE,auto_unbox=TRUE)
write_precise(draws,file.path(tables,"em_draws.tsv"))
saveRDS(panel,file.path(tables,"em_panel.rds"))
cat("Saved",nrow(panel),"targets and their selection flags in",tables,"\n")
