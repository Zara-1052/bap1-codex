# 75_shared_regions/section_75a_shared_counts.R
# Where can raw PC reads, deposited PC values and lab DNA be compared?
# Unit: a dyad with a common PC orientation and all lab pools measured.
# Inputs: 71d matched strands and 69h retained full count archives.
# Outputs: 75_shared_regions/strands/chr*.rds, tables/{selection,example}.tsv
# Working directory: research/R
# Rscript 75_shared_regions/section_75a_shared_counts.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/comparable_dyads.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dir.create(common_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(common_dir,"strands"),showWarnings=FALSE)
policies <- c("r1","r2","r1_allpaired")
counts <- pc_count_root()

# 1. The unpaired analysis in 74 could include sites missing from
# a deposited track or a lab pool. Start again with the intersection
# across the four PC tracks and sixteen lab measurements from 71d.
# The raw DNA support requirement will be applied separately.
restrict_counts <- function(chr) {
  support <- pc_support(chr)
  common <- which(support$lab & (support$plus | support$minus))
  stopifnot(identical(common,which(support$common)))
  strand <- strand_rows(common)
  observed <- cbind(plus=support$plus[common],minus=support$minus[common])
  data <- list(dyad=common,pos=support$pos[common],measured=observed)
  for (mode in policies) {
    raw <- channel_counts(chr,mode,nrow(support),counts)
    data[[mode]] <- list(n=raw$n[strand, ,drop=FALSE],C=raw$C[strand, ,drop=FALSE])
  }
  stopifnot(all(data$r1$n<=data$r1_allpaired$n),all(data$r1$C<=data$r1_allpaired$C))
  saveRDS(data,file.path(common_dir,"strands",paste0(chr,".rds")))

  # 2. In a dyad comparison the raw and deposited observations may
  # come from different strands. Tabulate support both ways before
  # selecting any genes, peaks or methylation response.
  rows <- list()
  for (mode in read_policies) {
    raw <- raw_policy(data,mode)
    by_dyad <- dyad_counts(raw)
    for (control in names(raw_supports)) {
      strands <- choose_control(raw,control)
      same <- shared_channels(strands$n) & as.vector(t(observed))
      dyads <- choose_control(by_dyad,control)
      joint <- shared_channels(dyads$n)
      paired <- colSums(matrix(same,2L))>0
      stopifnot(!any(paired & !joint))
      rows[[paste(mode,control)]] <- data.frame(chrom=chr,mode,control=control_names[[control]],
          support=raw_supports[[control]],reference=nrow(support),common=length(common),
          same_strands=sum(same),same_dyads=sum(paired),dyads=sum(joint),different_strands=sum(joint & !paired))
    }
  }
  cat(chr,length(common),"shared dyads before requiring any raw reads\n")
  bind_rows(rows)
}
parts <- parallel::mclapply(chromosomes,restrict_counts,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.data.frame,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",parts[which(failed)[1]])
support <- bind_rows(parts)
print(support %>% group_by(mode,control,support) %>%
          summarise(across(common:different_strands,sum),.groups="drop"))
write_precise(support,file.path(common_tables,"selection.tsv"))

# 3. Inspect a dyad that qualifies when both strands can contribute
# even though neither strand satisfies the stricter requirement.
chr1 <- measured("chr1")
raw <- raw_policy(chr1,"r1_or_r2")
dyad <- dyad_counts(raw)
same <- shared_channels(raw$n) & as.vector(t(chr1$measured))
j <- which(shared_channels(dyad$n) & colSums(matrix(same,2L))==0L)[1]
i <- strand_rows(j)
example <- data.frame(chrom="chr1",pos=chr1$pos[j],strand=c("+","-"),
     common_pc=as.vector(chr1$measured[j, ]),run_qualified=shared_channels(raw$n[i, ]),
     raw$n[i, ],setNames(as.data.frame(raw$C[i, ]),paste0(pc_channels,"_C")))
print(example)
write_precise(example,file.path(common_tables,"example.tsv"))
cat("Matched count inputs saved under",common_dir,"\n")
