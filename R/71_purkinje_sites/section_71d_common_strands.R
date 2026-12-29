# 71_purkinje_sites/section_71d_common_strands.R
# Which CpGs compare the same Purkinje strands across stages and genotypes?
# Unit: one reference dyad and its two strand flags.
# Inputs: 01a pool identities, 01b fractions and 70b Purkinje strand records.
# Outputs: 71_purkinje_sites/sites/chr*.rds, tables/support_by_chrom.tsv
# and tables/pool_order.tsv
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71d_common_strands.R

source("71_purkinje_sites/strand_matching.R")
source("shared/precision.R")
root <- "71_purkinje_sites"
folder <- file.path(root,"sites")
tables <- file.path(root,"tables")
dir.create(folder,showWarnings=FALSE)
samples <- read.delim("01_measurements/tables/evoc_samples.tsv")
auto <- paste0("chr",1:19)
seed <- 7100L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. A laboratory comparison uses the same four pools per group
# for M and H. Early pool order reflects sex. The adult four positions
# correspond to sex and batch. Keep the exact labels for later splits.
roster <- data.frame(library=0:15,samples[c("sample_id","stage","condition","sex","batch")])
roster$group <- rep(c("eC","eK","aC","aK"),each=4)
roster$fold <- rep(0:1,8)
stopifnot(identical(roster$stage,rep(c("P12","adult"),each=8)),
          identical(roster$sex,rep(rep(c("female","male"),each=2),4)),
          identical(roster$condition,rep(rep(c("control","mutant"),each=4),2)))
print(roster)
write_precise(roster,file.path(tables,"pool_order.tsv"))

# 2. Match the four Purkinje stages on each orientation separately.
# An observed plus strand in WT cannot substitute for a missing
# plus strand in TKO just because the opposite strand was observed.
align_sites <- function(number) {
  chr <- auto[number]
  lab <- read_sites(chr)
  pc <- pc_dna(chr)
  stopifnot(identical(lab$pos,pc$pos),identical(dimnames(lab$milli)[[2]],roster$sample_id))
  full <- strand_intersection(pc$raw,pc_stages)
  later <- strand_intersection(pc$raw,c("p7","wt","tk"))
  support <- data.frame(pos=pc$pos,plus=full[,1],minus=full[,2],lab=lab$common,
        later_plus=later[,1],later_minus=later[,2])
  support$common <- support$lab & (support$plus | support$minus)
  support$strict <- support$lab & support$plus & support$minus
  support$pc_only <- support$later_plus | support$later_minus
  stopifnot(all(!support$strict | support$common),all(!support$common | support$pc_only))

  # 3. Assign each matched dyad to exactly one fold in genomic order.
  # The source generator draws one-byte zero/one integers. Persist
  # the assignments so gene analyses can reuse these exact positions.
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(seed+number)
  fold <- array_from_file(rng$integers(0L,2L,as.integer(sum(support$common)),dtype="int8"))
  support$fold <- NA_integer_
  support$fold[support$common] <- as.integer(fold)
  saveRDS(support,file.path(folder,paste0(chr,".rds")))
  tab <- data.frame(chrom=chr,reference=nrow(support),lab=sum(support$lab),
       all_PC=sum(rowSums(full)>0),both_PC=sum(rowSums(full)==2),
       common=sum(support$common),strict=sum(support$strict),pc_only=sum(support$pc_only),
       seed=seed+number,fold0=sum(fold==0),fold1=sum(fold==1))
  if (number==1L) {
    i <- c(which(support$common & !support$strict)[1],which(support$strict)[1])
    print(support[i, ])
    print(pc$raw[i,,,"h"])
    print(pc_dyad_means(pc$raw,full,i))
    print(lab_dyad_means(lab,i)[,1:8])
  }
  cat(chr,tab$common,"common,",tab$strict,"require both strands\n")
  tab
}
parts <- parallel::mclapply(seq_along(auto),align_sites,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
summary <- do.call(rbind,parts)
print(colSums(summary[setdiff(names(summary),c("chrom","seed"))]))
write_precise(summary,file.path(tables,"support_by_chrom.tsv"))
cat("Saved strand eligibility in",folder,"and",tables,"\n")
