# 97_gene_discussion/section_97g03_local_amounts.R
# Why is more 5hmCG retained at positions with a larger fall in H share?
# Slide 5 and HTML 16. Unit is a 5 kb position by matched adult DNA pair.
# Inputs are 97g01 interval tails, 38c M, H and total and 38a pool IDs.
# Outputs under 97_gene_discussion/tables are local_pairs.tsv.gz,
# local_pools.tsv and local_amounts.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g03_local_amounts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
grid <- readRDS("38_gene_contacts/tables/grid.rds")
roster <- fread("38_gene_contacts/tables/libraries.tsv")
positions <- fread(file.path(tables,"positions.tsv.gz"))
active <- positions[ranking=="ac20" & fifth==5L & side!="middle"]
keys <- c("chrom","start","gene")
index <- grid[active,on=keys,which=TRUE]
stopifnot(!anyNA(index),!anyDuplicated(index),all(active$sites==grid$n[index]))

# 1. M and H are percentages of all measured CpGs. Their sum S is the
# typed component of total modification T. Compute the H share f before
# any averaging, because a high-S interval would otherwise have more weight.
chemistry <- function(offset) {
  observed <- function(key) grid[[paste0(key,offset)]][index]
  M <- observed("M")
  H <- observed("H")
  typed <- M+H
  if (any(typed<=0)) {
    print(active[which(typed<=0)[1]])
    stop("Undefined H share")
  }
  data.table(M,H,T=observed("T"),S=typed,f=H/typed)
}
print(head(chemistry(8)))

# 2. For each matched pair, the H change is exactly the sum of the
# contributions from ΔS and Δf. The reported change in T also includes
# unresolved modified calls. Keep it separate from the amount term.
contributions <- function(offset) {
  ctrl <- chemistry(offset)
  mut <- chemistry(offset+4L)
  control_index <- offset+1L
  mutant_index <- offset+5L
  sample <- roster[control_index]
  mate <- roster[mutant_index]
  stopifnot(sample$condition=="control",mate$condition=="mutant",
            sample$batch==mate$batch,sample$sex==mate$sex)
  out <- active[,.(chrom,gene,start,side)]
  out[,control:=sample$sample_id]
  out[,mutant:=mate$sample_id]
  out[,M:=mut$M-ctrl$M]
  out[,H:=mut$H-ctrl$H]
  out[,T:=mut$T-ctrl$T]
  out[,F:=100*(mut$f-ctrl$f)]
  out[,typed:=mut$S-ctrl$S]
  out[,amount:=typed*(mut$f+ctrl$f)/2]
  out[,composition:=(mut$f-ctrl$f)*(mut$S+ctrl$S)/2]
  stopifnot(max(abs(out$H-out$amount-out$composition))<1e-10)
  out
}
changes <- rbindlist(lapply(8:11,contributions))
print(changes[1])
write_precise(changes,file.path(tables,"local_pairs.tsv.gz"))

# 3. First give the two tails equal standing within a gene, then give
# every gene one vote. Finally average the four sex and batch contrasts.
fields <- c("M","H","T","F","typed","amount","composition")
by_gene <- changes[,lapply(.SD,mean),by=.(control,mutant,side,gene),.SDcols=fields]
pools <- by_gene[,c(list(genes=.N),lapply(.SD,mean)),by=.(control,mutant,side),.SDcols=fields]
values <- melt(pools,id.vars=c("control","mutant","side","genes"),
               measure.vars=fields,variable.name="measurement",variable.factor=FALSE)
levels <- dcast(values,control+mutant+genes+measurement~side,value.var="value")
levels[,gap:=high-low]
summary <- levels[,.(genes=unique(genes),low=mean(low),high=mean(high),gap=mean(gap)),by=measurement]
print(summary)
cat("Amount plus composition",summary[measurement %in% c("amount","composition"),sum(gap)],"\n")
write_precise(levels,file.path(tables,"local_pools.tsv"))
write_precise(summary,file.path(tables,"local_amounts.tsv"))
cat("Saved one row per position and matched pair in",tables,"\n")
