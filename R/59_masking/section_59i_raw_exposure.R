# 59_masking/section_59i_raw_exposure.R
# Which DNA windows have a large H2AK119ub gain by fragment count alone?
# Unit: a 500 bp tile, counting unique midpoints in the centered 1 kb.
# Inputs: 59d roster, 59e library counts, 59h coordinates and profiles.
# Outputs: 59_masking/tables/raw_{ub_6,ub_3}.rds and raw_libraries.tsv
# Working directory: research/R
# Rscript 59_masking/section_59i_raw_exposure.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/paired_signals.R")
source("shared/precision.R")
pseudocount <- .25                 # CPM, added to each group mean
threshold <- .5                    # log2 mutant/control, strictly greater
minimum <- 3L                      # pooled fragments per included pair
young <- c(1L,3L,4L)
older <- c(2L,5L,6L)
studies <- c("ub_6","ub_3")
np <- reticulate::import("numpy",convert=FALSE)

# 1. Holding one collection out separates selection from the evaluation
# of the chromatin increase. Age and collection day also differ, so this
# split cannot tell us which caused a change in reproducibility.
roster <- selected_pairs("ub_6","lab")
print(select(roster,run,label,condition,rep,sex,age,day))
stopifnot(all(roster$assay=="H2AK119ub_late"),all(table(roster$rep,roster$condition)==1),
  all(roster$rep %in% young == (roster$age %in% c("P50","P55"))),
  all(roster$rep %in% older == (roster$age %in% c("P60","P68"))),
  !length(intersect(roster$day[roster$rep %in% young],roster$day[roster$rep %in% older])))
for (pair in split(roster,roster$rep))
  stopifnot(nrow(unique(pair[c("sex","age","day")]))==1L)

# 2. Inspect one library in this 1 kb neighborhood. Each library
# contributes the same fraction of its genotype mean regardless of depth.
lab <- paired_frames(roster)
counts <- lab$counts[,"near","unique", ]
depth <- lab$depth[,"unique"]
cpm <- sweep(counts*1e6,2L,depth,"/")
i <- which(rowSums(counts)>=minimum*6L)[1]
print(data.frame(run=roster$run,counts=counts[i, ],depth,cpm=cpm[i, ]))
control <- roster$condition=="control"
print(log2((mean(cpm[i,!control])+pseudocount)/(mean(cpm[i,control])+pseudocount)))

# Sum in accession order. Use the original vector logarithm so that the
# binary inputs to the reweighting in 59j can also be checked exactly.
mean_cpm <- function(x) {
  total <- x[,1]
  for (j in seq_len(ncol(x))[-1]) total <- total+x[,j]
  total/ncol(x)
}
source_log2 <- function(x) array_from_file(np$log2(np$array(x)))
read_screen <- function(data,use) {
  selected <- data$roster[use, ]
  control <- selected$condition=="control"
  n <- sum(control)
  stopifnot(n>0L,n==sum(!control),all(table(selected$rep,selected$condition)==1L))
  counts <- data$counts[,"near","unique",use,drop=FALSE]
  dim(counts) <- c(dim(counts)[1],sum(use))
  cpm <- sweep(counts*1e6,2L,data$depth[use,"unique"],"/")
  before <- mean_cpm(cpm[,control,drop=FALSE])
  after <- mean_cpm(cpm[,!control,drop=FALSE])
  logc <- source_log2(before+pseudocount)
  change <- source_log2((after+pseudocount)/(before+pseudocount))
  pooled <- rowSums(counts)
  hit <- change>threshold & pooled>=minimum*n
  data.frame(logc,logFC=change,logc2=logc^2,logFC2=change^2,product=logc*change,
             count=pooled,pos=change>0,up=change>threshold,hit)
}
six_pairs <- read_screen(lab,rep(TRUE,nrow(roster)))
print(with(six_pairs,table(positive=pos,large=up,passes=hit)))

# 3. The two references use the same three pairs. The two collections
# use different pairs on the lab reference. Keep these tests separate.
libraries <- list()
for (study in studies) {
  grid <- readRDS(file.path(mask_tables,paste0("paired_",study,"_genome.rds")))
  raw <- grid[c("chrom","start")]
  for (index in paired_indices(study)) {
    sample <- selected_pairs(study,index)
    material <- paired_frames(sample)
    pairs <- sample$rep
    groups <- setNames(list(rep(TRUE,nrow(sample))),index)
    if (study=="ub_6") {
      groups$young <- pairs %in% young
      groups$older <- pairs %in% older
    } else stopifnot(setequal(pairs,c(1L,2L,6L)))
    for (name in names(groups)) {
      use <- groups[[name]]
      screen <- read_screen(material,use)
      if (index==name) {
        old <- grid[[paste0(index,"_logFC")]]
        stopifnot(all(grid[[paste0(index,"_coverage")]]==screen$count),
                  max(abs(old-screen$logFC))<1e-12,all((old>threshold)==screen$up))
      }
      names(screen) <- paste(name,names(screen),sep="_")
      raw <- cbind(raw,screen)
      libraries[[paste(study,name)]] <- data.frame(study,set=name,
          sample[use,c("index","run","rep","sex","age","day","condition")],
          denominator=material$depth[use,"unique"],row.names=NULL)
    }
  }
  print(colSums(raw[grep("_hit$",names(raw))]))
  path <- file.path(mask_tables,paste0("raw_",study,".rds"))
  saveRDS(raw,path)
  cat(nrow(raw),"H2AK119ub profiles in",path,"\n")
}
write_precise(bind_rows(libraries),file.path(mask_tables,"raw_libraries.tsv"))
