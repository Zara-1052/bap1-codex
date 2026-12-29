# 56_flanks/flank_inputs.R
# The primary support differs across technologies. Compare raw gaps
# and orientation conditional on discordance at exactly the same sites.
source("56_direction/age_pairs.R")
flank_tables <- "56_flanks/tables"
flank_studies <- c("WGBS","TAB","Li39","pilot","nano_T","nano_H","nano_M")
flank_fields <- c("offset","A","B","TM","D1","additive","residual","additive_minus_residual","A_after_bases")
flank_methods <- c("points","log2")
flank_tags <- c("dataset","depth","group","split","sample")
flank_keys <- c("dataset","depth","group","effect","method","term")
flank_panel <- function(panel,stage) {
  if (startsWith(stage,"nano")) {
    counts <- paired_calls("nano")
    total <- nano_percent(counts)
    hydroxy <- nano_percent(counts,"H")
    value <- switch(stage,nano_T=total,nano_H=hydroxy,nano_M=total-hydroxy)/100
    stopifnot(min(value,na.rm=TRUE)>= -1e-10,max(value,na.rm=TRUE)<=1+1e-10)
    value[value<0] <- 0
    value[value>1] <- 1
    return(list(rate=value,depth=counts$n,eligible=panel$nano_main))
  }
  study_animals(panel,stage)
}
# The pilot input has already been ordered by genotype then batch
# in study_animals(). A screen using adult batch 2 evaluates batch 1.
flank_mice <- function(stage,screen) {
  if (startsWith(stage,"nano")) return(c(CBM2=1L,CBM3=2L))
  if (stage!="pilot") return(setNames(1:4,as.character(1:4)))
  pair <- 3L-as.integer(substr(screen,2,2))
  i <- c(pair,pair+2L)
  setNames(i,pilot_ids[c(1,2,4,3)][i])
}

# Group by chromosome and written motif. Compute the chance of one
# modified call in independent draws, keeping the two directions apart.
flank_words <- function(code,p,chrom) {
  stopifnot(all(code %in% 0:4095),all(chrom %in% 1:19),min(p)>=0,max(p)<=1)
  forward <- p[,1]*(1-p[,2])
  reverse <- (1-p[,1])*p[,2]
  key <- (chrom-1L)*4096L+code
  values <- rowsum(cbind(n=1,forward,reverse),key,reorder=FALSE)
  stopifnot(sum(values[,"n"])==nrow(p),all(values[,1]+1e-8>=values[,2]+values[,3]),
            abs(sum(values[,2])-sum(values[,3])-sum(p[,1]-p[,2]))<1e-7)
  values
}
read_flanks <- function(stage) readRDS(file.path(flank_tables,paste0("words_",stage,".rds")))
