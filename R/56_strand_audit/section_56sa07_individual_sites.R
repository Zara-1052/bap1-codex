# 56_strand_audit/section_56sa07_individual_sites.R
# Do direct site regressions and explicit read pairs recover the motif estimates?
# Unit: one gain dyad on chr1 in 3139 or 3391, or one simulated reference word.
# Inputs: 56sa02 sites, 56sa04 motif counts and 56sa05 score design.
# Outputs: tables/direct_sites.tsv, individual_checks.tsv and uniform_shifts.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa07_individual_sites.R

source("56_strand_audit/word_regression.R")
chr <- "chr1"
data <- read_strands(chr)
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
counts <- data$counts[,1:2,,]
depth <- counts[,,,"m"]+counts[,,,"u"]
rate <- counts[,,,"m"]/pmax(depth,1)
w <- rep(rowMeans(data$change[,1:2]>=20),data$n)
design <- cbind(intercept=1,motifs$x[data$code+1L,])
hist <- readRDS(word_totals(chr))[["1_gain"]]
both <- depth[,,1]>0 & depth[,,2]>0 & w>0
checks <- individuals <- list()

# 1. Fit a weighted intercept and four scores directly at sites.
# For every hundredth covered dyad enumerate all discordant pairs
# of binary observations and compare their proportion to p(1-q).
for (j in 1:2) {
  tag <- c("c","m")[j]
  i <- which(both[,j])
  diff <- 100*(rate[i,j,1]-rate[i,j,2])
  direct <- lm.wfit(design[i,],diff,w[i])$coefficients[features]
  grouped <- fit_strands(hist[,paste0(tag,"both")],hist[,paste0(tag,"bothdiff")],"joint",motifs)
  checks[[tag]] <- data.frame(population=donors[j],score=features,direct,grouped,row.names=NULL)
  individuals[[tag]] <- do.call(rbind,lapply(i[seq(1L,length(i),100L)],function(k) {
      plus <- rep(c(1,0),counts[k,j,1,])
      minus <- rep(c(1,0),counts[k,j,2,])
      enumerated <- mean(outer(plus,minus,">"))
      product <- rate[k,j,1]*(1-rate[k,j,2])
      data.frame(sample=donors[j],chrom=chr,pos=data$pos[k],enumerated,product)
  }))
}
example <- dplyr::bind_rows(individuals)
stopifnot(max(abs(example$enumerated-example$product))<1e-12)
write_precise(example,file.path(strand_tables,"direct_sites.tsv"))

# 2. At shared single-side positions, regress mutant minus control
# on scores, side (+1 or -1) and all their interactions. Twice an
# interaction coefficient is the plus slope minus the minus slope.
plus <- depth[,1,1]>0 & depth[,2,1]>0 & depth[,1,2]==0 & depth[,2,2]==0
minus <- depth[,1,2]>0 & depth[,2,2]>0 & depth[,1,1]==0 & depth[,2,1]==0
i <- which(w>0 & (plus | minus))
stopifnot(!any(plus & minus),!any(both[i,]))
side <- ifelse(plus[i],1L,2L)
effect <- 100*(rate[cbind(i,2L,side)]-rate[cbind(i,1L,side)])
terms <- cbind(design[i,],design[i,]*ifelse(plus[i],1,-1))
direct <- 2*tail(lm.wfit(terms,effect,w[i])$coefficients,4)
grouped <- fit_strands(hist[,"plus"],hist[,"plusdiff"],"joint",motifs)-
           fit_strands(hist[,"minus"],hist[,"minusdiff"],"joint",motifs)
checks$single <- data.frame(population="single",score=features,direct,grouped,row.names=NULL)
comparison <- dplyr::bind_rows(checks)
print(comparison)
stopifnot(max(abs(comparison$direct-comparison$grouped))<1e-10)
write_precise(comparison,file.path(strand_tables,"individual_checks.tsv"))

# 3. In an artificial system with a known strand log odds ratio,
# shift both baseline logits equally and keep the same gap. Every
# fitted preference term should remain unchanged under this null.
baseline <- seq(-3,3,length.out=nrow(motifs$x))
known <- c(.10,.03,-.05,.20)
simulation <- lapply(c(-1,0,1),function(shift) {
  p <- plogis(baseline+shift+as.vector(motifs$x%*%known))
  q <- plogis(baseline+shift)
  fit <- fit_strands(p*(1-q)+q*(1-p),p*(1-q),"joint",motifs,TRUE)
  data.frame(shift,score=features,known,fit,error=fit-known,row.names=NULL)
})
result <- do.call(rbind,simulation)
stopifnot(max(abs(result$error))<1e-8)
write_precise(result,file.path(strand_tables,"uniform_shifts.tsv"))
cat("Saved direct and simulated checks in",strand_tables,"\n")
