# 56_strand_audit/section_56sa13_reconcile_units.R
# Why does the same four-mouse change look larger in the independent pilot calculation?
# Unit: a slope difference in percentage points or log2 odds, per single-orientation SD.
# Inputs: 56sa02 sites, 56sa04 aggregate counts, 56sa05 estimates and 56pi04/08 pilot results.
# Outputs: tables/reconciliation.tsv, same_units_full.tsv and primary_matrices.rds.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa13_reconcile_units.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
groups <- load_groups()
estimates <- read.delim(file.path(strand_tables,"effects.tsv")) %>%
     filter(group=="gain",model=="joint",measurement %in% c("both","both_odds"))
pilot <- "56_pilot/tables"
primary <- read.delim(gzfile(file.path(pilot,"pilot_genotypes.tsv.gz"))) %>%
  filter(mode=="both_strands",group=="gain",response=="pilot",comparison=="all")
odds <- read.delim(gzfile(file.path(pilot,"pilot_allocation.tsv.gz"))) %>%
  filter(sample=="mutant_minus_control",group=="gain",class_name=="log2_odds",coverage=="all")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. The primary linear model adjusts for shifted A and TM, measures
# scores on the single-orientation scale and fits the screens separately.
primary_products <- function(chr) {
  d <- read_strands(chr)
  gain <- d$change>=20
  rows <- which(rep(rowSums(gain)>0,d$n))
  tile <- rep(seq_along(d$n),d$n)[rows]
  stopifnot(min(d$off[rows])>=0)
  x <- cbind(intercept=1,motifs$raw[d$code[rows]+1L,],
        shifted_A=motifs$raw[d$off[rows]+1L,"A"],shifted_TM=motifs$raw[d$off[rows]+1L,"TM"])
  totals <- array(0,c(4,2,7,8),dimnames=list(colnames(gain),c("control","mutant"),
                                 colnames(x),c(colnames(x),"response")))
  for (j in 1:4) for (arm in 1:2) {
    mouse <- 2*((j-1L)%/%2L)+arm
    m <- d$counts[rows,mouse,,"m"]
    depth <- m+d$counts[rows,mouse,,"u"]
    i <- which(gain[tile,j] & rowSums(depth>0)==2)
    gap <- 100*(m[i,1]/depth[i,1]-m[i,2]/depth[i,2])
    totals[j,arm,,] <- crossprod(x[i,],cbind(x[i,],gap))
  }
  cat(chr,length(rows),"positions in at least one gain screen\n")
  totals
}
pieces <- parallel::mclapply(autosomes,primary_products,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.array,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",pieces[[bad[1]]])
combined <- Reduce("+",pieces)
saveRDS(setNames(pieces,autosomes),file.path(strand_tables,"primary_matrices.rds"))
slope <- function(key,arm) solve(combined[key,arm,,1:7],combined[key,arm,,8])[features]
rows <- list()
for (pair in 1:2) {
  keys <- 2L*pair-c(1,0)
  pp <- sapply(keys,function(key) slope(key,2)-slope(key,1))

  # 2. Discordance models omit shifted terms. Convert natural log
  # odds to log2 and remove the extra SD used by this review.
  log2_odds <- sapply(1:2,function(j) {
    d <- groups[[paste0(pair,"_gain",j)]]
    beta <- lapply(c("c","m"),function(arm) {
      p <- colSums(d[[paste0(arm,"both10")]])
      q <- colSums(d[[paste0(arm,"both01")]])
      fit_strands(p+q,p,"joint",motifs,TRUE)
    })
    (beta[[2]]-beta[[1]])/(log(2)*motifs$scales)
  })
  for (measure in c("pp","log2_odds")) {
    points <- measure=="pp"
    tag <- paste0("pair",pair)
    previous <- if (points) primary[primary$result==tag,] else odds[odds$summary==tag,]
    field <- if (points) "metric" else "term"
    original <- previous$value[match(features,previous[[field]])]
    updated <- rowMeans(if (points) pp else log2_odds)
    own <- estimates[estimates$pair==pair & estimates$measurement==if (points) "both" else "both_odds",]
    independent <- own$estimate[match(features,own$score)]/motifs$scales
    if (!points) independent <- independent/log(2)
    # 3. Preserve both the actual unrounded comparison and the
    # difference from reading a 10- or 12-digit historical export.
    displayed <- as.numeric(sprintf(if (points) "%.10g" else "%.12g",original))
    rows[[length(rows)+1L]] <- data.frame(pair,score=features,measure,investigator=displayed,
        recreated=updated,independent_scaled=independent,error=updated-displayed,
        unrounded=original,gap=updated-original,row.names=NULL)
  }
}
results <- bind_rows(rows)
stopifnot(nrow(results)==16L,max(abs(results$gap))<1e-8)
print(results)
write_precise(results,file.path(strand_tables,"same_units_full.tsv"))
write_precise(results[1:7],file.path(strand_tables,"reconciliation.tsv"))
cat("Saved",nrow(results),"unit and specification comparisons in",strand_tables,"\n")
