# 56_strand_audit/section_56sa10_ordinal_maintenance.R
# Does a coarse DNMT1 score leave unmodeled differences that look like DNMT3A?
# Unit: one directional coefficient per pair and alternative encoding of maintenance.
# Inputs: 53a registered DNMT1 workbook, 56sa04 gain sums and 56sa05 score design.
# Outputs: tables/ordinal.tsv, maintenance_designs.tsv and ordinal_ranks.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa10_ordinal_maintenance.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
files <- read.delim("53_sequence/tables/dnmt1_tables.tsv")
workbook <- files[endsWith(files$name,"xlsx"),]
path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/sequence",workbook$name)
stopifnot(nrow(workbook)==1L,file_sha(path)==workbook$sha256)
data <- load_groups()

# 1. Recover the first-appearance order of the five categories in
# sheet 6c. The row position is a separate, finer sensitivity score.
raw <- readxl::read_excel(path,sheet="6c",range="A4:B259",col_names=c("site","bucket"))
raw$site <- gsub(" ","",raw$site,fixed=TRUE)
stopifnot(nrow(raw)==256L,!anyDuplicated(raw$site),length(unique(raw$bucket))==5)
index <- match(substr(motifs$words,2,7),raw$site)
category <- match(raw$bucket,unique(raw$bucket))[index]-1L
rev <- motifs$opposite
gap <- category-category[rev]
row_gap <- index-index[rev]
stopifnot(max(abs(gap/population_sd(gap)-motifs$x[,"D1"]))<1e-10)
cat("Correlation between row-order and ordinal differences",cor(gap,row_gap),"\n")
choice <- 5L*category+category[rev]
design <- data.frame(word=motifs$words,sequence=raw$site[index],row=index,bucket=raw$bucket[index],
       category,reverse_category=category[rev],joint=choice,ordinal=gap,row_order=row_gap)
write_precise(design,file.path(strand_tables,"maintenance_designs.tsv"))

# 2. Give the observed ordered category pairs their own intercepts.
# Omit code zero. Empty or dependent nuisance columns can drop out of
# the QR basis, but the intercept and A must both remain estimable.
base <- motifs$x[,1:3]
groups <- diag(25)[choice+1,-1]
alternative <- list(ordinal=motifs$x,row_order=cbind(base,row_gap/population_sd(row_gap)),
                    groups=cbind(base,groups),groups_bases=cbind(base,groups,motifs$positions))
fit_A <- function(d,arm) {
  design <- cbind(intercept=1,d)
  w <- jack_totals(arm$w)
  y <- jack_totals(arm$y)
  do.call(rbind,lapply(1:20,function(i) {
    observed <- w[i,]>0
    root <- sqrt(w[i,observed])
    x <- design[observed,]*root
    response <- y[i,observed]/root
    fit <- lm.fit(x,response,tol=1e-10)
    nuisance <- qr(x[,-(1:2),drop=FALSE],tol=1e-10)$rank
    if (fit$rank!=nuisance+2L || is.na(fit$coefficients[2])) stop("Non-estimable A at ",rownames(w)[i])
    data.frame(omit=rownames(w)[i],terms=ncol(x),rank=fit$rank,occupied=sum(observed),
          slope=unname(100*fit$coefficients[2]))
  }))
}

# 3. Compare the same two-strand and disjoint single-strand estimates
# across encodings, preserving joint deletions before averaging.
rows <- ranks <- list()
for (label in names(alternative)) for (kind in c("both","single")) {
  estimates <- list()
  for (pair in 1:2) {
    arms <- strand_arms(data[[paste0(pair,"_gain")]],kind)
    first <- fit_A(alternative[[label]],arms[[1]])
    second <- fit_A(alternative[[label]],arms[[2]])
    estimates[[as.character(pair)]] <- second$slope-first$slope
    ranks[[length(ranks)+1L]] <- data.frame(design=label,kind,pair,
             side=rep(c("first","second"),each=20),rbind(first,second))
  }
  estimates$mean <- (estimates[[1]]+estimates[[2]])/2
  for (pair in names(estimates)) rows[[length(rows)+1L]] <- data.frame(design=label,pair,kind,
                                         genomic_summary(estimates[[pair]]))
}
results <- bind_rows(rows)
print(filter(results,pair=="mean"))
write_precise(results,file.path(strand_tables,"ordinal.tsv"))
write_precise(bind_rows(ranks),file.path(strand_tables,"ordinal_ranks.tsv"))
cat("Saved",nrow(results),"DNMT1 coding comparisons in",strand_tables,"\n")
