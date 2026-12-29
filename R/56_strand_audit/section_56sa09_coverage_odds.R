# 56_strand_audit/section_56sa09_coverage_odds.R
# Could differences in strand recovery mimic a change in strand modification?
# Unit: the change in a natural-log odds slope per SD of score difference.
# Inputs: 56sa04 coverage and discordance counts, 56sa05 score design.
# Outputs: tables/coverage.tsv, support.tsv and coverage_omissions.tsv.gz.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa09_coverage_odds.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/word_regression.R")
data <- load_groups()
motifs <- readRDS(file.path(strand_tables,"motif_design.rds"))
analyses <- c("odds_coverage","odds_missing","odds_mod")

# 1. Plus coverage is half of the sum and difference of the two
# indicators. To condition on only one strand being seen, remove
# each paired site from the plus count and twice from total coverage.
coverage_arm <- function(d,id,outcome) {
  w <- d[[paste0(id,"strand")]]
  y <- (w+d[[paste0(id,"asym")]])/2
  if (outcome=="odds_missing") {
    y <- y-d[[paste0(id,"both")]]
    w <- w-2*d[[paste0(id,"both")]]
  }
  if (outcome=="odds_mod") {
    y <- d[[paste0(id,"both10")]]
    w <- y+d[[paste0(id,"both01")]]
  }
  stopifnot(min(y,w-y)>= -1e-6)
  list(w=w,y=y)
}

# 2. The modification and coverage outcomes have different risk
# sets. Examine their signs side by side, without subtracting one
# as a presumed measurement correction for the other.
coverage <- support <- omitted <- list()
for (group in c("gain","matched","loss")) for (pair in 1:2) {
  d <- data[[paste(pair,group,sep="_")]]
  for (model in c("joint","A","bases")) for (outcome in analyses) {
    control <- refit_arm(coverage_arm(d,"c",outcome),model,motifs,TRUE)
    mutant <- refit_arm(coverage_arm(d,"m",outcome),model,motifs,TRUE)
    for (term in definitions[[model]]) {
      contrast <- mutant[,term]-control[,term]
      id <- data.frame(pair,group,model,term,outcome)
      coverage[[length(coverage)+1L]] <- data.frame(id,control=control[1,term],mutant=mutant[1,term],
                                                   genomic_summary(contrast))
      omitted[[length(omitted)+1L]] <- data.frame(id,as.list(contrast),check.names=FALSE)
    }
  }
  for (sample in c("c","m")) {
    field <- function(name) sum(d[[paste0(sample,name)]])
    paired <- field("both")
    support[[length(support)+1L]] <- data.frame(pair,group,sample,
       support=sum(d$grid),both=paired,pct=100*paired/sum(d$grid),one_each=field("one"),
       mean_mod=field("bothtotal")/paired,discord=(field("both10")+field("both01"))/paired,
       shared_plus=sum(d$plus),shared_minus=sum(d$minus))
  }
}
estimates <- bind_rows(coverage)
sizes <- bind_rows(support)
print(filter(estimates,group=="gain",model=="joint",term=="A"))
print(filter(sizes,group=="gain"))
write_precise(estimates,file.path(strand_tables,"coverage.tsv"))
write_precise(sizes,file.path(strand_tables,"support.tsv"))
write_precise(bind_rows(omitted),file.path(strand_tables,"coverage_omissions.tsv.gz"))
cat("Saved",nrow(estimates),"log odds contrasts in",strand_tables,"\n")
