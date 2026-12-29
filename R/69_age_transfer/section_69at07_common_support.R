# 69_age_transfer/section_69at07_common_support.R
# Does the M versus H contrast persist on a fixed sampling and technical support?
# Unit    A common gain CpG measured on both sides in all required channels.
# Inputs  69at01–04 gain flags, directional design, lab gaps and technical estimates.
# Outputs 69_age_transfer/tables/{coverage.tsv,recount.tsv,age_fit_details.rds}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at07_common_support.R

source("69_age_transfer/recount_models.R")
source("69_granule_dna/endpoint_counts.R")
source("shared/precision.R")
out <- "69_age_transfer/tables"
panel <- readRDS("56_direction/tables/em_panel.rds")
groups <- readRDS(file.path(out,"normal_screens.rds"))
design <- readRDS(file.path(out,"design.rds"))
lab <- readRDS(file.path(out,"evoc_pairs.rds"))
laas <- readRDS(file.path(out,"laas_channels.rds"))
chromosome <- as.integer(sub("^chr","",panel$chrom))

# 1. The primary comparison takes the union of two original draws.
# The sensitivity discards sites sampled only through the background.
# Both mate tests require coverage separately in main, R1 and R2.
# Apply the same principle when comparing the two technical lanes.
requirements <- list(combined="main",tail="main",mate=c("main","r1","r2"),
                     lane=c("main","lane1","lane2"))
designs <- rbind(
  data.frame(selection="combined",rule=rep(c("slope","strong","aligned"),each=3L),
             method="main",minimum=rep(1:3,3L)),
  data.frame(selection="tail",rule="slope",method="main",minimum=1L),
  data.frame(selection="mate",rule="slope",method=requirements$mate,minimum=1L),
  data.frame(selection="lane",rule="slope",method=requirements$lane,minimum=1L))
min_depth <- lapply(requirements,function(methods)
  Reduce(pmin,c(list(lab$depth),lapply(laas[methods],"[[","depth"))))
print(designs)
print(table(in_15pct=panel$tail,eligible=groups[["11"]]$gain & min_depth$combined>=1L))

# 2. Follow one screen before changing the predictors and observations.
# Estimate each measured channel first. Form the differences between
# chemical components and between the two age changes only afterward.
i <- which(groups[["11"]]$gain & min_depth$combined>=1L)
y <- recount_responses(laas,lab,"main","11",i)
print(head(cbind(design[i,],y)))
worked <- recount_coefficients(chromosome[i],design[i,],y,"slope")
example <- coefficient_contrasts(worked$estimate)
print(rbind(Laas=example$Laas_age[1,],evoC=example$evoC_age[1,],difference=example$age_difference[1,]))

# 3. Require enough observations after the largest chromosome deletion.
# Keep each fitted channel and set of site indices for inspection.
coverage <- estimates <- fits <- list()
for (j in seq_len(nrow(designs))) {
  plan <- designs[j,]
  support <- min_depth[[plan$selection]]>=plan$minimum
  if (plan$selection=="tail") support <- support & panel$tail
  if (plan$rule=="strong") support <- support & abs(design[,"A"])>=2
  if (plan$rule=="aligned") {
    a <- design[,"A"]
    support <- support & abs(a)>=1 & sign(a)*design[,"TM"]>=.5
  }
  results <- list()
  for (screen in audit_screens) {
    ids <- which(support & groups[[screen]]$gain)
    chr <- chromosome[ids]
    minimum <- length(ids)-max(tabulate(chr,nbins=19L))
    required <- if (plan$rule=="slope") 200L else 100L
    if (minimum<required) stop("Too few dyads for selection ",j,", screen ",screen)
    responses <- recount_responses(laas,lab,plan$method,screen,ids)
    coefficients <- recount_coefficients(chr,design[ids,],responses,plan$rule)
    effects <- coefficient_contrasts(coefficients$estimate)
    results[[screen]] <- effects
    fits[[length(fits)+1L]] <- list(ids=ids,channels=coefficients$estimate,contrasts=effects)
    coverage[[length(coverage)+1L]] <- data.frame(plan,screen,n=length(ids),
       background_only=sum(!panel$tail[ids]),min_after_omission=minimum,
       Laas=effects$Laas_age[1,"M_minus_H"],evoC=effects$evoC_age[1,"M_minus_H"],
       difference=effects$age_difference[1,"M_minus_H"],
       ordered_sha=rows_sha(ids),residual_check=coefficients$qr_error,row.names=NULL)
  }
  interval <- recount_intervals(results)
  estimates[[j]] <- data.frame(plan[rep(1,nrow(interval)),],interval,row.names=NULL)
}
assignments <- do.call(rbind,coverage)
summary <- do.call(rbind,estimates)
print(subset(summary,effect=="age_difference" & field=="M_minus_H",
             select=c(selection,rule,method,minimum,estimate,lo,hi)))
print(aggregate(n~selection+rule+method+minimum,assignments,range))
write_precise(assignments,file.path(out,"coverage.tsv"))
write_precise(summary,file.path(out,"recount.tsv"))
saveRDS(fits,file.path(out,"age_fit_details.rds"))
cat("Saved",length(fits),"screen-specific models and",nrow(summary),"age and chemical contrasts to",out,"\n")
