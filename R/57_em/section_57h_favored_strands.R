# 57_em/section_57h_favored_strands.R
# When the gap narrows in a mutant, which strand accounts for it?
# Unit: one CpG, a sequence-based orientation and a matched pair of adult pools.
# Inputs: 57a EM strand frequencies and depths, 57c design and 56a selection fields.
# Outputs: 57_em/tables/side_{targets,measurements}.rds and sides_{numerators,
# observed}.tsv.gz, sides_omitted.tsv.
# Working directory: research/R
# Rscript 57_em/section_57h_favored_strands.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/oriented_dyads.R")
data <- em_panel()
panel <- data$panel
design <- readRDS(file.path(em_tables,"design.rds"))
chrom <- match(panel$chrom,autosomes)
methods <- orient_dyads(design)
thresholds <- c(1L,3L,5L)
minimum <- 100L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Inspect the first male pair, using the other adult batch for
# selection. Select on the absolute score before assigning the sides.
# Require three calls on each strand in every pool, even the six outside
# this comparison. Display the reference orientation beside the result.
normal <- screen_sites(panel,"12")
eligible <- normal$gain & methods$strong$keep
pick <- which(eligible & data$min_depth>=3L)
one <- strand_pairs(data,"M1",pick,methods$strong$sign[pick])
i <- pick[1]
print(panel[i,1:7])
print(design[i,])
print(data$percent[i,c("ctrl_M1","mut_M1"),])
print(head(data.frame(high=one$high,other=one$low)))
cat(sum(eligible),"eligible,",length(pick),"covered,",sum(one$sign<0),"reverse favored\n")

# 2. Count the two directions and exact ties separately. A large change
# of direction at low depth can arise through sampling alone.
components <- paired_components(one,design)
counts <- em_sums(components,chrom[pick])
print(counts[1,c("n","ctrl_higher","ctrl_lower","ctrl_tied","gap_down5","gap_up5")])
raw <- gap_decomposition(counts)
print(raw[1,c("ctrl_gap","mut_gap","high_change","low_change","gap_change",
              "delta_frequency","delta_orientation")])

# 3. Vary the coverage rule, orientation, group and control assignment.
# Use the largest single chromosome to find the smallest support after
# any deletion. Keep the rows of rejected tests in the selection list.
select_targets <- function(screen) {
  masks <- screen_sites(panel,screen)
  targets <- list()
  for (depth in thresholds) for (group in names(masks)) {
    if (depth==5 && !group %in% c("gain","loss","stable","gain_KR","gain_Aclow","gain_neither_noac")) next
    for (method in names(methods)) {
      if (method %in% c("strong_TET","shift") && !group %in% c("gain","loss","stable")) next
      rule <- paste0("all",depth)
      test <- methods[[method]]
      eligible <- masks[[group]] & test$keep
      rows <- which(eligible & data$min_depth>=depth)
      lowest <- length(rows)-max(tabulate(chrom[rows],19))
      info <- data.frame(screen,group,method,rule,eligible=sum(eligible),sites=length(rows),lowest)
      targets[[paste(group,method,rule)]] <- list(info=info,rows=rows,sign=test$sign[rows])
    }
  }
  targets
}
targets <- setNames(lapply(age_screens,select_targets),age_screens)
saveRDS(targets,file.path(em_tables,"side_targets.rds"))

# 4. Retain all 19 omissions. For the unrestricted forward orientation,
# refit the continuous model as well, on the same sites in both pools.
measure_pair <- function(target,pair) {
  rows <- target$rows
  current <- strand_pairs(data,pair,rows,target$sign)
  numerators <- em_sums(paired_components(current,design),chrom[rows])
  result <- gap_decomposition(numerators)
  fit <- NULL
  if (target$info$method=="all") {
    gaps <- current$high-current$low
    y <- cbind(gaps,difference=gaps[,2]-gaps[,1])
    fit <- strand_fit(design[rows,],y,chrom[rows])
    stopifnot(max(abs(fit[,,3]-fit[,,2]+fit[,,1]))<1e-8)
  }
  list(numerator=numerators[1,],values=result,fit=fit)
}
measure_screen <- function(screen) {
  selected <- targets[[screen]]
  pairs <- paste0(c("F","M"),3L-as.integer(substr(screen,2,2)))
  skipped <- totals <- records <- estimates <- list()
  for (key in names(selected)) {
    target <- selected[[key]]
    if (target$info$lowest<minimum) {
      skipped[[key]] <- target$info
      next
    }
    for (pair in pairs) {
      z <- measure_pair(target,pair)
      label <- paste(pair,key)
      info <- data.frame(target$info,pair)
      totals[[label]] <- data.frame(info,t(z$numerator),row.names=NULL)
      records[[label]] <- data.frame(info,t(z$values[1,]),row.names=NULL)
      estimates[[label]] <- z[c("values","fit")]
    }
  }
  cat(screen,length(records),"observations,",length(skipped),"skipped selections\n")
  list(omitted=bind_rows(skipped),numerators=bind_rows(totals),observed=bind_rows(records),fits=estimates)
}
measured <- parallel::mclapply(age_screens,measure_screen,mc.cores=min(4L,workers))
names(measured) <- age_screens
bad <- which(!vapply(measured,is.list,TRUE))
if (length(bad)) stop(measured[[bad[1]]])
for (what in c("omitted","numerators","observed")) {
  x <- bind_rows(lapply(measured,"[[",what))
  ext <- if (what=="omitted") ".tsv" else ".tsv.gz"
  write_precise(x,file.path(em_tables,paste0("sides_",what,ext)))
}
saveRDS(lapply(measured,"[[","fits"),file.path(em_tables,"side_measurements.rds"))
cat("Saved selections, numerators and measurements in",em_tables,"\n")
