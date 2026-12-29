# 69_age_transfer/section_69at09_reported_quantities.R
# Which depth, support and contrast underlie each numerical summary?
# Unit    A reported estimate, interval limit, technical extreme or count.
# Inputs  69gd02, 69gd10–16 and 69at01–08 tables.
# Outputs 69_age_transfer/tables/reported_quantities.tsv.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at09_reported_quantities.R

source("shared/precision.R")
source("69_age_transfer/display_values.R")
tables <- "69_granule_dna/tables"
out <- "69_age_transfer/tables"
technical <- c("r1","r2","lane1","lane2","earliest","latest","short","long","high_quality","last_copy")
read_stage <- function(phase) {
  folder <- file.path(tables,phase)
  rows <- lapply(c("main",technical),function(k) {
    read.delim(file.path(folder,paste0(k,".tsv.gz")),colClasses=c(assay="character"))
  })
  list(estimates=do.call(rbind,rows),support=read.delim(file.path(folder,"main_coverage.tsv.gz")),
       neighbors=read.delim(file.path(folder,"neighbors.tsv.gz")))
}
prefix <- read_stage("first_three")
full <- read_stage("all")
lanes <- read.delim(file.path(out,"age_lanes.tsv"))
short <- read.delim(file.path(tables,"raw_inputs_first_three.tsv"))
age <- read.delim(file.path(tables,"shared_ages.tsv"))
audit <- read.delim(file.path(out,"recount.tsv"))
coverage <- read.delim(file.path(out,"coverage.tsv"))
thresholds <- subset(read.delim(file.path(out,"oxidation_sensitivity.tsv")),version=="12_digits")

# 1. Prefix and full gap estimates have different denominators. The
# opening sentence gives the magnitudes of an increase and a decrease.
increase <- age_rows(full,"gain")$value[3]
decrease <- -age_rows(full,"loss")$value[3]
initial <- list(statement("prefix",4,c(spots=sum(lanes$pairs),increase=increase,decrease=decrease)),
                statement("prefix",8,c(million_pairs=sum(short$pairs)/1e6)))
completed <- list(statement("complete",4,c(increase=increase,decrease=decrease)),
                  statement("complete",6,c(million_pairs=sum(short$pairs)/1e6)),
                  statement("complete",14,c(pairs=sum(lanes$pairs),blocks=sum(lanes$blocks),
                                             events=sum(lanes$events))))
groups <- c("gain","loss","gain_minus_loss")
for (i in seq_along(groups)) {
  initial[[length(initial)+1L]] <- statement("prefix",19L+i,gap_row(prefix,groups[i]))
  completed[[length(completed)+1L]] <- statement("complete",19L+i,gap_row(full,groups[i]))
}
initial$score <- statement("prefix",24,slope_row(prefix,prefix=TRUE))
initial$technical <- statement("prefix",28,c(
  technical_range(prefix,technical[1:9],"gain","score"),
  interval("lane1 gap",age_rows(prefix,"gain_minus_loss",mode="lane1")[3,]),
  interval("lane2 gap",age_rows(prefix,"gain_minus_loss",mode="lane2")[3,])))
initial$merged <- statement("prefix",29,c(
  setNames(merged_values(prefix,"gain")[1:2],c("P7 total","P21 total")),
  KR=merged_values(prefix,"gain_KR")[3],Ac=merged_values(prefix,"gain_Aclow")[3],
  KR_sites=stage_support(prefix,"gain_KR","merged","any")[1],
  Ac_sites=stage_support(prefix,"gain_Aclow","merged","any")[1],
  setNames(merged_values(prefix,"gain",endpoint="vs_Methbase")[1:2],c("P7 minus Methbase","P21 minus Methbase"))))
initial$neighbors <- statement("prefix",30,c(P7_lower= -neighbor_tm(prefix,"P7_H")$value,
  P21_higher=neighbor_tm(prefix,"P21_H")$value,interval("change",neighbor_tm(prefix,"development_H"))))

# 2. Recover ranges over all ten technical variants. The H change is
# fitted using signed site-level differences. Round only after fitting.
alternative <- technical_range(full,technical,"gain_minus_loss","aligned")
completed$technical <- statement("complete",24,c(
  interval("prefix change",age_rows(prefix,"gain_minus_loss")[3,]),
  interval("depth three",age_rows(full,"gain_minus_loss",coverage="paired3")[3,]),
  alternative[c("lane1","lane2","r1","r2")],range_pair("technical gap",alternative)))
completed$score <- statement("complete",26,c(slope_row(full),
  TM_loss=age_rows(full,"loss","score",term="TM")$value[3],
  TM_gain=age_rows(full,"gain","score",term="TM")$value[3],
  shift_gain=age_rows(full,"gain","score",term="shiftA")$value[3],
  shift_loss=age_rows(full,"loss","score",term="shiftA")$value[3]))
completed$chemistry <- statement("complete",30,c(
  range_pair("aligned common sites",stage_support(full,"gain","aligned","same1")),
  T_gap=age_rows(full,"gain",coverage="same1")$value[3],
  interval("M gap",age_rows(full,"gain",assay="M",coverage="same1")[3,]),
  interval("H gap",age_rows(full,"gain",assay="H",coverage="same1")[3,]),
  range_pair("common sites",stage_support(full,"gain","score","same1")),
  T_slope=age_rows(full,"gain","score","T","same1")$value[3],
  M_slope=age_rows(full,"gain","score","M","same1")$value[3],
  H_slope=age_rows(full,"gain","score","H","same1")$value[3],
  range_pair("M slope",technical_range(full,technical,"gain","score","M","same1")),
  range_pair("H slope",technical_range(full,technical,"gain","score","H","same1"))))

# 3. Recompute both sets of chemical contribution rows on identical
# CpGs. The primary and independent audit paths have different units
# of aggregation before fitting, but use the same age contrast.
common <- subset(age,group=="gain" & minimum==1L & rule=="slope")
combined <- subset(audit,selection=="combined" & minimum==1L & rule=="slope")
counts <- subset(coverage,selection=="combined" & minimum==1L & rule=="slope")
completed$shared <- statement("complete",32,range_pair("common gain sites",counts$n))
review <- list(statement("review",10,range_pair("common gain sites",counts$n)))
effects <- c("Laas_age","evoC_age","age_difference")
for (i in seq_along(effects)) {
  completed[[length(completed)+1L]] <- statement("complete",35L+i,chemical_row(common,effects[i]))
  review[[length(review)+1L]] <- statement("review",13L+i,chemical_row(combined,effects[i]))
}
difference <- subset(age,group=="gain" & rule=="slope" & effect=="age_difference" & field=="M_minus_H")
completed$depth <- statement("complete",40,c(
  interval("two calls",difference[difference$minimum==2L,]),
  interval("three calls",difference[difference$minimum==3L,]),
  fewest=difference$n_min[difference$minimum==3L],
  mutant=common$estimate[common$effect=="adult_effect" & common$field=="T"]))
rechecked <- nrow(subset(audit,selection=="combined"))
background <- range_pair("background only",counts$background_only)
same <- subset(audit,effect=="age_difference" & field=="M_minus_H")
tail_change <- interval("tail draw",same[same$selection=="tail",])
completed$review <- statement("complete",42,c(fits=rechecked,background,tail_change,
                                              bias=thresholds$oxbs_bias_points_per_sd[1]))

# 4. The neighbor calculation has one vote per window. The merged
# estimates below give one vote per CpG. Neither uses individual mice
# as a resampling unit.
completed$neighbors <- statement("complete",48,c(
  interval("P7 H",neighbor_tm(full,"P7_H")),interval("P21 H",neighbor_tm(full,"P21_H")),
  interval("H change",neighbor_tm(full,"development_H")),prefix=neighbor_tm(prefix,"development_H")$value,
  loss=neighbor_tm(full,"development_H",group="loss")$value,
  gain=neighbor_tm(full,"development_H",group="gain")$value,
  paired=neighbor_tm(full,"development_H","paired1")$value,
  depth_three=neighbor_tm(full,"development_H","dyad3")$value))
completed$merged <- statement("complete",52,c(
  range_pair("KR sites",stage_support(full,"gain_KR","merged","any")),
  range_pair("Ac sites",stage_support(full,"gain_Aclow","merged","any")),
  KR_T=merged_values(full,"gain_KR")[3],KR_H=merged_values(full,"gain_KR","H")[3],
  Ac_T=merged_values(full,"gain_Aclow")[3],Ac_H=merged_values(full,"gain_Aclow","H")[3],
  setNames(merged_values(full,"gain",endpoint="vs_Methbase")[1:2],c("P7 minus Methbase","P21 minus Methbase"))))
completed$negative <- statement("complete",53,
  setNames(merged_values(full,"gain","H","negative")[1:2],c("P7 percent negative","P21 percent negative")))
lambda <- subset(read.delim(file.path(tables,"control_by_assay.tsv")),context=="CG" & strand=="both")
control <- function(assay,age) {
  rows <- lambda[lambda$age==age & lambda$chem==assay,]
  stopifnot(rows$pct[rows$rule=="R2"]>rows$pct[rows$rule=="R1"])
  setNames(unlist(rows[rows$rule=="both",c("retained","calls","pct")],use.names=FALSE),
           paste(assay,age,c("retained","calls","percent")))
}
completed$lambda <- statement("complete",54,c(control("BS","P7"),control("BS","P21"),
                                            control("OxBS","P7"),control("OxBS","P21")))

# 5. For the audit comparisons use the coverage on both mates or both
# lanes. The threshold values depend on explicit bias models in 69at08.
review$fits <- statement("review",20,c(common=rechecked))
review$tail <- statement("review",22,c(background,range_pair("tail sites",coverage$n[coverage$selection=="tail"]),
                                       tail_change))
review$lanes <- statement("review",26,c(blocks=sum(lanes$blocks),spots=sum(lanes$pairs),events=sum(lanes$events)))
chr18 <- readRDS(file.path(out,"chr18_counts.rds"))
probes <- read.delim(file.path(out,"probes.tsv"))
review$orientation <- statement("review",27,c(checked=sum(probes$checked),calls=sum(chr18$counts),
                                              sites=length(chr18$pos)))
review$technical <- statement("review",28,c(
  range_pair("common mates",coverage$n[coverage$selection=="mate"]),
  interval("R1",same[same$method=="r1",]),interval("R2",same[same$method=="r2",]),
  range_pair("common lanes",coverage$n[coverage$selection=="lane"]),
  interval("L1",same[same$method=="lane1",]),interval("L2",same[same$method=="lane2",])))
review$lambda <- statement("review",29,c(control("OxBS","P21")[1:2],control("OxBS","P7")[1:2],
    setNames(thresholds$oxbs_bias_points_per_sd,paste("bias",thresholds$question)),
    setNames(thresholds$fraction_remaining,paste("fraction",thresholds$question))))
review$index <- statement("review",48,c(interval("main",subset(combined,
    field=="M_minus_H" & effect=="age_difference")),tail_change[1]))
numbers <- do.call(rbind,c(initial,completed,review))
print(numbers[numbers$document=="complete" & numbers$line==30,])
write_precise(numbers,file.path(out,"reported_quantities.tsv"))
cat("Saved",nrow(numbers),"unrounded quantities for the two reports and the review in",out,"\n")
