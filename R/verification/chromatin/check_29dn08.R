source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_dna_counts/tables"
# Reconcile the regional mismatch file against the exact full-grid
# discrepancies determined separately in chapter 01c.
changed <- new("changed_fractions.tsv.gz")
windows <- new("windows.tsv.gz")
full <- record("01_measurements/tables","fraction_mismatch.tsv.gz")
expected <- list()
for (chr in unique(full$chrom)) {
  membership <- readRDS(file.path(out,"membership",paste0(chr,".rds")))
  test <- membership$dyads[observed==TRUE & mismatch==TRUE]
  d <- full[chrom==chr & pos %in% test$pos]
  d[,depth:=num_modC+num_C]
  expected[[chr]] <- d[,.(chrom,position=pos,sample=sample_id,
     old_mc=old_milli_mc/1000,old_hmc=old_milli_hmc/1000,
     new_mc=num_mC/depth,new_hmc=num_hmC/depth,depth,
     occurrences=test$occurrences[match(pos,test$pos)])]
}
compare_tables("29dn08_mismatch",changed,rbindlist(expected),c("chrom","position","sample"),
        c("old_mc","old_hmc","new_mc","new_hmc"),1e-15)
missing <- new("uncovered.tsv")[in_windows==TRUE]
print(windows[chrom==missing$chrom & start<=missing$position & end>missing$position])
# Confirm the literal previous plotted values, rather than comparing
# a second reshaping of the R-side summaries.
measured <- new("plot_intervals.tsv")
x <- old("quant_regions_effects.tsv.gz")[mode=="equal" & group=="complete" & min_cg==10 &
          cohort=="adult" & base %in% c("mc","hmc","full")]
y <- rbind(x[,.(region,base,n,estimate,interval="DNA pools",lower=low,upper=high)],
           x[,.(region,base,n,estimate,interval="Chromosomes",lower=chr_low,upper=chr_high)])
compare_tables("29dn08_plot",measured[,.(region,base,n,estimate,interval,lower,upper)],y,
               c("region","base","interval"),c("estimate","lower","upper"),2e-9,2e-10,
               thresholds=list(estimate=0,lower=0,upper=0))
# Independently reproduce the 3,000 adult hmc draw effects from
# the archived physical side weights and regional values. Keep whole
# chromosomes paired in the genotype contrast.
x <- as.data.table(read_parquet(file.path(retained,"quant/equal.parquet")))
left <- x[side=="left" & region=="outer"]
right <- x[side=="right" & region=="outer"]
w <- old("side_weights.tsv.gz")[driver=="k36me2" & region=="outer" & model=="local" & frac==.25]
key_index <- match(left$landmark,w$landmark)
w <- w[key_index]
i <- which((w$left+w$right)>0 & left$ncg>=10L & right$ncg>=10L)
ids <- old("side_dna_samples.tsv")$sample_id
fields <- paste0("hmc_",ids)
weights <- w$left[i]-w$right[i]
effects <- 100*(as.matrix(left[i,..fields])-as.matrix(right[i,..fields]))*weights
labels <- left$chrom[i]
den <- w$left[i]+w$right[i]
draws <- readRDS(file.path(out,"flank_chromosomes.rds"))
key <- new("flank_draw_keys.tsv")[label=="equal/complete/outer/10",draw_key]
repetitions <- draws[[key]]
matrix <- matrix(0,nrow(repetitions),ncol(effects))
for (j in seq_len(nrow(repetitions))) {
  k <- repetitions[j,match(labels,colnames(repetitions))]
  matrix[j,] <- colSums(effects*k)/sum(k*den)
}
recorded <- readRDS(file.path(out,"outer_hmc_draws_pp.rds"))
stopifnot(max(abs(matrix-recorded))<2e-9)
cat("Direct comparison of",length(recorded),"pooled sample x chromosome draw effects. Max difference",
    max(abs(matrix-recorded)),"\n")
