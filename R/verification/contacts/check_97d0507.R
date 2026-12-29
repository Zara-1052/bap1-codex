# Rscript verification/contacts/check_97d0507.R from research/R
# Apply 39i and j tolerances for sums, percent effects and Welch limits.
# All denominators, coordinates, selections, assignments and exclusions
# require exact agreement. DNA means tolerate 1e-10 point for summation.
source("verification/contacts/compare.R")
path <- "97_contact_discussion/tables"
source <- "../reviews/synthesis_contacts"
old <- file.path(source,"results")
archive <- file.path(source,"data")
read <- function(name,base=path) fread(file.path(base,name))
checks <- list()
grid <- read("grid.tsv.gz",archive)
top <- grid[hub==TRUE,.(chrom,start,end,percentile=adult_me3_percent,eligible_bins=sum(grid$valid))]
checks$top <- check_columns(read("strong_windows.tsv"),top,"strong bins",c("chrom","start","end"),
                             tolerance=2e-14,exact="eligible_bins")
all <- read("strong_pairs.tsv.gz")
stopifnot(nrow(all)==choose(nrow(top),2),all(all$left<all$right),!anyDuplicated(all,by=c("left","right")))
ref <- read("by_library.tsv",old)[panel=="hub" & scheme=="balanced" & omit=="none",
  .(sample,band,pairs=n_pairs,observed,uniform,conditional,log_ratio=preference,age,genotype)]
checks$counts <- check_columns(read("contact_libraries.tsv"),ref,"library totals",c("sample","band"),
                                 tolerance=1e-9,relative=1e-9,exact="pairs")
checks$pairs <- check_columns(all[band!="too close",.(pairs=.N),by=band],
  unique(ref[,.(band,pairs)]),"all possible pairs","band")
summary <- read("distance.tsv")
truth <- read("preference.tsv",old)[panel=="hub",!"panel"]
checks$summary <- check_columns(summary,truth,"geometric means",c("comparison","band"),
                                 tolerance=1e-9,relative=1e-9,exact="two_sided_fraction")
assignments <- read("allocations.tsv")
verified <- assignments[,{
  y <- ref[age==.BY$comparison & band==.BY$band]
  selected <- strsplit(samples,",",fixed=TRUE)
  z <- vapply(selected,function(s) {
    stopifnot(length(unique(s))==3L,all(s %in% y$sample))
    mean(y[sample %in% s,log_ratio])-mean(y[!sample %in% s,log_ratio])
  },0)
  observed <- mean(y[genotype=="mut",log_ratio])-mean(y[genotype=="ctrl",log_ratio])
  list(assignment=assignment,difference=z,as_extreme=abs(z)>=abs(observed)-1e-12)
},by=.(comparison,band)]
checks$assignments <- check_columns(assignments,verified,"allocation enumeration",
    c("comparison","band","assignment"),tolerance=1e-10)
stopifnot(all(summary$separated),all(assignments[,sum(as_extreme),by=.(comparison,band)]$V1==2))

# Compare original and BED-corrected rows separately. The latter are
# additional results on 30d and 39j inputs and have no published release.
for (version_name in c("lab","bed")) {
  original <- version_name=="lab"
  data_folder <- if(original) archive else "39_contact_reviews/tables/loop_bed"
  x <- read("adult_pc_loops.tsv.gz",data_folder)[eligible_bases==TRUE]
  expected <- x[,.(loop_id,chrom,start1,end1,start2,end2,left,right,
                   near=short,both=left_hub & right_hub,gain=direction=="up_in_mutant")]
  checks[[paste(version_name,"loops")]] <- check_columns(read("strong_loops.tsv")[version==version_name],
      expected,paste(version_name,"candidate loops"),"loop_id")
  nominations <- read("short_candidates.tsv.gz",data_folder)[selection=="P13" & panel=="both_PC",
                   .(chrom,left,right)]
  checks[[paste(version_name,"nominations")]] <- check_columns(read("early_pairs.tsv")[version==version_name],
      nominations,paste(version_name,"early short pixels"),c("chrom","left","right"))
  parent <- if(original) old else data_folder
  estimates <- read("short_loops.tsv",parent)[selection=="P13" & panel=="both_PC" &
       scheme=="balanced" & comparison=="adult",.(metric,delta_log2,pct,pct_lo,pct_hi)]
  checks[[paste(version_name,"effects")]] <- check_columns(read("short_effects.tsv")[version==version_name],
      estimates,paste(version_name,"short loop effects"),"metric",tolerance=1e-9,relative=1e-9)
}
source_members <- read("loop_membership.tsv",old)[stage=="adult" & feature=="hub"]
ref <- source_members[subset=="gain",.(stronger=valid,both_stronger=both,short_gains=both_short)]
ref[,both_top:=source_members[subset=="all",both]]
checks$members <- check_columns(read("loop_shares.tsv")[version=="lab"],ref,"loop denominators")
dna <- read("strong_DNA.tsv")
measurements <- read("strong_DNA_changes.tsv")
ref <- read("contact_dna.tsv","../investigations/discordance/results")[panel=="hub" &
                  field %in% measurements$field,!"panel"]
checks$dna <- check_columns(measurements[panel=="multimodal"],ref,"strong window DNA","field",
                              tolerance=1e-10,exact=c("n","positive"))
exclusion <- read("excluded_intervals.tsv")
gaps <- fread(file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed"),
              header=FALSE,select=1:3,col.names=c("chrom","start_excluded","end_excluded"))
stopifnot(nrow(exclusion)==1L,nrow(merge(exclusion,gaps))==1L)
missing <- dna[reason!="eligible",.(chrom,start,end,reason,exact_n,adult_T)]
write_precise(missing,"verification/contacts/97d07_excluded.tsv")
stopifnot(sum(missing$exact_n==0)==2,missing[reason=="regional mask",exact_n]==418)
for (term in ref$field) {
  y <- dna[exact_n>=10]
  score <- y[[term]]
  totals <- y[,.(sum=sum(get(term)),n=.N),by=chrom]
  omitted <- (sum(totals$sum)-totals$sum)/(sum(totals$n)-totals$n)
  estimate <- sum(totals$sum)/sum(totals$n)
  half <- 2.100922*sqrt(18/19*sum((omitted-mean(omitted))^2))
  truth <- data.table(n=nrow(y),mean=estimate,genome_lo=estimate-half,genome_hi=estimate+half)
  checks[[term]] <- check_columns(measurements[panel=="coverage" & field==term],truth,
       paste(term,"coverage-only sensitivity"),tolerance=1e-10,exact="n")
}
write_comparisons(checks,"97d0507.tsv")
