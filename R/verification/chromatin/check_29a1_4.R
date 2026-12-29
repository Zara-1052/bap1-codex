source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_polycomb/tables/legacy"
# Match the coordinate/population choices exactly, percentile arithmetic
# within 2e-14 from double quantile interpolation and decimal parsing.
# The lab signal tables store 10 and 9 significant digits respectively.
compare_tables("29a1_sources",new("source_files.tsv"),old("source_files.tsv"),"name")
compare_tables("29a1_coordinates",new("legacy_coordinates.tsv"),old("legacy_coordinates.tsv"),
               c("source","compare","bed_start_plus"))
compare_tables("29a1_genotype",new("legacy_genotype.tsv"),old("legacy_genotype.tsv"),
               c("source","pop"),c("median","q10","q90"),atol=2e-14)
d <- new("original_me3_ac.tsv.gz")
fields <- grep("^(Conc|Fold|p[.]value|FDR|adult_me3|ctrl|mut|track_fold)",names(d),value=TRUE)
compare_printed("29a2_me3ac",d,old("original_me3_ac.tsv.gz"),c("chrom","start","end"),"%.10g",fields)
e <- new("late_reference.tsv.gz")
compare_printed("29a2_late",e,old("late_reference.tsv.gz"),c("chrom","start","end"),
                "%.9g",grep("^adult_me3",names(e),value=TRUE))
corr <- new("track_correlations.tsv")
stopifnot(max(abs(corr$rho-c(.925259173520213,.781707223531464,.8047990580405838)))<2e-14,
          d[FDR<.05,sum(Fold*track_fold>0)]==1669L)
out <- "29_polycomb/tables/eligibility"
d <- new("decisions.tsv.gz")
keys <- c("landmark","chrom","row","center","start","end","source_row","held","eligible","clear4k","direction",
          "epi_ac","epi_me3","epi_me3_mut")
anchor <- as.data.table(read_parquet(file.path(retained,"ub_anchor.parquet"),keys))
compare_tables("29a3_summits",d[,..keys],anchor,"landmark")
site <- d[candidate==TRUE]
keys <- c("landmark","chrom","row","center","ncg","ac_c")
frame <- as.data.table(read_parquet(file.path(reference,"rebalance/d.parquet"),keys))
compare_tables("29a3_candidate",site[,..keys],frame,"landmark")
stopifnot(identical(site$landmark,frame$landmark))
joint <- old("joint_sites_all.tsv.gz")
stopifnot(identical(site$landmark,joint$landmark),all(joint$relative_new==site$epi_me3_mut))
# The initial R string join omitted numeric positions that printed
# in exponential notation. Check exactly which active sites this lost.
prior <- record("verification/chromatin/iterations/29a3_scientific","active_sites.tsv.gz")
keys <- record("29_polycomb/tables/methyl","rna_bin_keys.tsv")
lost <- site[!prior,on="landmark"]
stopifnot(nrow(lost)==119L,setequal(lost$landmark,keys[is.na(old_row),landmark]))
cat(nrow(lost),"formatting exclusions restored via numeric position join.\n")
out <- "29_polycomb/tables/interior"
keys <- c("chrom","definition","ensembl","tiles","nref","ncg")
g <- as.data.table(read_parquet(file.path(retained,"interior.parquet"),keys))
compare_tables("29a4_interior",new("genes.tsv.gz"),g,c("definition","ensembl"))
compare_tables("29a4_coverage",new("interior_coverage.tsv"),old("interior_coverage.tsv"),
               c("chrom","definition"))
