# 97_contact_discussion/section_97d05_distant_contacts.R
# Does preference for another strong H3K27me3 window fall at long range?
# Slide 11 and HTML 25. Unit is one contact ratio in each Hi-C library.
# Inputs from 39g1 and 39h2 are control signals, eligible bins and observed
# and expected contact totals per chromosome or pair of chromosomes.
# Outputs under 97_contact_discussion/tables are strong_windows.tsv,
# strong_pairs.tsv.gz, contact_libraries.tsv, allocations.tsv and distance.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d05_distant_contacts.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
setDTthreads(1L)
input <- "39_contact_reviews/tables"
tables <- "97_contact_discussion/tables"
catalog <- readRDS(file.path(input,"control_signal.rds"))
grid <- readRDS(file.path(input,"mark_grid.rds"))
threshold_percent <- .5
samples <- review_samples

# 1. Begin with complete autosomal 25 kb bins supported by all maps.
# Rank each adult control mark from high to low. Resolve a tie in its
# average rank by grid order. This screen uses no Hi-C difference.
valid <- grid[valid==TRUE,.(chrom,start,end)]
tracks <- catalog$controls[assay=="adult_me3",track]
values <- do.call(cbind,catalog$signals[tracks])[catalog$valid_rows, ,drop=FALSE]
ranks <- control_ranks(values)
stopifnot(nrow(valid)==nrow(values),all(valid$end-valid$start==25000))
selected <- cbind(valid,as.data.table(values),percentile=ranks$percent)
hubs <- selected[percentile<=threshold_percent]
hubs[,eligible_bins:=nrow(valid)]
print(hubs[order(-percentile)][1:3])
cat(nrow(hubs),"selected among",nrow(valid),"eligible windows\n")
write_precise(hubs,file.path(tables,"strong_windows.tsv"))

# 2. Enumerate all unordered strong pairs, including zero observations.
# Same-chromosome partners closer than 100 kb do not enter the comparison.
indices <- combn(seq_len(nrow(hubs)),2)
pairs <- data.table(left=indices[1, ],right=indices[2, ])
pairs[,same:=hubs$chrom[left]==hubs$chrom[right]]
pairs[,bp:=ifelse(same,abs(hubs$start[left]-hubs$start[right]),NA_real_)]
pairs[,band:=fcase(!same,"trans",bp>=3e6,"long",bp>=1e6,"middle",
                    bp>=1e5,"short",default="too close")]
print(pairs[, .N,by=band])
write_precise(pairs,file.path(tables,"strong_pairs.tsv.gz"))

# 3. Pool counts before dividing. Section 39h2 fits a separate expected
# count to each endpoint's contacts in the relevant range. For trans,
# the partner chromosome also fixes the available margin.
read_blocks <- function(id) {
  data <- fread(file.path(input,"panel_blocks",paste0(id,"_blocks.tsv.gz")))
  data[panel=="hub" & scheme=="balanced"]
}
blocks <- rbindlist(lapply(samples,read_blocks))
print(blocks[sample=="adult_ctrl_M1" & band=="trans"][1:3])
libraries <- blocks[,.(pairs=sum(n_pairs),observed=sum(observed),
     conditional=sum(conditional),uniform=sum(uniform)),by=.(sample,band)]
libraries[,age:=sub("_.*","",sample)]
libraries[,genotype:=sub("^[^_]+_([^_]+)_.*","\\1",sample)]
libraries[,ratio:=observed/conditional]
libraries[,log_ratio:=log2(ratio)]
support <- pairs[,.(size=.N),by=band]
if (!all(libraries$pairs==support$size[match(libraries$band,support$band)]))
  stop("Projected pair counts disagree with the measurements")
write_precise(libraries,file.path(tables,"contact_libraries.tsv"))

# 4. Compare geometric means within age. Each point is one library.
# With three mutants among six, any labeling has a complement of equal
# absolute difference. Enumerate all assignments for the exact test.
assignments <- combn(1:6,3)
compare_age <- function(d) {
  w <- d$log_ratio
  mutant <- d$genotype=="mut"
  stopifnot(length(w)==6,sum(mutant)==3,all(is.finite(w)))
  difference <- mean(w[mutant])-mean(w[!mutant])
  alternatives <- apply(assignments,2,function(k) mean(w[k])-mean(w[-k]))
  ref <- t.test(w[mutant],w[!mutant])
  pct <- function(v) 100*(2^v-1)
  summary <- data.table(control=2^mean(w[!mutant]),mutant=2^mean(w[mutant]),
    pct=pct(difference),pct_lo=pct(ref$conf.int[1]),pct_hi=pct(ref$conf.int[2]),
    two_sided_fraction=mean(abs(alternatives)>=abs(difference)-1e-12),
    separated=max(w[mutant])<min(w[!mutant]),controls=sum(!mutant),mutants=sum(mutant))
  draws <- data.table(assignment=seq_along(alternatives),
    samples=apply(assignments,2,function(k) paste(d$sample[k],collapse=",")),
    difference=alternatives,as_extreme=abs(alternatives)>=abs(difference)-1e-12)
  list(summary=summary,assignments=draws)
}
print(compare_age(libraries[band=="trans" & age=="P13"])$summary)
distance <- libraries[,compare_age(.SD)$summary,by=.(comparison=age,band)]
allocations <- libraries[,compare_age(.SD)$assignments,by=.(comparison=age,band)]
print(distance[band %in% c("trans","long")])
write_precise(distance,file.path(tables,"distance.tsv"))
write_precise(allocations,file.path(tables,"allocations.tsv"))
cat("Saved the window screen, all pair opportunities and library comparisons in",tables,"\n")
