# 65_histones/03_adult/section_65p_sampled_identity.R
# Which library and fragment class best explain a peak file's height?
# Unit    One file, same-mark public library, variant and test window.
# Inputs  65o measurements, 65n sheets and alignment counts, 25e3 me3 map.
# Outputs 65_histones/03_adult/tables/{sampled_heights.tsv.gz,identity.tsv,
#         class_summary.tsv,library_checks.tsv,lab_public_map.tsv,
#         me3_crosscheck.tsv,readcount_identity.tsv}.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65p_sampled_identity.R

source("shared/precision.R")
source("65_histones/03_adult/pileup_agreement.R")
out <- "65_histones/03_adult/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
sheets <- read.delim(file.path(out,"sheets.tsv"))
read_counts <- read.delim(file.path(out,"readcount_map.tsv"))
me3 <- read.delim("25_assays/tables/routes/me3_identity.tsv")
variants <- c("all_dup","all_dedup","lt120_dup","lt120_dedup","all_dup_q30")
laboratory_variants <- variants[1:4]
data.table::setDTthreads(1L)

# 1. Do not use the read count assignments to score the random sample.
# Every same-mark library remains possible, including other dates and
# genotypes. Preserve the source order by mark, accession, file and draw.
markers <- unique(sheets$mark)
libraries <- libraries[order(match(libraries$mark,markers),libraries$run),]
runs <- setNames(lapply(file.path(out,"pileups",paste0(libraries$run,".rds")),readRDS),libraries$run)
quality <- do.call(rbind,lapply(runs,"[[","library"))
stopifnot(identical(quality$run,libraries$run),all(quality$fragments==libraries$autosomes))
write_precise(quality,file.path(out,"library_checks.tsv"))
sampled <- pileup_rows(runs,"sampled")
file_id <- function(d) paste(d$mark,d$sid,sep="_")
sheet_index <- match(file_id(sampled),file_id(sheets))
sampled <- sampled[order(match(sampled$run,libraries$run),sheet_index,sampled$score_order),]
write_precise(sampled,file.path(out,"sampled_heights.tsv.gz"))
example <- subset(sampled,mark=="H2AK119ub" & sid=="P51ctrl1" & run=="SRR37101573")
print(head(example[c("chrom","rs","re","maxsig","all_dup_reg","lt120_dup_reg")]))
print(agreement(example$maxsig,example$all_dup_reg))

# 2. Test both the high region and the full peak. The ratio's
# dispersion uses positive observed heights. Exact counts and
# the tolerance of 10% refer to the full 500-row sample.
score_library <- function(d) {
  s <- sheets[file_id(sheets)==file_id(d)[1],]
  library <- libraries[libraries$run==d$run[1],]
  stopifnot(nrow(d)==500L,nrow(s)==1L,nrow(library)==1L)
  sizes <- lapply(variants,function(variant) {
    region <- agreement(d$maxsig,d[[paste0(variant,"_reg")]])
    peak <- agreement(d$maxsig,d[[paste0(variant,"_peak")]])
    data.frame(variant,where=c("reg","peak"),rbind(region,peak))
  })
  data.frame(mark=s$mark,sid=s$sid,cond=s$cond,lab_date=s$date,peak_file=s$peak_file,
    run=library$run,public_name=library$public_name,lib_genotype=library$genotype,
    lib_date=library$date,do.call(rbind,sizes))
}
groups <- paste(sampled$run,file_id(sampled))
pair <- split(sampled,factor(groups,levels=unique(groups)))
scores <- do.call(rbind,lapply(pair,score_library))
write_precise(scores,file.path(out,"identity.tsv"))

# 3. The predeclared identity statistic is SD of log2(col5/pileup).
# Choose the best of four eligible variants for each accession,
# rank those minima, and record the gap to the runner-up. MAPQ 30
# is only a sensitivity check. Confirm identity before judging class.
assign_file <- function(key) {
  d <- scores[file_id(scores)==key,]
  region <- d[d$where=="reg" & d$variant %in% laboratory_variants,]
  best <- tapply(region$sd_log2,region$run,min,na.rm=TRUE)
  order <- sort(best)
  winner <- names(order)[1]
  gap <- order[2]-order[1]
  x <- region[region$run==winner,]
  stopifnot(identical(x$variant,laboratory_variants))
  # A single variant must win in exact matches and in dispersion,
  # with observed median ratio within 10% of unity.
  exact <- which.max(x$exact)
  precise <- which.min(x$sd_log2)
  close <- x$median_ratio[exact]>=.9 && x$median_ratio[exact]<=1.1
  decision <- if (exact==precise && close) x$variant[exact] else "unresolved"
  q30 <- subset(d,run==winner & where=="reg" & variant=="all_dup_q30")
  full <- subset(d,run==winner & where=="peak" & variant=="all_dup")
  answer <- data.frame(x[1,c("mark","sid","cond","lab_date","peak_file")],
    assigned_run=winner,assigned_public=x$public_name[1],
    date_matches=x$lib_date[1]==x$lab_date[1],genotype_matches=x$lib_genotype[1]==x$cond[1],
    identity_sd=unname(order[1]),runner_up_gap=unname(gap),n=x$n[1],verdict=decision)
  for (i in seq_len(nrow(x))) {
    answer[[paste0(x$variant[i],"_exact")]] <- x$exact[i]
    answer[[paste0(x$variant[i],"_median")]] <- x$median_ratio[i]
    answer[[paste0(x$variant[i],"_sd")]] <- x$sd_log2[i]
  }
  answer$q30_exact <- q30$exact
  answer$q30_median <- q30$median_ratio
  answer$peakwide_all_dup_exact <- full$exact
  answer
}
results <- do.call(rbind,lapply(file_id(sheets),assign_file))
print(with(results,table(mark,verdict)))
print(subset(results,mark=="H2AK119ub" & sid %in% c("P51ctrl1","P51ctrl2"),
     c(sid,assigned_public,identity_sd,runner_up_gap,verdict)))
write_precise(results,file.path(out,"class_summary.tsv"))

# 4. Compare to two independent uses of the Bowtie 2 logs. Date and
# genotype can support the call but cannot distinguish replicate pairs.
links <- results[c("mark","sid","cond","lab_date","assigned_run","assigned_public")]
links$lab_library <- sub("_aligned_reads_treat[.]stringent[.]sort_subtracted[.]bed$","",results$peak_file)
stopifnot(identical(links$lab_library,sheets$lab_library),!anyDuplicated(links$lab_library))
write_precise(links,file.path(out,"lab_public_map.tsv"))
trimethyl <- merge(subset(links,mark=="H3K27me3"),me3[c("lab_library","public_name")],
                   by="lab_library",all=TRUE)
trimethyl$agree <- trimethyl$assigned_public==trimethyl$public_name
write_precise(trimethyl,file.path(out,"me3_crosscheck.tsv"))
read_counts$auditor_assigned <- links$assigned_public[match(read_counts$lab_library,links$lab_library)]
read_counts$agrees_with_auditor <- read_counts$count_assigned==read_counts$auditor_assigned
print(with(read_counts,table(mark,agrees_with_auditor)))
write_precise(read_counts,file.path(out,"readcount_identity.tsv"))
cat("Saved",nrow(scores),"assignment tests and",nrow(results),"file decisions in",out,"\n")
