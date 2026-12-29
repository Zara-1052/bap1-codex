# Rscript verification/rna/check_65_cross_lab.R (mariner_env).
# Direct laboratory tables and conditional inclusion. Compare the unrounded
# row data before reproducing the formatting in the saved summaries.
source("verification/rna/crossmark_checks.R")
rows <- read_cross("lab_rows.tsv.gz")
candidates <- read_cross("candidate_rows.tsv.gz")
summary <- read_cross("lab_summary.tsv")
direction <- read_cross("lab_directions.tsv")
summary <- round65(summary,"up_over_down",3)
summary <- round65(summary,c("frac_up_all","median_fold"),4)
direction <- round65(direction,c("frac_fold_pos","median_fold","frac_dconc_pos",
                                 "median_dconc","median_fold_minus_dconc"),4)
check(summary,read_cross("lab_tables_summary.tsv",audit),"lab table summaries","table")
check(direction,read_cross("lab_table_summary_verify.tsv",review),"review directions",c("table","scope"))
bulk <- direction[direction$table %in% panels$analysis[1:4],]
bulk$scope[bulk$scope=="auto"] <- "autosomes"
bulk$frac_Fold_pos <- bulk$frac_fold_pos
bulk$median_Fold <- bulk$median_fold
bulk$median_dConc <- bulk$median_dconc
bulk$frac_dConc_pos <- bulk$frac_dconc_pos
expected <- read_cross("lab_table_bulk.tsv",audit)
check(bulk[names(expected)],expected,"audit bulk statistics",c("table","scope"))
co <- read_cross("lab_colocation.tsv")
check(round65(co,"pct",2),read_cross("colocalization_verify.tsv",review),"co-location all and autosomes",
      c("other","direction","scope","ac_class"))
for (name in panels$analysis) {
  expected <- rows65(paste0(name,"_lab"))
  d <- rows[rows$analysis==name,]
  d$seqnames <- d$chr
  d$p.value <- d$p
  d$plus1 <- d$plus_one
  d$start0 <- !is.na(d$candidate)
  # No directional information in the strand field, for all six tables.
  stopifnot(all(expected$strand=="*"))
  expected$strand <- NULL
  check(d[names(expected)],expected,paste(name,"full laboratory report"),hits="FDR",signed=c("dConc","Fold"))
  expected <- rows65(paste0(name,"_candidates"))
  b <- candidates[candidates$analysis==name,]
  b$w <- b$width_bed
  b$bl <- b$blacklisted
  check(b[names(expected)],expected,paste(name,"all candidate memberships"))
}
b <- read_cross("regions.tsv.gz")
merges <- read_cross("merged_controls.tsv")
for (k in unique(b$set)) for (gap in 0:1) {
  expected <- rows65(paste0(k,"_merge",gap))
  observed <- b[b$set==k,names(expected)]
  check(sort65(observed,c("chrom","start")),expected,paste(k,"gap",gap))
  obs <- merges[merges$set==k & merges$gap==gap,c("n","canonical")]
  check(obs,data.frame(n=nrow(expected),canonical=sum(!grepl("_|chrM",expected$chrom))),
        paste(k,"gap retained",gap))
}

# Inline exploratory display. Source log kept only rounded drop widths,
# signs, and eight most frequent contigs. The full memberships were
# checked above. Compare all displayed entries, including widths.
raw <- readLines(file.path(study,"logs/dropped_rows.log"))
drop <- read_cross("dropped_summary.tsv")
chr <- read_cross("dropped_chromosomes.tsv")
for (name in panels$analysis) {
  i <- grep(paste0("^",name," dropped "),raw)
  text <- raw[i+0:5]
  numbers <- function(x) as.numeric(regmatches(x,gregexpr("-?[0-9]+([.][0-9]+)?",x))[[1]])
  d <- drop[drop$analysis==name,]
  counts <- sub("^[^{]*","",text[1])
  ref <- unlist(jsonlite::fromJSON(chartr("'","\u0022",counts)))
  z <- chr[chr$analysis==name,]
  stopifnot(all(z$Freq[match(names(ref),z$chrom)]==ref))
  check(data.frame(width=round(as.numeric(d[1,c("w_min","w25","w50","w75","w90","w_max","min_kept")]))),
        data.frame(width=numbers(text[2])),paste(name,"rounded BED widths"))
  obs <- c(d$short_kept,d$long_dropped,d$duplicate_keys,d$sign_conflict,round(d$max_conflict,3),
           d$significant,round(d$median_gap,4),round(d$correlation,4))
  expected <- c(numbers(text[3])[c(2,4)],numbers(text[4]),numbers(text[5])[c(1,2,4)],numbers(text[6]))
  check(data.frame(statistic=obs),data.frame(statistic=expected),paste(name,"early log"))
}

# All candidate maxima, ranks and thresholds from the two source fits.
filter <- subset(read_cross("filter_rows.tsv.gz"),coordinate=="lab")
expected <- read_cross("K27me3_inK27ac_filter_check.tsv.gz",audit)
check(filter[names(expected)],expected,"audit filter")
for (key in c("filter_q15","filter_q0")) {
  expected <- rows65(key)
  check(filter[names(expected)],expected,key)
}
limits <- subset(read_cross("filter_limits.tsv"),coordinate=="lab")
check(limits[c("flag_dropped","flag_kept")],
      data.frame(flag_dropped=c(0,134,138,21,with(rows65("filter_q0"),sum(!in_lab & max_norm_q0<1.5)),145),
                 flag_kept=c(0,3,598,0,53,612)),"filter_and_labstats and pca_and_filter logs")
distribution <- subset(read_cross("filter_distribution.tsv"),coordinate=="lab" & !kept & field=="max_norm_q0")
check(data.frame(norm=round(as.numeric(distribution[1,c("min","p50","p90","max")]),3)),
      data.frame(norm=c(.633,1.571,1.641,19.97)),"log distribution of dropped depths")
report_cross("lab")
