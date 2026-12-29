# Rscript verification/external/check_45u2_46ab2.R
# Both releases give exact identities for the summit and the selected
# calls. Compare the binary numerical values directly before rounding.
# No tolerance on counts, signs, repeat distances or treatment differences.
suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("verification/core/compare.R")
data.table::setDTthreads(1L)

# A one-to-many expansion is expected across control assignments.
stopifnot(any(grepl("multiple columns",readLines("../logs/acq_summits.log"))))
old <- "../investigations/acquisition/results"
original <- read_parquet(file.path(old,"ring_early_only.parquet"))
x <- read_tsv("45_acquisition/historical/summit_units.tsv.gz")
expect <- transmute(original,row,chrom,center,early,late,group,held_batch=3-late,
       difference_pp=DNA,repeat_distance_bp=DNA_repeat,down5,both_positive,joint)
keys <- c("group","early","late")
address <- c("row",keys)
stopifnot(!anyDuplicated(x[address]),!anyDuplicated(expect[address]))
evidence <- list(sites=compare_tables(x,expect,"units",address))
totals <- read_tsv("45_acquisition/historical/summit_counts.tsv")
published <- read_tsv(file.path(old,"summit_groups.tsv")) %>% filter(subset=="all")
evidence$totals <- compare_tables(totals,published[names(totals)],"decisions",keys)

# The updated run printed the exact constant-row totals per mark.
# Use the old tested IDs and model rows to identify their memberships,
# then check the mark-specific decisions. The 46ab verification checks rates.
failed <- readLines("../logs/ring_contribution.log")
complete <- readLines("../logs/ring_full_peaks.log")
stopifnot(any(grepl("isfinite",failed)),any(grepl("AssertionError",failed)),
          "summits with full tests 39070 of 39098" %in% failed,
          "summits with full tests 39070 of 39098" %in% complete)
roster <- read_parquet(file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                "retained/ring_dna/properties.parquet")) %>% filter(panel=="ub")
peaks <- read_tsv("../investigations/counts/results/adult_peaks_records.tsv.gz")
fits <- read_tsv("../investigations/counts/results/peaks_sex_batch_models.tsv.gz")
original_peaks <- read_tsv("../results/core/ub.tsv.gz")
address <- c("chrom","start","end")
written <- original_peaks %>% mutate(row=row_number()-1L,start=start+1L) %>%
    select(row,center,all_of(address)) %>%
    inner_join(select(peaks,all_of(address),source_idx),by=address,relationship="one-to-one")
members <- select(roster,row,chrom,center,direction,ring_direction)
tested <- inner_join(members,written,by=c("row","chrom","center"),relationship="one-to-one")
lost <- anti_join(members,written,by=c("row","chrom","center"))
stopifnot(nrow(tested)==39070,nrow(members)==39098)
absent <- read_tsv("46_ring_dna/historical/missing_full_tests.tsv")
evidence$lost <- compare_tables(absent,lost,"missing","row")
keep <- filter(fits,method=="edgeR",mark %in% c("mc","hmc","modc")) %>%
    select(source_idx,mark,delta,beta,q)
model_rows <- inner_join(tested,keep,by="source_idx",relationship="one-to-many")
constants <- filter(model_rows,is.na(beta))
observed <- read_tsv("46_ring_dna/historical/constant_peaks.tsv")
stopifnot(all(observed$missing_beta),all(is.na(observed$product)),all(observed$signed_call==0))
evidence$fixed <- compare_tables(observed[names(constants)],constants,"constants",c("mark","row"))
for (m in unique(constants$mark))
   stopifnot(paste(m,"constant rows at q=1",sum(constants$mark==m)) %in% complete)
summaries <- model_rows %>% group_by(mark,direction) %>%
    summarise(peaks=n(),unestimable=sum(is.na(beta)),loss=sum(q<.05 & beta<0,na.rm=TRUE),
              no_call=sum(q>=.05),gain=sum(q<.05 & beta>0,na.rm=TRUE),.groups="drop")
calculated <- read_tsv("46_ring_dna/historical/constant_summary.tsv")
stopifnot(!any(calculated$changed_among_estimable!=0))
evidence$summary <- compare_tables(calculated[names(summaries)],summaries,"constant_calls",c("mark","direction"))
save_comparison(bind_rows(evidence),"verification/external/45u2_46ab2.tsv")
