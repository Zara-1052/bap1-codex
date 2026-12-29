# Rscript verification/core/history/earlier_columns.R
# Locate the failed checks at the boundary between measurement and analysis.
# The historical trials stopped. Compare subsequent observations, preserving
# exact identities and decisions. The last comparison uses a six-decimal log
# with an absolute rounding limit of 0.00000051 percentage points.
# Run from research/R in mariner_env.
source("shared/precision.R")
source("verification/core/compare.R")
out <- "verification/core/history"
data.table::setDTthreads(1L)
failed_on <- function(log,text) {
  lines <- readLines(file.path("../logs",paste0(log,".log")),warn=FALSE)
  if (!any(grepl(text,lines,fixed=TRUE))) stop(log," no record of ",text)
  stopifnot(any(grepl("exit 1 at",lines,fixed=TRUE)))
}
checks <- list()

# 1. Failures before model estimation. Use exact observed numerators
# and denominators. Replicate the first chromosome of the trial that
# compared original fraction support with a later adult count release.
failed_on("wgbs_first","ctrl_3139")
wgbs <- read_tsv("01_measurements/tables/wgbs_qc.tsv")
first <- subset(wgbs,chrom=="chr1" & sample_id=="ctrl_3139")
fraction <- 1-first$omitted/first$n
stopifnot(nrow(first)==1L,fraction==0.9989960000759942)
failed_on("adult_exact_export","np.int64(11)")
masks <- read_tsv("01_measurements/tables/comparisons_by_chr.tsv")
initial <- subset(masks,chrom=="chr1" & sample_id=="evoC-Bap1-ctrl-F")
stopifnot(nrow(initial)==1L,initial$new_only+initial$old_only==11L,
    all(masks$n_new==masks$n_both+masks$new_only),all(masks$n_old==masks$n_both+masks$old_only))
print(initial[c("sample_id","chrom","n_old","n_new","old_only","new_only")])
write_precise(initial,file.path(out,"adult_first_support.tsv"))

# 2. Require dictionary identity by contig name and sequence. A check
# by row number compared different contigs before testing their MD5.
failed_on("mask_dictionary","seq.references[len(rows)]")
key <- read_tsv("04_reference/tables/dictionary.tsv")
lab <- key$chrom[order(key$lab_order)]
key$by_order <- lab[key$dictionary_order+1]
key$same_order <- key$by_order==key$chrom
stopifnot(setequal(lab,key$chrom),all(key$match),any(!key$same_order))
print(head(key[!key$same_order,c("chrom","by_order","match")]))
write_precise(key,file.path(out,"contig_order.tsv"))

# All 20 library records for an empty window should be missing as
# percentages. Zero observed and zero possible does not mean zero percent.
failed_on("coverage_figure","n.min()>0")
data <- read_tsv("05_support/tables/locus_plot.tsv.gz")
empty <- subset(data,ref==0)
address <- c("gene","chrom","start","end")
bins <- unique(empty[address])
stopifnot(nrow(bins)>0L,all(is.na(empty$pct)),all(empty$observed==0),
    all(data$ref[is.na(data$pct)]==0),!anyDuplicated(empty[c(address,"sample")]))
for (gene in unique(data$gene)) {
   n <- sum(bins$gene==gene)
   observed <- paste(gene,"bins lacking reference CpGs",n)
   stopifnot(observed %in% readLines("../logs/coverage_figure_mask.log"))
}
print(bins)
write_precise(empty,file.path(out,"no_reference_cpg.tsv"))

# 3. The lineage panel asked for n. Its two count columns are n1
# and n0, and only the first is a marker count in this one-set test.
failed_on("lineage_figure","zip(LABELS,h.n)")
plot <- read_tsv("42_lineage/tables/figure_center.tsv")
labels <- unique(plot[c("first","n1","n0")])
stopifnot(!"n" %in% names(plot),nrow(labels)==6L,!anyDuplicated(labels$first),
          all(labels$n1>0),all(labels$n0==0))
reference <- read_tsv("../investigations/lineage/results/evoc_effects.tsv.gz")
for(k in seq_len(nrow(labels))) {
  row <- reference[reference$subset=="primary" & reference$zone=="core" & reference$age=="adult" &
             reference$first==labels$first[k] & reference$second=="none" & reference$mark=="sum",]
  stopifnot(nrow(row)==1L,labels$n1[k]==row$n1)
}
write_precise(labels,file.path(out,"lineage_labels.tsv"))

# The age plot prefix test asks whether control begins with ctrl.
# Keep both visits to each displayed pool in each arm.
failed_on("acq_age_plot","sample.condition.startswith(genotype)")
lib <- read_tsv("45_acquisition/tables/libraries.tsv")
fits <- read_tsv("45_acquisition/tables/calibrated_splits.tsv")
fits <- fits[fits$model=="quadratic" & fits$match=="fine" & fits$arm %in% c("gain","loss"),]
visit <- do.call(rbind,lapply(c("P12","adult"),function(age) {
  id <- if(age=="P12") fits$test_early else fits$test_adult
  index <- c(id,id+4L)+1L
  data.frame(arm=fits$arm,age,offset=index-1L,genotype=rep(c("ctrl","mut"),each=nrow(fits)),
             sample=lib$sample_id[index],condition=lib$condition[index],stage=lib$stage[index])
}))
visit$initial <- with(visit,age==stage & startsWith(condition,genotype))
visit$revised <- with(visit,age==stage & condition==ifelse(genotype=="ctrl","control","mutant"))
points <- read_tsv("45_acquisition/tables/age_figure_pools.tsv")
key <- c("arm","sample","genotype","stage")
visits <- aggregate(rep(1L,nrow(visit)),visit[key],sum)
stopifnot(all(visits$x==2),all(visit$revised),identical(visit$initial,visit$genotype=="mut"))
checks$plot <- compare_tables(visits[key],points[key],"age_display",key)
print(table(visit$condition,visit$initial))
write_precise(visit,file.path(out,"plot_pool_labels.tsv"))

# 4. Check the 48 interleaved chemistry fields whose names were
# missing in the first four-arm sensitivity analysis. Keep the order
# of the 16 pools independent of the stored column order.
four_log <- readLines("../investigations/four_dna/logs/effects.log")
stopifnot(any(grepl("NameError: name 'COLS' is not defined",four_log,fixed=TRUE)))
columns <- as.vector(outer(c("T","M","H"),0:15,paste0))
measurements <- readRDS("48_inside_genes/tables/four_dna.rds")
rows <- subset(measurements,scope=="flank" & n>0 & !cre & !artifact & !gap)
stopifnot(!anyDuplicated(rows$landmark),all(is.finite(as.matrix(rows[columns]))))
cells <- data.frame(column=columns,index=0:47,offset=rep(0:15,each=3),
                    sample=rep(lib$sample_id,each=3),fraction=rep(c("total","5mCG","5hmCG"),16))
stopifnot(all(cells$offset==lib$offset[match(cells$sample,lib$sample_id)]))
write_precise(cells,file.path(out,"flank_columns.tsv"))
effects <- read_tsv("49_four_dna/tables/effects.tsv.gz")
reported <- read_tsv("../investigations/four_dna/results/effects.tsv.gz")
key <- c("analysis","sites","typed","band","contrast","form","stage")
x <- effects[effects$method=="flank",key]
y <- reported[reported$method=="flank",key]
stopifnot(nrow(x)>0L,!anyDuplicated(x))
checks$flank <- compare_tables(x,y,"flank",key)
print(table(x$analysis))

# 5. Base R keeps Python's True and False as strings. Recreate
# the failing expression before checking every translated flag.
failed_on("em_reconstruct","target & d$wide")
old <- read.delim("../investigations/em_strands/results/reference_labels.tsv.gz",check.names=FALSE)
now <- read_tsv("57_em/tables/reference_labels.tsv.gz")
target <- old$tail==1 & (old$total9+old$total11-old$total0-old$total2)/2>=20
failure <- tryCatch(target & old$wide,error=conditionMessage)
stopifnot(is.character(old$wide),setequal(old$wide,c("True","False")),
          length(failure)==1L,grepl("operations are possible only",failure,fixed=TRUE))
converted <- toupper(old$wide)=="TRUE"
stopifnot(identical(converted,now$wide),identical(old$chrom,now$chrom),all(old$base==now$base))
cat(failure,"\n")
mask <- data.frame(group=c("all","screen 12"),n=c(nrow(old),sum(target)),
    wide=c(sum(converted),sum(converted & target)),outside=c(sum(!converted),sum(!converted & target)))
write_precise(mask,file.path(out,"em_labels.tsv"))
print(mask)

# 6. An earlier pairs run finished the two chemistry comparisons
# before He7 was added. Its first ten intervals and eight pair counts
# can be checked directly without recovering the old program bytes.
logs <- readLines("../reviews/match_audit/pairs.log")
early <- logs[seq_len(which(logs=="exit_code=0")[1]-1L)]
numbers <- grep("^(chemistry|with_gc_n) ",early,value=TRUE)
sizes <- read.table(text=numbers[grepl("pairs in",numbers,fixed=TRUE)],stringsAsFactors=FALSE)
want <- data.frame(mode=sizes$V1,screen=10*sizes$V2+sizes$V3,pairs=sizes$V4)
actual <- read_tsv("55_regulatory/audit/pair_checks.tsv")
k <- c("mode","screen")
checks$counts <- compare_tables(actual[actual$mode!="with_He7",names(want)],want,"early_pairs",k)
printed <- read.table(text=numbers[!grepl("pairs in",numbers,fixed=TRUE)],
          col.names=c("mode","measure","estimate","lo","hi"),stringsAsFactors=FALSE)
actual <- read_tsv("55_regulatory/audit/pair_results.tsv")
chosen <- actual[actual$mode!="with_He7" & actual$measure %in% printed$measure,names(printed)]
stopifnot(nrow(printed)==10L,nrow(want)==8L)
checks$earlier <- compare_tables(chosen,printed,"earlier_effects",c("mode","measure"),
                                    c("estimate","lo","hi"),atol=5.1e-7)
write_precise(printed,file.path(out,"first_pair_intervals.tsv"))
save_comparison(do.call(rbind,checks),file.path(out,"earlier_columns.tsv"))
