# Rscript verification/contacts/check_31a56.R
# Require exact calls, sides and denominators. Original 15-significant-digit
# effect transfers allow 1e-11 absolute and 5e-15 relative. Read the adult
# PC1 fields independently as text before checking their original precision.
source("verification/contacts/compare.R")
tables <- "31_panels/tables"
out <- file.path(tables,"homer")
tracks <- readRDS(file.path(out,"adult_tracks.rds"))
samples <- colnames(tracks$fixed)
annotation <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
                         "mariner_hi-c/tads/tad-pc-analysis/inputs/late/diffPC/all_PC1.txt")
reference <- fread(annotation,select=c(1:4,20:25),colClasses=list(character=20:25))
setnames(reference,c("id","chrom","start","end",samples))
target <- cbind(tracks$locations,as.data.table(matrix(sprintf("%.3f",tracks$fixed),
               ncol=6L,dimnames=list(NULL,samples))))
test <- list()
test$input <- check_columns(target,reference,"HOMER text from six bedGraphs",c("id","chrom","start","end"))
base <- readRDS(file.path(out,"paper_adult_PC1.rds"))
sensitivity <- readRDS(file.path(out,"bed_adult_PC1.rds"))
stopifnot(identical(base$id,sensitivity$id))
convert <- function(x) readBin(writeBin(as.numeric(x),raw(),size=4L),what="numeric",size=4L,n=length(x))
assigned <- as.data.table(lapply(as.data.frame(tracks$raw),function(x) round(convert(x),3)))
expected <- cbind(tracks$locations,assigned)
test$width <- check_columns(sensitivity,expected,"alternate half-open width",c("id","chrom","start","end"))
changes <- fread(file.path(out,"width_records.tsv.gz"))
summary <- changes[,.(new=sum(call_bed & !call_fixed),removed=sum(call_fixed & !call_bed)),by=autosome]
print(summary)
shared <- fread(file.path(out,"width_switches.tsv.gz"))
stopifnot(identical(shared$flip,shared$flip_bed),identical(shared$held,shared$held_bed),
          identical(shared$in_A,shared$in_A_bed))
test$switches <- check_columns(shared,readRDS("33_compartments/tables/pc1_bins.rds"),
                  "33a joint bins",keys=c("chrom","start","end"),fields=c("both","both_old","flip","held","in_A"))
labels <- fread(file.path(out,"width_tests.tsv"))[population=="homer"]
previous <- fread("31_panels/historical/archive_labels.tsv")[panel=="2E" & startsWith(QuerySet,"loops_")]
current <- fread(file.path(tables,"label_tests.tsv"))[panel=="2E" & mark=="anchors"]
families <- fread(file.path(out,"domain_labels_full.tsv"))[population=="figure"]
fields <- setdiff(names(previous),c("panel","QuerySet","TargetSet"))
ordinary <- labels[!mark %in% c("loops","anchors")]
counts <- c("n_query","n_universe","n_target_in_universe","observed")
test$mark <- check_columns(ordinary,families,"same-width TAD and mark labels",
          c("geometry","mark","QuerySet","TargetSet"),fields,tolerance=1e-11,relative=5e-15,exact=counts)
test$loop <- check_columns(labels[mark=="loops"],previous,"31e older loop queries",c("QuerySet","TargetSet"),
                            fields,tolerance=1e-11,relative=5e-15,exact=counts)
test$anchor <- check_columns(labels[mark=="anchors"],current,"31d lab anchors",c("QuerySet","TargetSet"),
                              fields,tolerance=1e-11,relative=5e-15,exact=counts)
ratios <- fread(file.path(out,"width_effects.tsv"))[population=="homer"]
states <- c("PC1_up","PC1_down")
exact <- c("hits","n","comparison_hits","comparison_n","matched_n","matched_hits")
details <- setdiff(names(ratios),c("population","method","spec","geometry","query","target"))
b <- fread(file.path(tables,"adult_alternatives.tsv"))[target %in% states]
test$effects <- check_columns(ratios[method=="by_bin"&geometry=="31g"],b,"31g chromosome estimates",
         c("spec","query","target"),details,tolerance=1e-11,relative=5e-15,exact=exact)
o <- fread(file.path(tables,"loop_associations.tsv"))[target %in% states]
o[,geometry := paste0("loop_",rule)]
test$loops <- check_columns(ratios[startsWith(geometry,"loop_")],o,"31g2 alternate loop positions",
         c("geometry","query","target"),details,tolerance=1e-11,relative=5e-15,exact=exact)
x <- fread(file.path(tables,"peak_geometry.tsv"))[target %in% states]
x[,geometry := paste(source,shape,sep="_")]
setnames(x,c("other_hits","others","other_pct"),c("comparison_hits","comparison_n","comparison_pct"))
test$peaks <- check_columns(ratios[geometry %in% x$geometry],x,"31h alternate widths and releases",
         c("geometry","query","target"),intersect(details,names(x)),tolerance=1e-11,relative=5e-15,exact=exact)
impact <- fread(file.path(out,"width_test_changes.tsv"))
effects <- fread(file.path(out,"width_effect_changes.tsv"),na.strings="NA")
stopifnot(!any(impact$sign_change | impact$test_change | impact$exact_change),
          !any(effects$sign_change | effects$interval_change | effects$matched_change,na.rm=TRUE))
print(impact[which.max(abs(delta)),.(geometry,QuerySet,TargetSet,log2OR_homer,log2OR_bed)])
print(effects[which.max(abs(delta)),.(method,spec,geometry,query,target,log2OR_homer,log2OR_bed)])
write_comparisons(test,"31a56.tsv")
