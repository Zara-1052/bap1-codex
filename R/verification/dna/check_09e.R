# Rscript verification/dna/check_09e.R
# The 15 fixed sets have an original review table. Require exact
# counts and 1e-11 points for unrounded group means. Check the additional
# paired intervals directly from the eight exported pool measurements.
source("verification/core/compare.R")
source("shared/precision.R")
path <- "09_endpoint_effects/tables"
read <- function(name) read_tsv(file.path(path,name))
audit <- list()
audit$fixed <- compare_tables(read("early_groups.tsv"),"../reviews/final/coordinates/early_groups.tsv",
                            "early_groups",numeric_fields=c("m","h","total"),atol=1e-11)
old <- read_tsv("08_pool_models/tables/early_screen_membership.tsv.gz")
selected <- read("restored_screen_membership.tsv.gz")
members <- c("id","panel","group","source_idx")
for (method in unique(selected$version))
  audit[[method]] <- compare_tables(subset(selected,version==method)[members],old[members],method,c("id","panel"))
update <- read("early_screen_update.tsv.gz")
stopifnot(sum(update$before)==277,all(update$after==update$before))
annotations <- list()
for (stage in c("P12","adult")) for (unit in c("genes","peaks")) {
  label <- paste(stage,unit,sep="_")
  region <- readRDS(file.path("07_regional_counts/tables",paste0(label,".rds")))
  bed <- data.table::fread(file.path("07_regional_counts/bed",paste0(label,".bed.gz")),
                       header=FALSE,data.table=FALSE)
  calls <- read(paste0(label,"_effects.tsv.gz"))
  stopifnot(nrow(region)==nrow(bed),all(region$archived==(region$min_depth_original>0)),
            all(region$eligible==(region$min_depth_corrected>0)),nrow(calls)==3*sum(region$eligible),
            !anyDuplicated(calls[c("mark","row_id")]),all(calls$q>=0 & calls$q<=1),
            all(calls$call==ifelse(calls$q<.05,sign(calls$beta),0)),
            all(is.finite(calls$effect)))
  unchanged <- subset(calls,archived & !edge_added)
  stopifnot(all(abs(unchanged$effect-unchanged$original_pp)<1e-10))
  key <- function(chr,a,b) paste(chr,a,b,sep="_")
  stopifnot(identical(sort(key(region$chrom,region$zero_based_start,region$exclusive_end)),
                      sort(key(bed$V1,bed$V2,bed$V3))))
  if (unit=="genes") {
    genes <- read_tsv("03_regions/tables/genes.tsv.gz")
    y <- genes[match(region$gene_id,genes$gene_id),]
    stopifnot(all(y$chrom==region$chrom & y$start==region$zero_based_start & y$end==region$exclusive_end))
  } else if (stage=="P12") {
    stopifnot(all(bed$V3-bed$V2==401))
  } else {
    peaks <- subset(calls,Annotation=="K119ub_Up")
    u <- subset(peaks,mark=="mc")
    v <- subset(peaks,mark=="modc")
    j <- match(u$row_id,v$row_id)
    joint <- as.data.frame(table(mc=u$call==1,modc=v$call[j]==1))
    print(joint)
    write_precise(joint,"verification/dna/09e_peak_cross.tsv")
  }
  annotations[[label]] <- data.frame(stage,unit,regions=nrow(region),eligible=sum(region$eligible),
         changed=sum(calls$archived & calls$call!=calls$original_call),added=sum(region$newly_testable))
}
write_precise(do.call(rbind,annotations),"verification/dna/09e_annotation.tsv")
results <- read("restored_screen_effects.tsv.gz")
values <- read("restored_screen_pools.tsv.gz")
for (i in seq_len(nrow(results))) {
  row <- results[i,]
  group <- values[values$version==row$version & values$panel==row$panel & values$mark==row$mark,]
  y <- if (row$group=="difference") group$level[group$group==5]-group$level[group$group==1] else
       group$level[group$group==as.integer(row$group)]
  fit <- t.test(y[5:8],y[1:4],paired=TRUE)
  stopifnot(max(abs(fit$conf.int-c(row$lo,row$hi)))<1e-11,abs(fit$estimate-row$delta)<1e-11)
  for (margin in c(.5,1,2)) {
    larger <- t.test(y[5:8],y[1:4],paired=TRUE,alternative="greater",mu= -margin)
    smaller <- t.test(y[5:8],y[1:4],paired=TRUE,alternative="less",mu=margin)
    stopifnot(abs(max(larger$p.value,smaller$p.value)-row[[paste0("inside_",margin,"_p")]])<1e-11)
  }
}
cat(nrow(results),"intervals and",3*nrow(results),"equivalence tests checked\n")
save_comparison(do.call(rbind,audit),"verification/dna/09e.tsv")
