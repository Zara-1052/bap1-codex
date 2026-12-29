# Rscript verification/chromatin/check_24n.R
# Direct comparison with the retained lab_trace README section 4.
# Width and calls are exact. Median concentration differences and folds
# were printed to three decimals. Percentages were printed as integers.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/diffbind"
cfg <- readRDS(file.path(out,"defaults.rds"))
stopifnot(cfg$config$AnalysisMethod=="DESeq2",cfg$config$th==.05,
          cfg$count$summits==200,cfg$count$filter==1,!cfg$count$bRemoveDuplicates,
          !cfg$normalize$background,!cfg$normalize$spikein,!cfg$normalize$offsets)
d <- fread(file.path(out,"releases.tsv"))
calls <- readRDS(file.path(out,"calls.rds"))
stopifnot(identical(d$study,names(calls)),all(round(d$sign_agreement*100)==98))
for (i in seq_len(nrow(d))) {
  x <- calls[[i]]
  y <- fread(d$path[i],header=i>3L)
  stopifnot(identical(x$seqnames,y[[1]]),all(x$start==y[[2]]),all(x$end==y[[3]]),
            all((x$call=="up")==((y[[11]]<.05)&(y[[9]]>0))),
            all((x$call=="down")==((y[[11]]<.05)&(y[[9]]<0))))
}
tests <- d[,.(study,rows,width_min,width_max,up,down)]
expected <- data.table(study=c("H2AK119ub_adult_BAP1","H2AK119ub_adult_BAP1_v2","H2AK119ub_adult_BAP1_v3",
             "H2AK119ub_K27me3only","H2AK119ub_v3_BAP1_K27me3"),
      rows=c(37228,40659,33093,13706,13692),width_min=401,width_max=401,
      up=c(6726,10068,6164,47,203),down=c(477,1632,1250,114,554))
compare_tables("24n_calls",tests,expected,"study")
stopifnot(all(round(d$median_fold[4:5],3)==-.105),
          all(round(d$median_concentration_difference[4:5],3)==c(-.247,-.202)),
          all(round(d$negative[4:5]*100)==c(72,68)))
cat(sum(d$rows),"ordered measurements rechecked. Defaults and all printed checkpoints agree.\n")
