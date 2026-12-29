# Rscript verification/rna/check_94c11_14.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
source("94_chipseeker/population.R")
keys <- list(tv_distance=c("gen","label","geometry","a","b"),
   h3k27me3_cross_age=c("gen","adult","p12","geometry","tss","category","stat"),
   claims_table=c("panel","sentence",comparison_fields,"category"),
   robustness_changes=c("alt_geometry","alt_tss","alt_chromset","stat","label","category"))
checks <- list()
for (name in names(keys)) {
  file <- paste0(name,".tsv")
  checks[[name]] <- check_chip(name,read_summary(file),read_ref(file),keys=keys[[name]],tol=1e-10)
}
d <- read_summary("combined_locations.tsv")
ref <- read_ref("fractions_coarse.tsv.gz")
ref <- subset(ref,grepl("H3K27ac",label) & category %in% c("Promoter","Intron") & cls!="all")
ref <- aggregate(k~gen+label+geometry+tss+chromset+cls+n,ref,sum)
ref$frac <- ref$k/ref$n
names(ref)[names(ref)=="cls"] <- "direction"
checks$combined <- check_chip("combined promoter and intron fractions",d,ref,c(comparison_fields,"direction"))
reported <- read_summary("resolution_summary.tsv")
stopifnot(reported$original==84L,reported$resolved==60L,reported$resolved_flip==0L)
# Track resolved reference contrasts that reverse as points, even when
# flagged as "interval now includes 0" by the historical classification.
x <- read_summary("all_alternatives.tsv")
primary <- read_ref("contrasts.tsv.gz",file.path(study,"results"))
primary <- subset(primary,gen=="B" & bins=="coarse")
a <- subset(primary,geometry=="lab_summit" & chromset=="chr1-19,X" & tss==1000)
for (stat in unique(x$stat)) {
   remaining <- x[x$stat==stat,]
   i <- match(paste(remaining$label,remaining$category),paste(a$label,a$category))
   j <- match(with(remaining,paste(label,category,alt_geometry,alt_tss,alt_chromset)),
            with(primary,paste(label,category,geometry,tss,chromset)))
   before <- a[[stat]][i]
   after <- primary[[stat]][j]
   low <- primary[[paste0(stat,"_lo")]][j]
   high <- primary[[paste0(stat,"_hi")]][j]
   initial <- a[[paste0(stat,"_lo")]][i]>0 | a[[paste0(stat,"_hi")]][i]<0
   current <- low>0 | high<0
   ref <- data.frame(lab=before,alt=after,alt_lo=low,alt_hi=high,
              resolved=initial,resolved_alt=current,point_reversal=before*after<0,
              flip=initial & current & before*after<0,lost=initial & !current)
   checks[[stat]] <- check_chip(stat,remaining,ref,tol=1e-10)
}
finish_chip(checks,"11_14")
