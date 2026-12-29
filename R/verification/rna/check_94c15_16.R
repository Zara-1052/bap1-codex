# Rscript verification/rna/check_94c15_16.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
stats <- file.path(verifier,Sys.getenv("INDEPENDENT_REPLAY","statistics"))
samples <- file.path(verifier,Sys.getenv("SAMPLE_REPLAY","full_draws"))
rows <- readRDS(file.path(table_dir,"workbook_rows.rds"))
checks <- raw <- list()
checks$bounds <- check_chip("window counts",read_summary("window_checks.tsv"),
        read_ref("window_checks.tsv",secondary),tol=0)
for (label in later) {
  d <- rows[[label]]
  d$lw <- log10(d$peak_width)
  ref_rows <- read_frame(file.path(stats,paste0(label,".parquet")))
  checks[[label]] <- check_chip(paste(label,"secondary inputs"),d,ref_rows)
}
a <- rows$adult_ATAC
raw$bad <- part4("ATAC original exclusion",a$flagged[a$primary],read_npy(file.path(stats,"bad.npy")))
extra <- subset(read_ref("extra_checks.tsv",secondary),check %in% c(1,2) & is.na(lo))
bounds <- read_summary("distance_bounds.tsv")
fields <- c("min_promoter","max_promoter","other_to_1999","just_outside","other_to_1000")
direct <- c(as.numeric(t(bounds[fields])),bounds$within_3000)
raw$distance <- part4("signed and absolute window bounds",direct,extra$est)
raw$promoters <- part4("wide occupancy in reviewer notes",bounds$within_3000,
                       as.numeric(sub(".* = ","",extra$note[extra$check==2])))
centres <- read_summary("centre_rules.tsv")
raw$exclusions <- part4("fixed and midpoint exclusions agree",centres$different_exclusions,rep(0,7))
draws <- readRDS(file.path(table_dir,"sampled_tests.rds"))
captured <- readRDS(file.path(samples,"sampled.rds"))
release <- read_ref("draws.tsv",file.path(verifier,"results"))
for (label in names(draws)) {
  d <- draws[[label]]$peaks
  original <- as.data.frame(captured$draws[[label]])
  checks[[paste(label,"peaks")]] <- check_chip(paste(label,"ordered draws"),d,original)
  raw[[paste(label,"first")]] <- part4(paste(label,"first replay"),d$source_row,
                                        release$source_row[release$label==label])
  raw[[paste(label,"sample FDR")]] <- part4(paste(label,"draw FDR"),d$FDR,
                 original$FDR,tol=1e-8,relative=TRUE,cut=.05)
  for (tss in windows) {
    name <- paste(label,tss)
    x <- draws[[label]][[as.character(tss)]]
    stopifnot(identical(d$row,x$row))
    relevant <- c("annotation","geneId","distanceToTSS")
    checks[[name]] <- check_chip(name,x,captured$annotations[[name]][relevant],tol=0)
  }
}
spot <- read_summary("sampled_labels.tsv")
checks$draws <- check_chip("archived sampled labels",spot,read_ref("chipseeker_spotcheck.tsv",secondary),tol=0)
log <- readLines(file.path(study,"verify/logs/rerun_chipseeker.log"))
display <- with(spot,sprintf("%s tss=%d n=%d exact=%d top=%d distance_equal=%d new_promoter=%d lab_promoter=%d",
     set,tss,n,exact,top,distance_equal,new_promoter,lab_promoter))
raw$log <- part4("archived draw details",display,grep(" tss=",log,value=TRUE))
v2 <- readRDS(file.path(table_dir,"v2_promoters.rds"))
x <- v2$peaks
names(x)[match(c("Conc_mut","Conc_ctrl","p.value"),names(x))] <- c("Conc_g1","Conc_g2","p")
checks$v2 <- check_chip("v2 peaks",x,as.data.frame(captured$v2))
for (field in c("FDR","p")) raw[[field]] <- part4(paste("v2",field),x[[field]],
                  captured$v2[[field]],tol=1e-8,relative=TRUE,cut=.05)
checks$labels <- check_chip("v2 assigned annotation",v2$annotation,captured$v2_annotation[relevant],tol=0)
checks$counts <- check_chip("archived v2 directions",read_summary("v2_promoter_counts.tsv"),
            read_ref("genA_v2_promoter_counts.tsv",secondary),tol=0)
g <- read_summary("v2_loss_odds.tsv")
odds <- with(g,sprintf("genA v2 P(down|promoter)=%d/%d  P(down|other)=%d/%d  logOR=%.3f",pd,pd+pn,od,od+on,logOR))
raw$v2 <- part4("archived v2 loss odds",odds,grep("genA v2 P",log,value=TRUE))
corr <- with(g,sprintf("genA v2 rows %d  corr(Fold, Conc_g1-Conc_g2) %.7f",input,correlation))
raw$corr <- part4("archived v2 group correlation",corr,trimws(grep("genA v2 rows",log,value=TRUE)))
finish_chip(checks,"15_16")
chip_arrays(raw,"15_16_draws")
