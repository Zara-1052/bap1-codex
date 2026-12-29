# From research/R after replay_63_probes.py and replay_63_settle.py
# Rscript verification/rna/check_63rstuv.R
source("verification/rna/retention_checks.R")
probes <- "verification/rna/iterations/63_probes"
initial <- file.path(chapter,"initial")
old <- "../reviews/opus_audit/settle_ctrl3"
source_run <- "verification/rna/iterations/63_settle"
x <- read_tsv(tables,"bin_probe")
y <- read_tsv(probes,"probe")
checks <- list(probes=compare_sheet(x[names(y)],y,"initial probes"),
               examples=compare_sheet(read_tsv(tables,"bin_examples"),read_tsv(probes,"examples"),"first intervals"))
large <- c("nBasesCovered","sumData","sumSquared")
# Header integers were transported as strings. Verify exact digits even
# if a header were to exceed binary64's last consecutive integer.
for (field in large) {
  strings <- function(path) read.delim(path,colClasses="character")[[field]]
  stopifnot(identical(strings(file.path(tables,"bin_probe.tsv")),strings(file.path(probes,"probe.tsv"))))
}
k36 <- read_tsv(tables,"k36_direct")
prior <- read.table(file.path(study,"verify","v_k36me3_bw.log"),skip=1)
checks$k36 <- compare_sheet(data.frame(index=k36$index,label=k36$label,unit=round(k36$core_flankB,4),
                                      retention=round(k36$retention,3)),
     data.frame(index=prior$V1,label=prior$V2,unit=prior$V5,retention=prior$V10),"direct K36",atol=0,rtol=0)
measured <- read_tsv(initial,"fragment_coverage")
legacy <- subset(measured,version=="historical")
for (name in c("bap1_floxed_coverage","cre_marker")) {
  source <- read_tsv(source_run,name)
  checks[[paste(name,"archived")]] <- compare_sheet(legacy[names(source)],read_tsv(old,name),name)
  checks[[name]] <- compare_sheet(legacy[names(source)],source,paste("source",name))
}
metadata <- read_tsv(initial,"positive_tlen")
stopifnot(nrow(metadata)==96L,all(metadata$observed==metadata$current),
          all(metadata$positive_tlen==metadata$archived))
print(colSums(metadata[c("observed","archived")]))
# Reconcile the 63s full and collapsed recounts with full BAM and
# independent public-interval counts from earlier in the chapter.
direct <- read_tsv(tables,"observations")
lookup <- sub("^(RING1B_[0-9]+)_([0-9]+)_","\\1_i\\2_",legacy$library)
ordered <- direct[match(lookup,direct$library),]
stopifnot(identical(ordered$library,lookup))
all <- subset(measured,version=="all")
collapsed <- subset(measured,version=="collapsed")
expected <- data.frame(core=ordered$raw_core,flank=ordered$raw_Ldist+ordered$raw_prom+ordered$raw_R,
   atoh1_in=ordered$atoh1_in,atoh1_bg=ordered$atoh1_bg,insertion_in=ordered$ins_in,insertion_bg=ordered$ins_bg)
checks$all <- compare_sheet(all[names(expected)],expected,"complete template recount",atol=0,rtol=0)
checks$collapsed <- compare_sheet(collapsed[c("core","flank")],data.frame(core=ordered$core,flank=ordered$flank_A),
                                  "collapsed recount",atol=0,rtol=0)
ring <- read_tsv(initial,"ring1b_reads")
ring$q30_core_ratio <- floor(1e4*ring$q30_core_ratio)/1e4
checks$ring <- compare_sheet(ring,read.delim(file.path(old,"ring1b_bam_bap1_counts.tsv"),skip=1),
                             "samtools read counts",atol=0,rtol=0)
for (name in c("retention","pair_odds","ring1b_dedup_counts","ring1b_dedup_pair_odds")) {
  new <- read_tsv(initial,name)
  precise <- read_tsv(source_run,name)
  released <- read_tsv(old,name)
  checks[[name]] <- retention_check(new,precise,paste("unrounded",name),root_fields=c("odds_ratio","lo","hi"))
  if (grepl("odds",name)) {
    for (key in c("odds_ratio","lo","hi")) new[[key]] <- round(new[[key]],3)
  }
  if (name=="retention") new <- printed(new)
  checks[[paste(name,"release")]] <- compare_sheet(new,released,name,atol=0,rtol=0)
}
pool <- subset(read_tsv(initial,"pooled_mutants"),policy=="historical")
pool_log <- readLines(file.path(old,"retention.log"))[2:6]
pool_new <- with(pool,sprintf("%s: pooled mutant retention %.3f (core %d / flank %d; controls %d / %d)",
                              mark,pooled_retention,mut_core,mut_flank,ctrl_core,ctrl_flank))
stopifnot(identical(pool_new,pool_log))
scanned <- read_tsv(initial,"locus_counts")
effects <- read_tsv(initial,"locus_effects")
checks$scan <- compare_sheet(scanned,read_tsv(file.path(old,"locus_scan"),"bap1_locus_500bp"),"locus scan")
checks$window <- compare_sheet(effects,read_tsv(file.path(source_run,"locus_scan"),"locus_effects"),"log ratios")
lines <- readLines(file.path(old,"locus_scan","locus_scan.log"))[3:82]
rows <- strsplit(trimws(lines),"[[:space:]]+")
last <- t(vapply(rows,function(row) as.numeric(tail(row,5L)),numeric(5)))
stopifnot(all(last==round(as.matrix(effects[grep("^lr_",names(effects))]),2)))
write_checks(do.call(rbind,checks),"verification/rna/63rstuv.tsv")
