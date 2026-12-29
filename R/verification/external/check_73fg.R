# Rscript verification/external/check_73fg.R
# Exact event, category, count, support and block comparisons.
# Allow 2e-12 points for ratios, scaling and decimal transport.
source("verification/core/compare.R")
source("73_prefix_comparisons/read_windows.R")
source("69_strand_index/prefix_records.R")
source("69_strand_index/whole_library.R")
data.table::setDTthreads(1L)
original <- "../investigations/tet_reference/results"
streams <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
replay <- "verification/external/iterations/73"
results <- list()
for (run in pc_runs) {
  obs <- quality_events(run)
  ref <- prefix_records(file.path(streams,paste0(run,".qual")),quality=TRUE)
  if (run %in% pc_runs[1:4]) results[[run]] <- compare_tables(obs,ref,paste(run,"64-base events"))
  flags <- readRDS(file.path(prefix_tables,paste0(run,"_first.rds")))
  expected <- read_parquet(file.path(replay,paste0(run,"_first.parquet")))
  expected$selected <- ref$phred>=20
  results[[paste(run,"first")]] <- compare_tables(flags,expected,paste(run,"first and Q20"))
}
for (measure in c("impact","cycles")) {
  file <- paste0("quality_",measure)
  fresh <- read_tsv(file.path(prefix_tables,paste0(file,".tsv")))
  key <- if (measure=="impact") c("run","label","group","window","dedup") else c("run","offset","y")
  rates <- if (measure=="impact") c("p_C_all","p_C_Q20","retain_C","retain_T","shift_pp") else "mean"
  for (suffix in c("_WT1","")) {
    sub <- if (suffix=="_WT1") fresh[fresh$run %in% pc_runs[1:4], ] else fresh
    name <- paste0(file,suffix)
    results[[name]] <- compare_tables(sub,file.path(original,paste0(name,".tsv")),name,key,rates,2e-12)
  }
}
blocks <- subset(read_tsv(file.path(original,"q20_blocks.tsv")),mate==1L)
data <- data.frame(run=blocks$run,assay=ifelse(blocks$run=="SRR13665300","TKO BS","TKO OxBS"),
       block=blocks$block,order_pct=(blocks$block+.5)*100/16,early=blocks$block<4L,
       C=100*blocks$retainC,T=100*blocks$retainT,all_pct=100*blocks$all,after_pct=100*blocks$q20,
       shift_pp=blocks$shift_pp,n=blocks$n,n20=blocks$n20)
stopifnot(all(data$C>=45 & data$C<=101 & data$T>=45 & data$T<=101),
          all(data$shift_pp>= -14 & data$shift_pp<=1),all(data$order_pct>0 & data$order_pct<100))
results$plot <- compare_tables(file.path(prefix_tables,"quality_plot.tsv"),data,"quality figure",
            c("run","block"),c("C","T","all_pct","after_pct","shift_pp"),2e-12)
save_comparison(do.call(rbind,results),"verification/external/73fg.tsv")
