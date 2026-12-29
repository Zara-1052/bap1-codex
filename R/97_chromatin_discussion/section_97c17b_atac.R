# 97_chromatin_discussion/section_97c17b_atac.R
# What does the reported 6–8% difference in ATAC calls use as its denominator?
# Unit    One full-width ATAC peak under two counting units and four library-size conventions.
# Inputs  64b report imports, 64b2 plot and region identifications and 64l DESeq2 fits.
# Outputs 97_chromatin_discussion/tables/atac_{reports,graphics,units,changes}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c17b_atac.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "64_atac/tables"
models <- "64_atac/read_models"
reports <- readRDS(file.path(folder,"reports.rds"))
titles <- read.delim(file.path(folder,"plot_titles.tsv"))
membership <- read.delim(file.path(folder,"artifact_membership.tsv.gz"))
size_rules <- c("idxstats_mapped","q15_all","q15_proper","as_run_guess")
threshold <- .05

# 1. The manuscript and plots point to different runs. Start with
# the full-width report and the separate summit series. Which list
# traces to the actual heatmap coordinates and plot titles?
report_counts <- function(id) {
  x <- reports[[id]]
  called <- is.finite(x$FDR) & x$FDR<threshold
  data.frame(run=id,rows=nrow(x),width_401=sum(x$width==401),
     sig=sum(called),up=sum(called & x$Fold>0),down=sum(called & x$Fold<0))
}
totals <- bind_rows(lapply(c("full","summit"),report_counts))
heatmaps <- membership %>% filter(endsWith(artifact,".gz"),!duplicated) %>%
  group_by(artifact) %>% summarise(rows=n(),
     from_summit=sum(summit_up | summit_down),from_appended=sum(appended_up | appended_down),.groups="drop")
graphics <- bind_rows(heatmaps,titles %>% transmute(artifact=plot,rows=displayed,
   summit_match=displayed==totals$sig[totals$run=="summit"],full_match=displayed==totals$sig[totals$run=="full"]))
print(totals)
print(graphics)
write_precise(totals,file.path(out,"atac_reports.tsv"))
write_precise(graphics,file.path(out,"atac_graphics.tsv"))

# 2. Compare calls over the full region family. Reads and paired
# fragments use the same design and size factors, with dispersion
# and multiple testing fitted separately. The two coordinate
# versions preserve and then correct the BED start interpretation.
calls <- function(fit) {
  y <- fit$values
  stopifnot(identical(fit$rows,paste0("r",reports$full$rid)))
  selected <- is.finite(y$padj) & y$padj<threshold
  data.frame(selected=selected,up=selected & y$log2FoldChange>0,
     down=selected & y$log2FoldChange<0)
}
unit_pair <- function(version,rule) {
  path <- function(unit) file.path(models,version,paste0(rule,"_",unit,"_all.rds"))
  read_model <- readRDS(path("reads"))
  fragment_model <- readRDS(path("frags"))
  stopifnot(identical(read_model$design,fragment_model$design),
            identical(read_model$factors,fragment_model$factors))
  a <- calls(read_model)
  b <- calls(fragment_model)
  data.frame(version=version,libsize=rule,rows=nrow(a),
     reads=sum(a$selected),frags=sum(b$selected),reads_up=sum(a$up),reads_down=sum(a$down),
     frags_up=sum(b$up),frags_down=sum(b$down),
     both=sum(a$selected & b$selected),only_reads=sum(a$selected & !b$selected),
     only_fragments=sum(!a$selected & b$selected),
     opposite=sum((a$up & b$down) | (a$down & b$up)))
}
print(unit_pair("reported","q15_all"))
units <- bind_rows(lapply(c("reported","bed"),function(version) {
  bind_rows(lapply(size_rules,function(rule) unit_pair(version,rule)))
}))
stopifnot(all(units$reads==units$both+units$only_reads),
          all(units$frags==units$both+units$only_fragments))
write_precise(units,file.path(out,"atac_units.tsv"))

# 3. The verifier asked how many MORE calls read counting gives
# relative to fragments. The slide asked how many FEWER calls
# fragment counting gives relative to reads.
changes <- units %>% transmute(version,libsize,reads,frags,
    more_with_reads=100*(reads-frags)/frags,fewer_with_fragments=100*(reads-frags)/reads)
print(changes)
write_precise(changes,file.path(out,"atac_changes.tsv"))
cat("Saved measured call counts and both percentage definitions in",out,"\n")

