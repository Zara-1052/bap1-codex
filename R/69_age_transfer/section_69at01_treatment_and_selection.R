# 69_age_transfer/section_69at01_treatment_and_selection.R
# Which preparations and normal-gain screens enter the age comparison?
# Unit    A technical lane for provenance, a sampled dyad for selection.
# Inputs  69gd01–02, GSE329502 SOFT, original receipts, 56a targets, 57b control levels.
# Outputs 69_age_transfer/tables/{age_lanes.tsv,normal_screens.rds,screen_counts.tsv}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at01_treatment_and_selection.R

source("shared/geo_records.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
tables <- "69_granule_dna/tables"
out <- "69_age_transfer/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
runs <- read.delim(file.path(tables,"runs.tsv"))
assays <- read.delim(file.path(tables,"raw_inputs_all.tsv"))
blocks <- read.delim(file.path(tables,"all_ranges.tsv"))
files <- read.delim(file.path(tables,"metadata.tsv"))
path <- file.path(work,"downloads/granule_dna/GSE329502.soft")
panel <- readRDS("56_direction/tables/em_panel.rds")
labels <- read.delim("57_em/tables/reference_labels.tsv.gz")
requested <- read.delim("58_evoc/request/sites.tsv.gz")
cutoff <- 20
screens <- c("11","12","21","22")

# 1. Re-read sample metadata, ignoring the downstream 5hmC titles.
# One preparation per age was split into two chemical reactions.
# P7 and P21 describe different enrichment methods.
stopifnot(file_sha(path)==files$sha256[files$file==basename(path)])
records <- geo_samples(path)
stopifnot(length(records)==4L,nrow(blocks)==155L,!anyDuplicated(blocks),!anyDuplicated(assays[names(blocks)]))
ledger <- merge(assays,blocks,by=names(blocks),all=TRUE)
stopifnot(nrow(ledger)==nrow(assays),nrow(ledger)==nrow(blocks),!anyNA(ledger))
lanes <- list()
for (gsm in names(records)) {
  fields <- records[[gsm]]
  source <- geo_values(fields,"characteristics_ch1")
  treatment <- sub("^treatment: ","",source[startsWith(source,"treatment: ")])
  age <- sub("^age: ","",source[startsWith(source,"age: ")])
  channel <- c("bisulfite-only"="BS","oxidation+bisulfite"="OxBS")[[treatment]]
  evidence <- paste(geo_values(fields,"extract_protocol_ch1"),collapse=" ")
  required <- c("P5-P7","P21 mice","anti-NeuN","anti-NeuroD1","two parallel reactions for each biological sample",
                "0.25 ng lambda phage DNA","150 bp paired-end reads")
  stopifnot(all(vapply(required,grepl,TRUE,x=evidence,fixed=TRUE)))
  candidates <- runs[runs$gsm==gsm,]
  stopifnot(nrow(candidates)==2L,all(candidates$stage==age),all(candidates$channel==channel),
            all(candidates$treatment==treatment),all(candidates$read_count==candidates$spots),
            all(candidates$base_count==302*candidates$spots))
  for (run in candidates$run) {
    rows <- ledger[ledger$run==run,]
    rows <- rows[order(rows$first),]
    stopifnot(all(rows$stage==age),all(rows$chemical==channel),all(rows$sample==gsm),
              all(rows$first==c(1L,head(rows$last,-1L)+1L)),all(rows$pairs==rows$last-rows$first+1L),
              tail(rows$last,1L)==runs$spots[runs$run==run])
    for (i in seq_len(nrow(rows))) {
      receipt <- file.path(work,"retained/granule_dna/blocks",run,sprintf("%.0f",rows$first[i]),"receipt.json")
      doc <- jsonlite::read_json(receipt)
      stopifnot(file_sha(receipt)==rows$receipt[i],doc$spec$run==run,doc$spec$first==rows$first[i],
                doc$spec$last==rows$last[i],sum(unlist(doc$events))==rows$events[i])
    }
    lanes[[run]] <- data.frame(gsm,age,channel,treatment,run,blocks=nrow(rows),pairs=sum(rows$pairs),
                               events=sum(rows$events),protocol_bp=150L,observed_cycles=runs$cycles[runs$run==run])
  }
}
lanes <- do.call(rbind,lanes)
print(lanes)
print(colSums(lanes[c("blocks","pairs","events")]))
write_precise(lanes,file.path(out,"age_lanes.tsv"))

# 2. Recover all control decisions, including sites sampled via the
# general background alone. The early digit selects the P12 suffix.
# The late digit selects the batch supplying adult control levels.
stopifnot(identical(panel$chrom,requested$chrom),identical(labels$chrom,requested$chrom),
          all(panel$pos0==requested$base-1L),all(labels$base==requested$base),
          all(panel$tail==labels$tail),all(panel$background==labels$background))
screen_values <- list()
coverage <- list()
for (screen in screens) {
  early <- as.integer(substr(screen,1L,1L))
  batch <- as.integer(substr(screen,2L,2L))
  total <- function(offset) labels[[paste0("total",offset)]]
  p12 <- (total(early-1L)+total(early+1L))/2
  adult <- (total(batch+7L)+total(batch+9L))/2
  gain <- labels$wide & adult-p12>=cutoff
  wrong <- which(gain!=panel[[paste0("gain",screen)]])
  if (length(wrong)) {
    print(labels[wrong[1],])
    stop("Unresolved gain assignment at ",screen)
  }
  screen_values[[screen]] <- data.frame(p12,adult,change=adult-p12,gain)
  coverage[[screen]] <- data.frame(screen,selected=sum(gain),tail=sum(gain & panel$tail),
      background_only=sum(gain & !panel$tail),both_draws=sum(gain & panel$tail & panel$background))
}
screen_counts <- do.call(rbind,coverage)
print(screen_counts)
write_precise(screen_counts,file.path(out,"screen_counts.tsv"))
saveRDS(screen_values,file.path(out,"normal_screens.rds"))
cat("Saved selection and lane provenance in",out,"\n")
