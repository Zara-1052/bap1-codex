# Rscript verification/contacts/prepare_92o_inputs.R
# Make an empty private project for a readback of the ordinary 22 and 25
# run paths after adding the coordinate option. Copy code and input tables
# only. No existing output of the tested sections enters this replay.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
destination <- Sys.getenv("BAP1_ORIGIN_TEST")
stopifnot(nzchar(destination),!dir.exists(destination))
files <- fread("verification/contacts/92o_path_updates.tsv")$script
files <- files[grepl("^(22_ubiquitin|25_assays)/",files)]
helpers <- c("shared/formats.R","shared/precision.R","20_fragments/mate_table.R",
             "22_ubiquitin/bin_annotations.R","22_ubiquitin/composition_sensitivity.R",
             "22_ubiquitin/compartment_effects.R","25_assays/date_intervals.R",
             "25_assays/excess_share.R","25_assays/spot_pairs.R",
             "23_peak_coordinates/full_peak_definition.R","92_provenance/overlay_paths.R")
inputs <- c("20_fragments/tables/local_bams.tsv",
       file.path("22_ubiquitin/tables",c("library_key.tsv","territory.tsv","variant_territory.tsv",
            "temporal/figure_panelD.tsv","temporal/element_effects.tsv.gz","temporal/activity_by_date.tsv",
            "temporal/summit_zone_effects.tsv","temporal/temporal_corrections.tsv")),
       file.path("24_scale/tables",c("lab_scale_effects.tsv","heldout/summary.tsv","trace/library_stats.tsv")),
       file.path("25_assays/tables",c("all_counts.rds","cells.tsv","territory.tsv","library_key.tsv",
            "hox_clusters.tsv","selection/me3_selection_check.tsv")),
       "27_esc/tables/composition/nonvector/contrasts.tsv",
       "../reviews/opus_audit/code_delegates_2/results/route_parity_shares.tsv")
blocks <- c(file.path("22_ubiquitin/tables",c("counts","labels","midpoints","compartment","historical/compartment")),
            "25_assays/tables/masks")
inputs <- c(inputs,unlist(lapply(blocks,function(folder) list.files(folder,recursive=TRUE,full.names=TRUE))),
            list.files("25_assays/tables/revisions","_compare[.]tsv$",full.names=TRUE))
entries <- unique(c(files,helpers,inputs))
stopifnot(all(file.exists(entries)))
for (folder in unique(dirname(entries))) dir.create(file.path(destination,folder),recursive=TRUE,showWarnings=FALSE)
stopifnot(all(file.copy(entries,file.path(destination,entries),overwrite=FALSE)))
index <- data.table(path=entries,role=ifelse(entries %in% inputs,"supplied","program"),
                    input_md5=unname(tools::md5sum(entries)))
fwrite(index,"verification/contacts/92o_replay_start.tsv",sep="\t")
cat("Staged",length(files),"numbered scripts,",length(inputs),"input files at",destination,"\n")
