# 29_reagents/section_29rg02_requested_sources.R
# Which requests succeeded in their original run, and which required another route?
# Unit    one identifier in one bibliographic request
# Inputs  original command records for the main study and Polycomb, review retrieval receipts
# Outputs request list with the exact query field and failure reason, plus early versus later retrieval
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg02_requested_sources.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
polycomb <- file.path(work, "retained/polycomb")
out <- "29_reagents/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
review <- file.path(work, "scratch/synthesis_mechanism")
main_logs <- c("lit_core", "lit_read", "zic_lit", "atlas_lit", "granule_atac_lit",
               "methylome_stages_lit", "postnatal_lit", "nuclear_reference_lit", "bai_lit",
               "histone_variant_literature", "long_transcription_lit", "cross_polycomb_lit",
               "ring_boundaries_lit", "acq_mechanism_papers", "acq_reciprocal_papers",
               "acq_reference_papers", "acq_reference_mapping_paper", "lit_stability",
               "lit_kinetics", "lit_dnmt_sequence", "sequence_maintenance_paper", "seq_em_evidence",
               "lit_k36", "strand_reference_papers", "strand_preprints", "atlas_ages_paper")
pc_logs <- c("papers", "papers_ids", "papers_prc", "papers_k36", "papers_structure",
             "papers_zic", "papers_k36_assays", "papers_setd2", "epitope_references",
             "conway_papers", "takei_bibliography", "takei_preprint")
review_logs <- c("retrieval", "additional", "comp", "mecp2", "n_g", "newlinks",
                 "paired", "tetset", "ub_more")

# 1. Public identifiers are on the command line, in request order. Keep
# the responses separate. In the first run the XML requests returned 503
# after finding the metadata. In other runs the search itself returned no
# record. A later success must not silently fill either kind of gap.
request_history <- function(path, collection) {
  rows <- readLines(path, warn = FALSE)
  name <- tools::file_path_sans_ext(basename(path))
  missed <- grep("^unresolved ", rows, value = TRUE)
  misses <- sub("^unresolved ([^ ]+).*", "\\1", missed)
  if (collection == "review") {
    # No argument list survived here. Completion order has no bearing on
    # eligibility. It cannot identify historical row order in these sets.
    receipt <- grep("^(unresolved |[^ ]+ [^ ]+ (PMC public full text|metadata only)$)", rows, value = TRUE)
    ids <- sub(" .*", "", sub("^unresolved ", "", receipt))
    group <- if (name == "retrieval") "added" else name
    order_type <- "receipt"
  } else {
    run <- grep("^run .*/(get_)?papers[.]py ", rows, value = TRUE)
    if (length(run) != 1) stop("Inspect command in ", path)
    args <- strsplit(trimws(sub(".*papers[.]py ", "", run)), " +")[[1]]
    group <- args[1]
    ids <- args[-1]
    order_type <- "request"
  }
  index <- match(ids, misses)
  if (anyDuplicated(ids) || !all(misses %in% ids) || !length(ids)) stop("Inspect ", path)
  issue <- ifelse(is.na(index), NA_character_,
                  ifelse(grepl("503 Server Error", missed[index]), "XML unavailable", "identifier unresolved"))
  data.table(collection, log = name, set = group, order_type, position = seq_along(ids),
             requested = ids, issue)
}

# The antibody references were chosen manually after the title screen.
# The same system of identifiers applies to other sources across studies.
pc_paths <- file.path("../investigations/polycomb/logs", paste0(pc_logs, ".log"))
antibodies <- request_history(pc_paths[pc_logs == "epitope_references"], "polycomb")
print(antibodies[, .(position, requested, issue)])
study <- rbindlist(lapply(pc_paths, request_history, collection = "polycomb"))
shared <- rbindlist(lapply(file.path("../logs", paste0(main_logs, ".log")), request_history,
                           collection = "shared"))
mechanism <- rbindlist(lapply(file.path(review, paste0(review_logs, ".log")), request_history,
                              collection = "review"))

# 2. A numeric identifier requests a MED record. A PubMed Central ID can
# only match that exact PMCID, including in the fallback plain-text query.
# DOIs are checked ignoring case, while retaining the original spelling.
requests <- rbindlist(list(study, shared, mechanism))
requests[, query := fcase(startsWith(requested, "PMC"), paste0("PMC_ID:", requested),
                          grepl("^[0-9]+$", requested), paste0("(EXT_ID:", requested, " AND SRC:MED)"),
                          startsWith(requested, "10."), paste0("DOI:", requested))]
if (anyNA(requests$query)) {
  print(requests[is.na(query)])
  stop("Unrecognized identifier")
}
requests[, fallback_if_empty := fifelse(startsWith(requested, "PMC"), requested, NA_character_)]
print(requests[!is.na(issue), .(collection, set, requested, issue)])
fwrite(requests, file.path(out, "requested_sources.tsv"), sep = "\t", na = "NA")

# 3. Revisit the nine original queries when the source of XML changed
# from Europe PMC to the public PMC archive. Three new queries were added.
first <- requests[set == "core", .(requested, original = issue)]
second <- requests[set == "resolved", .(requested, later = issue)]
retry <- merge(first, second, by = "requested", all = TRUE, sort = FALSE)
retry[, first_requested := requested %in% first$requested]
retry[, recovered := first_requested & !is.na(original) & is.na(later)]
fwrite(retry, file.path(out, "first_retry.tsv"), sep = "\t", na = "NA")
print(requests[, .(calls = uniqueN(set), requested = .N, failed = sum(!is.na(issue))), by = collection])
cat(sum(retry$recovered), "initial failures resolved. Saved query histories in", out, "\n")
