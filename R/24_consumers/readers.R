# 24_consumers/readers.R
# Read literal annotations and identify candidate users of chromatin tracks.
# File classes describe the old search. They do not establish whether
# an individual biological conclusion depends on the global scale.

consumer_entries <- function(file) {
  ast <- reticulate::import("ast",convert=FALSE)
  value <- reticulate::py_to_r
  entries <- ast$parse(paste(readLines(file,warn=FALSE),collapse="\n"))
  roots <- c(R="/data2/codex/research/",L="/data2/codex/repos/",H="/data2/rs_256/hic/cool/paper/",
             BIO="/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/")
  nodes <- value(entries$body)
  candidates <- Filter(function(x) {
    if (!reticulate::py_has_attr(x,"targets")) return(FALSE)
    target <- value(x$targets)[[1L]]
    reticulate::py_has_attr(target,"id") && value(target$id)=="E"
  },nodes)
  stopifnot(length(candidates)==1L)
  rows <- value(candidates[[1L]]$value$elts)
  data.table::rbindlist(lapply(rows,function(node) {
    fields <- value(node$elts)
    stopifnot(length(fields)==10L)
    path <- fields[[2L]]
    base <- value(path$left$id)
    stopifnot(base %in% names(roots))
    data.table::data.table(owner=value(fields[[1L]]$value),file=paste0(roots[base],value(path$right$value)),
         line=value(fields[[3L]]$value),match_text=value(fields[[4L]]$value),tracks=value(fields[[5L]]$value),
         statistic=value(fields[[6L]]$value),feeds=value(fields[[7L]]$value),
         classification=value(fields[[8L]]$value),reason=value(fields[[9L]]$value),
         quantified=value(fields[[10L]]$value))
  }))
}

screened_paths <- function(lists) {
  generic <- lists$candidate_files
  in_research <- generic[startsWith(generic,"research/")]
  columns <- c(lists$astra_core_consumers,lists$track_column_users)
  files <- c(file.path("/data2/codex",c(lists$repo_candidates,in_research)),
             file.path("/data2/codex/research",sub("^[./]+","",columns)))
  sort(unique(files),method="radix")
}

# Keep the precedence of the archived classifications. A textual match on
# a normalized filename precedes checks for methylation-specific inputs.
classify_files <- function(paths,manual) {
  lab <- paste0("H2AK119ub(Ctrl|Mut|_ctrl|_mut)|H3K27ac(Ctrl|Mut|_ctrl|_mut)|",
        "H3K27me3(Ctrl|Mut|ctrl|mut|_ctrl|_mut)|ATAC(ctrl|mut)|MeCP2(Ctrl|Mut)|",
        "H3K4me3(Ctrl|Mut)|H3K27me1(Ctrl|Mut)|H3K36me3(Ctrl|Mut)|rnorm[.]bw|_norm[.]bw|",
        "genomewide_plots|HISTONE_BIGWIGS|MECP2_FILES[$](ctrl|mut)_bw|",
        "(adult|P12|P13|early)_(ub|ac|me3|atac|ring|gst|k36me2|k36me3|z|zac|zub|ctcf|k4|k27me1)_(ctrl|mut)|",
        "tracknames[(]|tracks[(][)]|get_signal[(]|lab_(adult|P12)_|",
        "_(ub|ac|me3|ring|k36me2|z|zub|zac|gst|k4|atac)(12)?_d\\b")
  other <- "(mc|hmc|CG_|CHG|CHH|methylation|noncg|ecker|RNA|PC1|rnaseq|tet_ko|GSE|external)"
  classes <- lapply(paths,function(f) {
    if (!file.exists(f)) return(data.table::data.table(file=f,disposition="missing_now",owner=NA_character_))
    s <- readLines(f,warn=FALSE,encoding="UTF-8")
    match <- function(pattern,ignore=FALSE)
      any(grepl(pattern,s,perl=TRUE,ignore.case=ignore,useBytes=TRUE))
    owner <- if (grepl("/repos/",f)) "lab" else if (grepl("ub_composition|opus_|temporal_order",f)) "Opus" else "Astra"
    d <- if (f %in% manual) "in_consumers_tsv" else
       if (grepl("/(TOBIAS|LoopBin|ALLCools)/",f)) "archival_tool" else
       if (grepl("/media_normalization/|cut-run-repo|/media_ap_tests/",f)) "normalization_producer" else
       if (tools::file_ext(f) %in% c("tsv","json","yaml","yml","txt")) "output_or_config_table" else
       if (match(lab)) "reads_lab_tracks_unlisted" else
       if (match("\\brnorm[(]") && !match("pyBigWig|import[.]bw|BigWigFile|computeMatrix")) "R_rnorm_function_only" else
       if (match("pyBigWig|import[.]bw|BigWigFile|computeMatrix|bigwig",TRUE) && match(other,TRUE))
          "methylation_or_rna_bigwig" else "no_track_values"
    data.table::data.table(file=f,disposition=d,owner=owner)
  })
  data.table::rbindlist(classes)
}

