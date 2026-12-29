# From research/R run   Rscript verification/rna/check_19_impact.R
# Paired comparison of the two independently calculated branches. Archive
# thresholds and exact-input replay checks remain separate in 19e,g,hi.
source("verification/rna/check_table.R")
previous <- "verification/rna/iterations/19d_supplied"
current <- "19_long_genes/tables"
v <- "verification/rna"
checks <- list()
detail <- list()
for (tag in c("lab100","lab25")) {
  file <- paste0(tag,"_genes.tsv.gz")
  now <- read_check(file.path(current,file))
  old <- read_check(file.path(previous,file))
  stopifnot(identical(names(now),names(old)),identical(now$gid,old$gid))
  name <- paste0(tag,"_genes_unrounded.rds")
  x <- readRDS(file.path(current,name))
  y <- readRDS(file.path(previous,name))
  for (field in names(now)) {
    a <- now[[field]]
    b <- old[[field]]
    stopifnot(identical(is.na(a),is.na(b)))
    i <- which(a != b)
    if (!length(i)) next
    detail[[length(detail)+1L]] <- data.frame(tag,gid = now$gid[i],gene = now$name[i],main = now$main[i],field,
      supplied = y[[field]][i],connected = x[[field]][i],raw_difference = x[[field]][i]-y[[field]][i],
      supplied_printed = b[i],connected_printed = a[i],display_difference = as.numeric(a[i])-as.numeric(b[i]),
      display_outside = abs(as.numeric(a[i])-as.numeric(b[i])) > 1e-12+1e-12*abs(as.numeric(b[i])),
      sign_changed = sign(as.numeric(a[i])) != sign(as.numeric(b[i])))
  }
}
detail <- do.call(rbind,detail)
readr::write_tsv(detail,file.path(v,"19e_display_differences.tsv"),num_threads = 1)
stopifnot(all(abs(detail$raw_difference) <= 1e-12+1e-12*abs(detail$supplied)),!any(detail$sign_changed))
print(table(detail$tag,detail$display_outside))

# Scan all paired exports in the affected R sections, including the
# actual ten-digit values re-read by downstream analyses. Record numerical
# and directional changes even for differences inside the comparison bound.
compare_folder <- function(before,after,pattern,label) {
  files <- list.files(before,pattern = pattern)
  records <- list()
  for (file in files) {
    path1 <- file.path(before,file)
    path2 <- file.path(after,file)
    same <- digest::digest(file = path1,algo = "sha256") == digest::digest(file = path2,algo = "sha256")
    if (same) {
      records[[length(records)+1L]] <- data.frame(chapter = label,file,byte_equal = TRUE,field = NA_character_,
        changed = 0L,max_abs = 0,worst_row = NA_integer_,sign_changed = 0L,threshold_changed = 0L)
      next
    }
    a <- read_check(path1)
    b <- read_check(path2)
    stopifnot(identical(names(a),names(b)),nrow(a) == nrow(b))
    for (field in names(a)) {
      old <- a[[field]]
      new <- b[[field]]
      stopifnot(identical(is.na(old),is.na(new)))
      idx <- which(old != new)
      if (!length(idx)) next
      x <- as.numeric(old[idx])
      y <- as.numeric(new[idx])
      if (anyNA(c(x,y))) stop(file," discrete change in ",field," row ",idx[1])
      delta <- abs(y-x)
      switches <- if (field %in% c("q","padj","FDR")) sum((x < .05) != (y < .05)) else 0L
      records[[length(records)+1L]] <- data.frame(chapter = label,file,byte_equal = FALSE,field,
             changed = length(idx),max_abs = max(delta),worst_row = idx[which.max(delta)],
             sign_changed = sum(sign(x) != sign(y)),threshold_changed = switches)
    }
  }
  do.call(rbind,records)
}
tables <- rbind(compare_folder(previous,current,"^(lab100|lab25|public_|resolution_|neighbor_|component_).*\\.tsv(\\.gz)?$","19"),
  compare_folder(file.path(previous,"16"),"16_external_rna/tables","\\.tsv(\\.gz)?$","16"),
  compare_folder(file.path(previous,"17"),"17_introns/tables","^gradient_.*\\.tsv(\\.gz)?$","17"))
readr::write_tsv(tables,file.path(v,"19_connected_exports.tsv"),num_threads = 1)
print(head(tables[order(-tables$max_abs), ],10))
print(subset(tables,sign_changed > 0 | threshold_changed > 0))
# Same observations at the component branch means there is no numerical
# change to propagate into 19m2–o. Check the R objects themselves.
for (name in c("component_genes_unrounded.rds","component_inputs.rds")) {
  stopifnot(identical(readRDS(file.path(previous,name)),readRDS(file.path(current,name))))
}
# All original published comparisons remain visible, including failures.
summaries <- list()
for (tag in c("19e","19g","19hi")) {
  checks <- read.delim(file.path(v,paste0(tag,".tsv")))
  repeated <- read.delim(file.path(v,paste0(tag,"_connected.tsv")))
  earlier <- read.delim(file.path(previous,paste0(tag,".tsv")))
  stopifnot(all(earlier$pass),all(repeated$pass),identical(checks$field,repeated$field))
  summaries[[tag]] <- data.frame(section = tag,fields = nrow(checks),outside_archived_input = sum(earlier$outside),
      outside_after_connection = sum(checks$outside),decision_changes = sum(checks$decision),
      outside_source_replay = sum(repeated$outside),missing_disagreement = sum(checks$missing_disagreement))
}
summary <- do.call(rbind,summaries)
print(summary)
readr::write_tsv(summary,file.path(v,"19_connection_summary.tsv"),num_threads = 1)

# Sign-only differences in quantities that should be zero by construction
# must remain inspectable, even when they do not inform a decision.
changes <- subset(tables,sign_changed > 0)
details <- list()
for (i in seq_len(nrow(changes))) {
  row <- changes[i, ]
  chapter <- as.character(row$chapter)
  before <- if (chapter == "16") file.path(previous,"16") else previous
  after <- if (chapter == "16") "16_external_rna/tables" else current
  a <- read_check(file.path(before,row$file))
  b <- read_check(file.path(after,row$file))
  old <- as.numeric(a[[row$field]])
  new <- as.numeric(b[[row$field]])
  k <- which(sign(old) != sign(new))
  columns <- intersect(c("run","adjustment","measure","covariate","population","age","outcome","sample","external"),names(a))
  details[[i]] <- data.frame(file = row$file,field = row$field,row = k,supplied = old[k],connected = new[k],
                             key = do.call(paste,c(a[k,columns,drop = FALSE],sep = "|")))
}
diagnostics <- do.call(rbind,details)
readr::write_tsv(diagnostics,"verification/rna/19_zero_signs.tsv",num_threads = 1)
print(diagnostics)
