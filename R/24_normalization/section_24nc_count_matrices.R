# 24_normalization/section_24nc_count_matrices.R
# What counts are shared by the candidate normalizations, and does
# the depth-only comparison reproduce the earlier class result?
# Unit is an eligible midpoint in a consensus peak or 1, 10 or 100 kb bin.
# Inputs are the 24na masks and full and thinned counts from 24nb.
# Outputs are tables/matrices/, library_counts*.tsv and depth_gate.tsv.
# Working directory is research/R
# Rscript 24_normalization/section_24nc_count_matrices.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
root <- peak_result_dir("24_normalization","tables")
dir.create(file.path(root,"matrices"),showWarnings=FALSE)
libraries <- fread(file.path(root,"libraries.tsv"),na.strings="NA",colClasses=list(character="unit"))
panels <- readRDS(file.path(root,"peaks.rds"))
masks <- file.path(root,"masks")

# 24nc.1  Assemble fixed bins without crossing chromosome ends ----
# The initial text export used shortest float32 decimals. Retain those
# decimals and the actual stored binary fractions for the separate
# checks of coverage cutoffs and the CSIF bin-size experiment.
for (system in c("adult","esc")) {
  blocks <- lapply(mouse_autosomes,function(chr)readRDS(file.path(masks,paste0(system,"_",chr,".rds"))))
  small <- rbindlist(lapply(blocks,"[[","bins1"))
  broad <- rbindlist(lapply(blocks,"[[","bins10"))
  hundred <- rbindlist(lapply(blocks,"[[","bins100"))
  small[,rf_float:=rf]
  small[,rf:=round(rf*20)/20]
  broad[,rf_float:=rf]
  np <- reticulate::import("numpy",convert=FALSE)
  # Format the 10 kb fraction only at the historical TSV boundary.
  numeric_text <- array_from_file(np$asarray(broad$rf,dtype="float32")$astype("U"))
  broad[,rf:=as.numeric(numeric_text)]
  bins <- list(kb=small,kb10=broad,kb100=hundred)
  stopifnot(max(block_id(small,10L))==nrow(broad),max(block_id(small,100L))==nrow(hundred))
  saveRDS(bins,bin_file(root,system))
  cat(system,nrow(small),"1 kb bins and",nrow(broad),"10 kb bins\n")
}

# 24nc.2  Combine library columns only inside a system and mark ----
# The main release has 30 adult and ten ESC libraries. The four ESC
# H3K36me2 libraries enter separately with the two original ESC inputs.
# Three further releases downsample the adult H2AK119ub fragment set.
for (release in names(suffixes)) {
  samples <- panel_libraries(libraries,release)
  groups <- unique(samples[,.(system,mark)])
  summaries <- list()
  for (i in seq_len(nrow(groups))) {
    source_id <- groups$system[i]
    assay <- groups$mark[i]
    experiments <- samples[system==source_id & mark==assay]
    panel <- panels[[paste(source_id,assay,sep="_")]]
    key <- readRDS(bin_file(root,source_id))
    branch <- if (release %in% c("main","k36")) "full" else release
    parts <- setNames(lapply(experiments$run,function(run) {
      data <- readRDS(file.path(root,"counts",paste0(run,".rds")))
      stopifnot(data$library$run==run)
      collect_library(data,branch)
    }),experiments$name)
    summaries[[i]] <- rbindlist(lapply(parts,"[[","summary"))
    counts <- do.call(cbind,lapply(parts,"[[","kb"))
    all_peaks <- do.call(cbind,lapply(parts,"[[","peaks"))
    readable_peaks <- do.call(cbind,lapply(parts,"[[","filtered"))
    stopifnot(identical(colnames(counts),experiments$name),nrow(all_peaks)==nrow(panel),
              nrow(counts)==nrow(key$kb),max(counts)<.Machine$integer.max)
    ten <- aggregate_counts(counts,block_id(key$kb,10L))
    hundred <- aggregate_counts(counts,block_id(key$kb,100L))
    coverage <- coverage_histogram(parts,masks,source_id)
    assembled <- list(libraries=experiments,kb=counts,kb10=ten,kb100=hundred,
                    peaks=all_peaks,readable_peaks=readable_peaks,coverage=coverage)
    saveRDS(assembled,matrix_file(root,source_id,assay,release))
    cat(release,source_id,assay,ncol(counts),"libraries, total",sum(counts),"readable midpoints\n")
  }
  counts <- rbindlist(summaries)
  stopifnot(nrow(counts)==nrow(samples))
  write_precise(counts,table_file(root,"library_counts",release))
}

# 24nc.3  Reproduce the original check before comparing methods ----
# Average the log2 share separately by genotype within date. Check
# only the two prespecified adult H2AK119ub class effects at this step.
record <- fread(table_file(root,"library_counts","main"),colClasses=list(character="unit"))
adult <- record[system=="adult" & mark=="H2AK119ub"]
gate <- rbindlist(lapply(c("active","me3_only"),function(k) {
  value <- log2(adult[[paste0("n_",k)]]/adult$N)
  a <- data.table(unit=adult$unit,genotype=adult$genotype,value=value)
  a[,.(class=k,effect=mean(value[genotype=="mut"])-mean(value[genotype=="ctrl"])),by=unit]
}))
averages <- gate[,.(effect=mean(effect)),by=class]
print(averages)
stopifnot(abs(averages[class=="active",effect]-.330)<.002,
          abs(averages[class=="me3_only",effect]+.165)<.002)
write_precise(gate,file.path(root,"depth_gate.tsv"))
cat("Saved count matrices and the date-specific check in",root,"\n")

