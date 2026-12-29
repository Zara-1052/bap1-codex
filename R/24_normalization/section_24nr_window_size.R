# 24_normalization/section_24nr_window_size.R
# Is the distribution-based scale robust to resolution and rounding?
# Unit is a library and a 1, 5 or 10 kb block of readable 1 kb windows.
# Inputs are 24nc counts, 24nd independent counts, 24ng curves and 24ni checks.
# Outputs include tables/csif_binsize*.tsv and tables/independent/csif_*,
# with both 10 kb eligibility rules and a record of the disputed regions.
# Working directory is research/R
# Rscript 24_normalization/section_24nr_window_size.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/independent_scales.R")
source("24_normalization/spike_free.R")
root <- peak_result_dir("24_normalization","tables")
audit <- file.path(root,"independent")
profiles <- file.path(root,"resolution")
dir.create(profiles,showWarnings=FALSE)
designs <- data.table(system=c("esc","esc","esc","adult","adult"),
            mark=c("H2AK119ub","H3K27me3","H3K36me2","H2AK119ub","H2AK119ub"),
            release=c("main","main","k36","main","s1"))
libraries <- fread(file.path(audit,"all_counts.tsv"),colClasses=list(character="unit"))
measurements <- checks <- coverage <- corrected <- list()

# 24nr.1  Aggregate positions within chromosome, including partial tails ----
# Retain a block when its average fraction of readable 1 kb bins is
# at least 0.5. The submitted run used decimal fractions from a TSV.
# The independent verification summed the original float32 fractions
# as doubles. Use the same order of additions within each block.
for (i in seq_len(nrow(designs))) {
  kind <- designs$system[i]
  assay <- designs$mark[i]
  release <- designs$release[i]
  tag <- paste0(kind,"_",assay,suffixes[[release]])
  grid <- readRDS(bin_file(root,kind))$kb
  main <- readRDS(matrix_file(root,kind,assay,release))
  lib <- main$libraries
  if (release!="s1") {
    other <- recount_matrix(root,lib,"kb")
    stopifnot(identical(colnames(main$kb),colnames(other)),all(main$kb==other))
  }
  for (width in c(1L,5L,10L)) {
    index <- block_id(grid,width)
    block <- aggregate_counts(main$kb,index)
    mass <- tabulate(index)
    source_mean <- as.numeric(rowsum(grid$rf,index,reorder=FALSE))/mass
    check_mean <- as.numeric(rowsum(grid$rf_float,index,reorder=FALSE))/mass
    keep <- source_mean>=.5
    independently_kept <- check_mean>=.5
    key <- paste(tag,width,sep="_")
    n_readable <- as.numeric(rowsum(round(grid$rf*20),index,reorder=FALSE))
    exact_keep <- n_readable>=10L*mass
    if (kind=="esc" && assay=="H2AK119ub" && width==10L) {
      # The equal-sized bins make the exact fraction a ratio of
      # integers. This additional column has no float32 summation.
      exact <- n_readable/(20*mass)
      disputed <- grid[!duplicated(index),.(chrom,start)]
      disputed[,`:=`(source=source_mean,check=check_mean,exact=exact,
                      source_keep=keep,check_keep=independently_kept,exact_keep=exact>=.5)]
      print(disputed[source_keep!=check_keep | source_keep!=exact_keep])
      write_precise(disputed[abs(source-.5)<1e-6 | source_keep!=check_keep],
                    file.path(audit,"csif_block_differences.tsv"))
    }

    # 24nr.2  Repeat the turning-point calculation at each resolution ----
    # 24ng has the same 1 kb count matrix and saved curve. All broader
    # windows require their own normalization and quality checks.
    if (width==1L) {
      result <- readRDS(file.path(root,"turns",paste0(tag,".rds")))
      stopifnot(all(result$kb==keep))
      curve <- result$profile
      fit <- result$turns
    } else {
      curve <- cumulative_read_fraction(block[keep,,drop=FALSE],width*1000L)
      fit <- spike_free_factors(curve)
    }
    stopifnot(identical(fit$name,lib$name))
    measurements[[key]] <- data.table(system=kind,mark=assay,suffix=suffixes[[release]],
        bin=width*1000L,name=lib$name,unit=lib$unit,genotype=lib$genotype,
        SLOPE=fit$SLOPE,a=fit$a,QC=fit$QC,TURNS=fit$TURNS)
    coverage[[key]] <- data.table(system=kind,mark=assay,release=release,kb=width,
             source_bins=sum(keep),independent_bins=sum(independently_kept),
             changes=sum(keep!=independently_kept),at_half=sum(abs(source_mean-.5)<1e-6),
             exact_bins=sum(exact_keep),omitted_at_half=sum(exact_keep & !keep),fallback=sum(fit$fallback))
    evidence <- list(included=keep,table=curve,turns=fit)
    if (release!="s1" && (width==1L || kind=="esc")) {
      # First confirm the alternate counts are also identical after
      # grouping. Only the eligibility boundary is allowed to differ.
      independent <- aggregate_counts(other,index)
      stopifnot(all(independent==block))
      if (identical(keep,independently_kept)) {
        alternate <- curve
      } else {
        alternate <- cumulative_read_fraction(independent[independently_kept,,drop=FALSE],width*1000L)
      }
      revised <- spike_free_factors(alternate)
      evidence$check_included <- independently_kept
      evidence$check_table <- alternate
      evidence$check_turns <- revised
      units <- by_unit(lib,revised$a)
      checks[[key]] <- data.table(set=paste(kind,assay,sep="_"),mark=assay,bin_kb=width,
                unit=names(units),S=as.numeric(units),qc=vapply(names(units),function(date)
                paste(unique(revised$QC[lib$unit==date]),collapse=";"),character(1L)))
      cat(kind,assay,width,sum(independently_kept),
          colSums(independent[independently_kept,,drop=FALSE]),"\n")
    }
    # Enforce the stated half-readable rule with integer slot counts.
    # At an exact half, binary rounding of the component fractions
    # can otherwise exclude or include a block depending on its order.
    correct <- if (identical(keep,exact_keep)) curve else
      cumulative_read_fraction(block[exact_keep,,drop=FALSE],width*1000L)
    exact_fit <- spike_free_factors(correct)
    corrected[[key]] <- data.table(system=kind,mark=assay,suffix=suffixes[[release]],
          bin=width*1000L,name=lib$name,unit=lib$unit,genotype=lib$genotype,
          SLOPE=exact_fit$SLOPE,a=exact_fit$a,QC=exact_fit$QC,TURNS=exact_fit$TURNS)
    evidence$exact_included <- exact_keep
    evidence$exact_turns <- exact_fit
    evidence$exact_profile <- correct
    saveRDS(evidence,file.path(profiles,paste0(key,".rds")))
  }
}
data <- rbindlist(measurements)
detail <- rbindlist(checks)
counts <- rbindlist(coverage)
print(counts)
dir.create(file.path(root,"corrected"),showWarnings=FALSE)
exact_table <- rbindlist(corrected)
exact_table[,pass:=all(QC=="pass"),by=.(system,mark,suffix,bin)]
exact_units <- exact_table[,.(S=mean(a[genotype=="mut"])-mean(a[genotype=="ctrl"]),
            all_pass=pass[1L]),by=.(system,mark,suffix,bin,unit)]
write_precise(exact_table[,!"pass"],file.path(root,"corrected/csif_binsize.tsv"))
write_precise(exact_units,file.path(root,"corrected/csif_binsize_offsets.tsv"))
# Use the QC of the whole mark and width as in the original table.
data[,all_pass:=all(QC=="pass"),by=.(system,mark,suffix,bin)]
offsets <- data[,.(S=mean(a[genotype=="mut"])-mean(a[genotype=="ctrl"]),
            all_pass=all_pass[1L]),by=.(system,mark,suffix,bin,unit)]
write_precise(data[,!"all_pass"],file.path(root,"csif_binsize.tsv"))
write_precise(offsets,file.path(root,"csif_binsize_offsets.tsv"))
write_precise(counts,file.path(audit,"csif_support.tsv"))
write_precise(detail[bin_kb==1L,.(set,unit,S,qc)],file.path(audit,"csif_verify.tsv"))
write_precise(detail[bin_kb>1L,.(mark,bin_kb,unit,S,qc)],file.path(audit,"csif_bins_verify.tsv"))

# 24nr.3  Isolate the unstable 10 kb ESC H2AK119ub turn ----
# The independent reviewer read the two parsed matrices back from their
# 15-significant-digit text files before comparing the turning points.
profile <- readRDS(file.path(profiles,"esc_H2AK119ub_10.rds"))
printed <- list()
for (source in c("unit","verify")) {
  d <- if (source=="unit") profile$table else profile$check_table
  stored <- as.data.frame(lapply(d,function(x)as.numeric(sprintf("%.15g",x))),check.names=FALSE)
  turns <- spike_free_factors(stored)
  printed[[source]] <- turns[,.(source=source,ID=name,SLOPE,TURNS,QC)]
}
print(rbindlist(printed))
write_precise(rbindlist(printed),file.path(audit,"csif_turns_check.tsv"))
cat("Saved resolution checks in",profiles,"\n")

