# 24_normalization/section_24no_alternate_peak_tests.R
# Can an independent peak recount recover the direction of the scale effect?
# Unit is one consensus peak. The verification keeps only readable midpoints.
# Inputs are 24nd counts, 24ni p99 and track estimates, and 24nn background factors.
# Outputs are tables/independent/r_offsets_*, r_calls_* and peak-level fits.
# Working directory is research/R
# Rscript 24_normalization/section_24no_alternate_peak_tests.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/peak_models.R")
source("24_normalization/independent_scales.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"independent")
dir.create(file.path(out,"fits"),showWarnings=FALSE)
background <- fread(file.path(out,"per_library_background_scales.tsv"),colClasses=list(character="unit"))
levels <- fread(file.path(out,"track_totals.tsv"))
identity <- fread("24_scale/tables/track_totals.tsv")
peaks <- readRDS(file.path(root,"peaks.rds"))
p99 <- fread(file.path(out,"n6_p99.tsv"))
grid <- readRDS(bin_file(root,"adult"))
focus <- Sys.getenv("BAP1_NORM_MARK")
assays <- if (nzchar(focus)) intersect(marks,focus) else marks

# 24no.1  Rebuild the verifier's count set before refitting TMM ----
# For the original export chromosomes are sorted as text. Peak means
# exclude unreadable midpoints, whereas 24nl used all kept midpoints.
for (assay in assays) {
  lib <- background[mark==assay]
  lib[,a_M2a_tracks:=log2(levels$track_total[match(name,levels$name)])]
  x <- recount_matrix(root,lib,"readable")
  coordinates <- peaks[[paste0("adult_",assay)]]
  rows <- order(coordinates$chrom,coordinates$start,method="radix")
  x <- x[rows,,drop=FALSE]
  wide <- recount_matrix(root,lib,"kb10")
  use <- grid$kb10$rf_direct>=.5
  tmm <- function(count) {
    y <- edgeR::DGEList(counts=count,lib.size=lib$N)
    -log2(edgeR::calcNormFactors(y,method="TMM")$samples$norm.factors)
  }
  methods <- list(M3_tmm_peaks=tmm(x),M4a_tmm_bins10k=tmm(wide[use,,drop=FALSE]),
            M2a_lab_tracks_verify=lib$a_M2a_tracks,M6a_far_unmarked_verify=lib$a_M6a)
  estimates <- rbindlist(lapply(names(methods),function(k) {
    delta <- by_unit(lib,methods[[k]])
    data.table(mark=assay,method=k,unit=names(delta),S=unname(delta))
  }))
  write_precise(estimates,file.path(out,paste0("r_offsets_",assay,".tsv")))

  # 24no.2  Vary effective library sizes on the same set of tested peaks ----
  # A constant added to every library log factor checks sensitivity
  # to numerical centering. The two hypothetical offsets instead act
  # only on mutants, moving the estimated contrast itself.
  cohort <- peak_population(x,lib)
  mutant <- as.integer(lib$genotype=="mut")
  scales <- list(depth=rep(0,nrow(lib)),lab_tracks=lib$a_M2a_tracks,lab_tracks_plus5=lib$a_M2a_tracks+5,
                 far_unmarked=lib$a_M6a,uniform_S_minus1=-mutant,uniform_S_plus0.6=.6*mutant)
  if (assay=="H2AK119ub") {
    scales$lab_rule_fragments_M2b <- log2(lib$N)-log2(p99$p99[match(lib$name,p99$name)])
    scales$M8_IgG1_q0.01 <- lib$a_M8_IgG1_q0.01
  }
  saveRDS(list(roster=lib,panel=coordinates[rows],filter=cohort$kept,scales=scales),
          file.path(out,"fits",paste0(assay,"_design.rds")))
  calls <- list()
  for (method in names(scales)) {
    fit <- fit_peaks(cohort,scales[[method]],"genotype")
    saveRDS(fit,file.path(out,"fits",paste0(assay,"_",method,".rds")))
    summary <- summarize_calls(fit$tested)
    calls[[method]] <- cbind(data.table(mark=assay,scale=method),summary[,!"median_logFC"])
    cat(assay,method,summary$up,"up,",summary$down,"down\n")
  }
  complete <- rbindlist(calls)
  write_precise(complete[1:6],file.path(out,paste0("r_calls_",assay,".tsv")))
  if (assay=="H2AK119ub") write_precise(complete[7:8],file.path(out,"r_calls_H2AK119ub_extra.tsv"))

  # 24no.3  Repeat the affected verification under the recovered mapping ----
  if (assay=="H3K27me3") {
    labels <- identity$before[match(lib$name,identity$after)]
    multiplier <- log2(levels$track_total[match(labels,levels$name)])
    registered <- by_unit(lib,multiplier)
    changes <- data.table(unit=names(registered),S=unname(registered))
    changes[,initial:=estimates[method=="M2a_lab_tracks_verify",S][match(unit,
                               estimates[method=="M2a_lab_tracks_verify",unit])]]
    write_precise(changes,file.path(out,"r_me3_offset_changes.tsv"))
    updated <- list()
    for (method in c("lab_tracks","lab_tracks_plus5")) {
      prior <- readRDS(file.path(out,"fits",paste0(assay,"_",method,".rds")))
      factors <- multiplier+if (method=="lab_tracks_plus5") 5 else 0
      revised <- fit_peaks(cohort,factors,"genotype")
      saveRDS(revised,file.path(out,"fits",paste0(assay,"_",method,"_registered.rds")))
      changed <- revised$tested$call!=prior$tested$call
      updated[[method]] <- cbind(data.table(mark=assay,scale=method,
            calls_changed=sum(changed),signs_changed=sum(sign(revised$tested$logFC)!=sign(prior$tested$logFC))),
            summarize_calls(revised$tested))
    }
    print(rbindlist(updated))
    write_precise(rbindlist(updated),file.path(out,"r_me3_registered.tsv"))
  }
}
cat("Saved the alternate count and normalization fits in",out,"\n")

