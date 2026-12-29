# 24_normalization/section_24nm_peak_concordance.R
# Do the depth-scale calls agree with labels supplied on the full peaks?
# Unit is a peak that passed the fixed 24nl count filter.
# Inputs are the 24nl designs and results. Outputs are tables/depth_vs_diffbind_labels.tsv,
# corrected_peak_calls.tsv and peak_reclassifications.tsv.gz.
# Working directory is research/R
# Rscript 24_normalization/section_24nm_peak_concordance.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/peak_models.R")
root <- peak_result_dir("24_normalization","tables")
comparison <- changes <- membership <- list()

# 24nm.1  Cross-tabulate identities before reporting agreement ----
# A peak with FDR >= 0.05 is distinct from one filtered before testing.
# In the archived comparison only tested peaks enter the contingency table.
for (assay in marks) {
  folder <- file.path(root,"fits",assay)
  panel <- fread(file.path(folder,"population.tsv.gz"))[included==TRUE]
  model <- readRDS(file.path(folder,"M1_depth__genotype.rds"))
  stopifnot(nrow(panel)==nrow(model$tested))
  contingency <- table(lab=panel$label,edgeR_depth=model$tested$call)
  print(contingency)
  result <- as.data.table(as.data.frame(contingency,stringsAsFactors=FALSE))
  result[,mark:=assay]
  comparison[[assay]] <- result

  # 24nm.2  Locate every call changed by one of the scale corrections ----
  changes[[assay]] <- fread(file.path(folder,"corrections.tsv"))
  for (design in c("genotype","unit_genotype")) {
    original <- readRDS(file.path(folder,paste0("M2a_lab_tracks__",design,".rds")))$tested
    for (method in c("rounding","registered","combined")) {
      revised <- readRDS(file.path(folder,paste0(method,"__",design,".rds")))$tested
      changed <- which(revised$call!=original$call | sign(revised$logFC)!=sign(original$logFC))
      if (!length(changed)) next
      membership[[paste(assay,design,method)]] <- cbind(
            panel[changed,.(chrom,start,end,label)],data.table(mark=assay,design=design,method=method,
            old_call=original$call[changed],new_call=revised$call[changed],
            old_effect=original$logFC[changed],new_effect=revised$logFC[changed],
            old_FDR=original$FDR[changed],new_FDR=revised$FDR[changed]))
    }
  }
}
all_changes <- rbindlist(changes)
print(all_changes)
write_precise(rbindlist(comparison),file.path(root,"depth_vs_diffbind_labels.tsv"))
write_precise(all_changes,file.path(root,"corrected_peak_calls.tsv"))
write_precise(rbindlist(membership),file.path(root,"peak_reclassifications.tsv.gz"))
cat("Saved depth concordance and changed records in",root,"\n")

