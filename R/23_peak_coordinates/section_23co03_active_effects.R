# 23_peak_coordinates/section_23co03_active_effects.R
# Does restoring a base change the evidence for H3K27me3 enrichment at active H2AK119ub gains?
# Unit    an adult pair, held-out chromosome, coefficient or matched comparison
# Inputs  23a–i effect and uncertainty tables under both start conventions
# Outputs all full and earlier P12 effects, coefficients, standard errors and plotted differences
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co03_active_effects.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "23_active_domains"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co03.1  Hold the P12 baseline fixed while changing peak starts ----
# Each comparison is a log2 difference in mutant/control share. The
# plotting data keep the four adult pairs and the two P12 baselines
# separate. Read the raw shifts before considering matched comparisons.
old <- fread(file.path(original,"plot_comparisons.tsv"))
new <- fread(file.path(revised,"plot_comparisons.tsv"))
comparison <- measurement_changes(old,new,c("question","method","version","pair"),"estimate")
print(comparison[question=="H2AK119ub gain versus no call" & version=="Full pairs"])
means <- comparison[,.(as_read=mean(as_read),workbook=mean(workbook),
           mean_change=mean(change),largest_pair_change=max(abs(change)),
           changed_sign=sum(changed_sign)),by=.(question,method,version)]
print(means)
write_precise(comparison,file.path(summary_dir,"active_plot_points.tsv"))
write_precise(means,file.path(summary_dir,"active_plot_means.tsv"))

# 23co03.2  Examine both units, their adjustments and uncertainty ----
# The model reports log2 odds changes per SD or per unit of a predictor.
# Compare each slope and standard error separately. For matching, retain
# each jackknife omission alongside the full estimate and its error.
contrast_change <- function(table,keys,fields,folder="") {
  path <- file.path(if (nzchar(folder)) folder else ".",paste0(table,".tsv"))
  a <- fread(file.path(original,path))
  b <- fread(file.path(revised,path))
  change <- measurement_changes(a,b,keys,fields)
  change[,analysis:=table]
  change
}
match_id <- c("pair","contrast","method")
slope_id <- c("pair","model","term")
both <- list()
for (p12 in c("full","positive_only")) {
  baseline <- if(p12=="full") "" else "historical"
  unit <- file.path("runs",baseline)
  estimates <- list(
    contrast_change("matched_excess",match_id,
      c("excess_raw","excess_adj","se_raw_jk","se_adj_jk","treated_territory_kept","ess_comp"),baseline),
    contrast_change("omissions",c(match_id,"omitted"),c("raw","adjusted"),baseline),
    contrast_change("converse_balance",c("pair","group"),
      c("excess_raw","excess_adj","se_adj_jk","ess_comp"),baseline),
    contrast_change("converse_omissions",c("pair","group","omitted"),c("raw","adjusted"),baseline),
    contrast_change("glm_coefficients",slope_id,c("coef_log2_per_sd","coef_log2_per_unit","se_log2_per_sd"),baseline),
    contrast_change("decomposition",c("pair","comparator","spec"),"excess",baseline),
    contrast_change("sensitivity_covariate_sources",c("pair","variant","method","comparator","term"),"excess",baseline),
    contrast_change("ubup_by_class",c("pair","cls","overlay"),"me3_effect",baseline),
    contrast_change("v_raw","pair",c("excess_none","excess_inv","excess_none_noCre","excess_inv_noCre"),unit),
    contrast_change("v_classes",c("pair","cls","overlay"),"me3_E",unit),
    contrast_change("v_strat",c("pair","comparator","spec"),c("excess","kept","ess_comp"),unit),
    contrast_change("v_converse",c("pair","group","spec"),c("excess","excess_raw","kept","ess_comp"),unit),
    contrast_change("v_crosscheck",c("part","pair","contrast","spec"),c("raw","adj","kept","ess"),unit),
    contrast_change("v_extra",c("check","pair"),c("raw","value","kept","ess"),unit),
    contrast_change("v_glm",slope_id,c("coef_log2","se_log2"),unit),
    contrast_change("summary",c("spec","occurrence"),c("mean","pair1","pair2","pair3","pair4"),baseline))
  both[[p12]] <- rbindlist(estimates,use.names=TRUE,fill=TRUE)
}
all_effects <- rbindlist(both,idcol="p12",use.names=TRUE)
print(all_effects[analysis=="glm_coefficients" & term=="ov_up" & measure=="coef_log2_per_unit",
    .(as_read=mean(as_read),workbook=mean(workbook)),by=.(p12,model)])

# 23co03.3  Check the continuity of the association without P12 ----
# These summaries use the same adult pairs under both baselines.
# The element analysis combines segments first, so its membership can
# survive changes to the internal boundary between two segments.
age_independent <- rbindlist(list(
    contrast_change("element_level","pair","excess"),
    contrast_change("grid_ub_x_ac",c("pair","ub_q","ac_q"),"me3_effect"),
    contrast_change("mirror_ac_change",c("pair","overlay","ac_bin"),"me3_effect"),
    contrast_change("within_strata_contrasts",c("pair","ac_q","ub_q"),
                    c("ac_loss_minus_gain","ub_gain_minus_loss")),
    contrast_change("change_reliability",c("assay","weight"),"r")),fill=TRUE)
age_independent[,p12:="unused"]
effects <- rbind(all_effects,age_independent,fill=TRUE)
print(effects[changed_sign==TRUE | changed_missing==TRUE,
     .(p12,analysis,pair,model,term,spec,measure,as_read,workbook)])
write_precise(effects,file.path(summary_dir,"active_effects.tsv.gz"))
cat("Saved",nrow(effects),"paired results and uncertainty measurements in",summary_dir,"\n")
