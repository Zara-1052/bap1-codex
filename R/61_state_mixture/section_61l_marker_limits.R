# 61_state_mixture/section_61l_marker_limits.R
# What can mixtures fitted only on distant markers predict at nominated sites?
# Unit: an attainable or excluded response under one marker model.
# Inputs: 61i measurements, 61j constraints and the marker settings below.
# Outputs: 61_state_mixture/tables/{bounds,feasible,prediction_pairs,shift,witness}_*.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61l_marker_limits.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/ratio_bounds.R")
source("61_state_mixture/marker_limits.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
grids <- strsplit(Sys.getenv("ATAC_BOUNDS","main,sensitivity"),",")[[1]]
arms <- strsplit(Sys.getenv("ATAC_REFERENCE","F,M,both"),",")[[1]]
data.table::setDTthreads(1L)

# 1. Separate controls rich in adult granule signal from unrestricted
# mixtures. Simultaneous limits use one family per selected marker set.
print(marker_settings("main","F"))
all_pairs <- target_pairs[c(1,3,5,4,6,2)]
for (grid in grids) for (arm in arms) {
  settings <- marker_settings(grid,arm)
  main <- grid=="main"
  bounds <- pairs <- shifts <- witnesses <- feasible <- list()
  for (i in seq_len(nrow(settings))) {
    meta <- settings[i,]
    rownames(meta) <- NULL
    record <- model_panels(inputs,meta)
    markers <- subset(record$d,kind!="target")
    classes <- model_states(meta$classes)
    model <- marker_model(markers,classes,meta$origin,meta$fixed,meta$rule)

    # 2. If no marker mixture is feasible, record that outcome. A failed fit
    # supplies no limit on a target and cannot be assigned a zero response.
    A <- coefficients_at(model,meta$slack)
    x <- feasible_weights(A,model$control)
    feasible[[i]] <- data.frame(meta,n=nrow(markers),feasible=!is.null(x))
    cat(grid,arm,i,"of",nrow(settings),meta$origin,meta$classes,meta$rule,
        "slack",meta$slack,"feasible",!is.null(x),"\n")
    if (is.null(x)) next
    check_mixture(model,x,meta$slack)

    # 3. Compare separate attainable ranges to paired bounds. Each iteration
    # bisects only an interval that could still improve the best known ratio.
    single <- target_limits(record,model,meta,c(primary_targets,other_targets))
    use_distal <- main && meta$rule=="simultaneous" && meta$slack==.15
    targets <- if (use_distal) all_pairs else primary_pairs[1:3]
    paired <- paired_limits(record,model,meta,targets,if (main) .004 else .012)
    bounds[[length(bounds)+1L]] <- single$summary
    pairs[[length(pairs)+1L]] <- paired$summary
    witnesses[[length(witnesses)+1L]] <- rbind(single$weights,paired$weights)
    print(paired$summary[c("group","effect","pred_min","pred_max","n_lp")])

    # 4. Ask separately about the possible change of state weight. The
    # dominant control requires >=70% mature and <=2% earlier granule signal.
    if (main) {
      groups <- if (meta$origin=="dominant") c("earlier","P14diff","P14mat","early","other") else "earlier"
      exchange <- weight_limits(model,meta,groups)
      shifts[[length(shifts)+1L]] <- exchange$summary
      witnesses[[length(witnesses)+1L]] <- exchange$weights
    }
  }
  tables <- list(bounds=bounds,feasible=feasible,prediction_pairs=pairs,shift=shifts,witness=witnesses)
  for (name in names(tables)) {
    if (!length(tables[[name]])) next
    path <- file.path(out,paste0(name,"_",grid,"_",arm,".tsv.gz"))
    write_precise(do.call(rbind,tables[[name]]),path)
    cat("Saved",path,"\n")
  }
}
