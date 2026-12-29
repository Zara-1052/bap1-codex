# 72_tet_changes/gene_groups.R
# Match gene measurements by zero-based row number. A valley and
# its namesake coding gene remain separate units of observation.
source("72_tet_changes/region_groups.R")
gene_order <- function(data,genes) {
  z <- data[data$window=="gene", ]
  z <- z[order(z$id), ]
  stopifnot(nrow(z)==nrow(genes),all(z$id==seq_len(nrow(genes))-1L))
  rownames(z) <- NULL
  z
}
gene_panel <- function() readRDS(file.path(tet_tables,"gene_panel.rds"))
selected_genes <- function() readRDS(file.path(tet_tables,"gene_sets.rds"))
gene_states <- function() readRDS(file.path(tet_tables,"gene_states.rds"))

# Require common support first. The primary expression strata use
# both adult measurements, allowing a gene with low counts but never
# converting a missing measurement into low expression.
expression_sets <- function(g) {
  groups <- list(all=g$usable,long=g$long,shorter=g$shorter)
  for (kind in c("long","shorter")) {
    measured <- g[[kind]] & g$both_assayed
    groups[[paste0(kind,"_both")]] <- measured & g$active_pc & g$active_gc
    groups[[paste0(kind,"_pc")]] <- measured & g$active_pc & !g$active_gc
    groups[[paste0(kind,"_gc")]] <- measured & !g$active_pc & g$active_gc
    groups[[paste0(kind,"_neither")]] <- measured & !g$active_pc & !g$active_gc
  }
  groups$DMV <- g$segment=="DMV" & g$n>=5L & g$clean
  groups$Hox <- g$segment=="body" & g$clean & grepl("^Hox[abcd]",g$name) & g$n>=5L
  for (key in c("Brd","Etv","Etv_up","other")) groups[[key]] <- g$usable & g$panel %in% key
  groups$pc_expressed <- g$usable & g$active_pc
  groups$gc_expressed <- g$usable & g$active_gc
  groups$shared_active <- g$usable & g$both_assayed & g$active_pc & g$active_gc
  stopifnot(!anyNA(unlist(groups,use.names=FALSE)))
  groups
}

# Use only the training fold to label conversion, clearance or a
# quartile of change. Both folds must contain at least 35 dyads.
# A two-point change exactly at the threshold is not a conversion.
trajectory_sets <- function(groups,train,test,minimum=35L) {
  selected <- list()
  limits <- list()
  support <- train$n>=minimum & test$n>=minimum
  convert_pc <- train$pcDev_m< -2 & train$pcDev_h>2
  convert_lab <- train$baDev_m< -2 & train$baDev_h>2
  clear_pc <- train$pcDev_m< -2 & train$pcDev_h< -2
  clear_lab <- train$baDev_m< -2 & train$baDev_h< -2
  for (name in c("long","active")) {
    use <- support & (if (name=="long") groups$long else groups$long_both)
    subgroups <- list(all=use,pc_convert=use & convert_pc,ba_convert=use & convert_lab,
         both_convert=use & convert_pc & convert_lab,both_clear=use & clear_pc & clear_lab,
         pc_clear=use & clear_pc,ba_clear=use & clear_lab,
         pc_opposed=use & train$pcDev_m>=0 & train$pcDev_h<=0 & convert_lab,
         both_s_stable=use & abs(train$pcDev_s)<5 & abs(train$baDev_s)<5)
    for (key in names(subgroups)) selected[[paste(name,key,sep="_")]] <- subgroups[[key]]
    for (source in c("pc","ba")) {
      values <- train[[paste0(source,"Dev_h")]]
      q <- quantile(values[use],c(.25,.75),names=FALSE,type=7)
      limits[[paste(name,source)]] <- data.frame(group=name,source,low=q[1],high=q[2],
                         tied_low=sum(values[use]==q[1]),tied_high=sum(values[use]==q[2]))
      selected[[paste(name,source,"h_low",sep="_")]] <- use & values<=q[1]
      selected[[paste(name,source,"h_high",sep="_")]] <- use & values>=q[2]
    }
  }
  stopifnot(!anyNA(unlist(selected,use.names=FALSE)))
  list(groups=selected,limits=do.call(rbind,limits))
}
