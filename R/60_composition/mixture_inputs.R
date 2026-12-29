# 60_composition/mixture_inputs.R
# Pair each reference panel with the matching lab measurements, preserving
# the distinct marker-learning halves. Used by 60m onward.
# From research/R in mariner_env run   Rscript 60_composition/section_60m_class_ranges.R

source("60_composition/panel_scores.R")
source("shared/decimal_input.R")
atac_targets <- c("atac_loss_core","atac_loss_flank","atac_gain_core","atac_gain_flank")
frank_targets <- c("frank_Early_core","frank_Early_flank","frank_Late_core","frank_Late_flank")
regional_targets <- c("U1_P1","U1_P5","U5_P1","U5_P5")
other_targets <- c("ub_gain_core","ub_gain_flank","ub_loss_core","ub_loss_flank","ac_gain_core","ac_loss_core",
                   "atac_other_core","atac_other_flank","frank_Both_core","frank_Neither_core")
all_targets <- c(atac_targets,frank_targets,regional_targets,other_targets)
versions <- c("primary","all_tiles","low","high","region","group","broad","raw","train0","train1")
class_sets <- list(primary = cell_types,broad = cell_types[1:6],
                   region = c(granule_regions,cell_types[-1]),group = c(granule_groups,cell_types[-1]))
shared_sets <- list(all12 = cell_types,six = cell_types[1:6],six_half0 = cell_types[1:6],
                    six_half1 = cell_types[1:6],nine = cell_types[1:9])

# Restore the actual TSV parsing step for the numerical optimization.
# No concentrations or eligibility indicators are read from model outputs.
mixture_tables <- function(kind,folder = "60_composition/tables") {
  read <- function(label) tsv_decimal(file.path(folder,paste0(label,"_",kind,".tsv")))
  list(lab_markers = read("lab_markers"),lab_targets = read("lab_targets"),
       marker = read("reference_markers"),target = read("reference_targets"),
       shared_lab = read("shared_dyad_lab"),shared = tsv_decimal(file.path(folder,"shared_dyad_references.tsv")))
}

# One row per genomic panel and one column per reference cell class.
reference_matrix <- function(data,panels,classes,field) {
  stopifnot(!anyDuplicated(data[c("panel","type")]))
  x <- vapply(classes,function(name) {
    d <- data[data$type == name, ]
    d[[field]][match(panels,d$panel)]
  },numeric(length(panels)))
  rownames(x) <- panels
  if (any(!is.finite(x))) {
    bad <- which(!is.finite(x),arr.ind = TRUE)[1, ]
    stop("No reference measurement for ",panels[bad[1]],", ",classes[bad[2]])
  }
  x
}

# In the main comparison train on sites away from peaks, retain both
# contrasts, pool target counts, and calibrate missing reference positions.
# Change one choice at a time to recover the original sensitivity series.
mixture_data <- function(tables,spec = "primary") {
  stopifnot(spec %in% versions)
  types <- if (spec %in% names(class_sets)) class_sets[[spec]] else cell_types
  population <- if (spec == "all_tiles") "all" else "away"
  field <- if (spec == "raw") "raw" else "calibrated"
  m <- tables$lab_markers[tables$lab_markers$population == population, ]
  if (spec %in% c("low","high")) m <- m[m$arm == spec, ]
  half <- "pooled"
  if (spec %in% c("train0","train1")) {
    train <- as.integer(sub("train","",spec))
    m <- m[m$train == train, ]
    half <- as.character(1L-train)
  }
  z <- tables$lab_targets[match(all_targets,tables$lab_targets$panel), ]
  stopifnot(!anyNA(z$panel),all(tables$marker$half+tables$marker$train == 1L))
  reference <- tables$target[tables$target$half == half, ]
  markers <- reference_matrix(tables$marker,m$panel,types,field)
  targets <- reference_matrix(reference,z$panel,types,field)
  list(classes = types,markers = markers,lab_marker = m,targets = targets,lab_target = z)
}
shared_data <- function(tables,tag) {
  levels <- tables$shared_lab[tables$shared_lab$support == tag, ]
  reference <- tables$shared[tables$shared$support == tag, ]
  types <- shared_sets[[tag]]
  list(classes = types,targets = reference_matrix(reference,levels$panel,types,"observed"),lab_target = levels)
}
# The reference support variants use the complementary training label:
# "half0" means eligible targets were measured in half 0, with half 1
# supplying the marker list.
support_series <- function(tables) {
  named <- c(calibrated = "primary",raw = "raw",half0 = "train1",half1 = "train0",by_region = "region",by_group = "group")
  standard <- lapply(named,function(tag) mixture_data(tables,tag))
  shared <- lapply(setNames(names(shared_sets),names(shared_sets)),function(tag) shared_data(tables,tag))
  c(standard,shared)
}
