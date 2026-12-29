# 29_polycomb/landmark_tables.R
# Read a fixed summit or gene cohort with the same IDs in every
# measurement. Each join checks the full key before adding fields.
source("29_polycomb/anchor_regions.R")
source("29_polycomb/flank_tiles.R")
landmark_root <- "29_polycomb/tables/landmarks"
flank_root <- "29_polycomb/tables/rings"
assign_root <- "29_polycomb/tables/identity"
identity_options <- c("recorded","exchange","exclude","exchange_rescaled","exclude_rescaled")
chromosome_set <- function(use) {
  switch(match.arg(use,c("training","holdout","all")),
         training=setdiff(autos,heldout),holdout=heldout,all=autos)
}

# An alternative may change control heights through recalibration.
# These columns are updated wherever they actually occurred in the
# source table. Gene and summit windows use row, rings use landmark.
early_values <- function(values,panel,version,key) {
  if (version=="recorded") return(values)
  stopifnot(version %in% identity_options)
  if (!any(grepl("^e_z(ac|ub)_",names(values)))) return(values)
  alternative <- readRDS(file.path(assign_root,paste0("means_",panel,".rds")))
  stopifnot(identical(alternative[[key]],values[[key]]))
  updates <- alternative[[version]]
  fields <- intersect(names(values),names(updates))
  values[,(fields):=updates[,fields,with=FALSE]]
  values
}
landmark_set <- function(assay="ub",window="local",use="training",eligible_only=TRUE,
                         version="recorded") {
  locations <- readRDS(file.path(landmark_root,paste0(assay,"_anchor.rds")))
  label <- paste0(assay,"_",window)
  measurements <- readRDS(file.path(landmark_root,paste0(label,".rds")))
  stopifnot(identical(locations$row,measurements$row),!anyDuplicated(locations$landmark))
  measurements <- early_values(measurements,label,version,"row")
  d <- cbind(locations,measurements[,!c("row","start","end")])
  stopifnot(!anyDuplicated(names(d)))
  keep <- d$chrom %in% chromosome_set(use)
  if (eligible_only) keep <- keep & d$eligible
  d[keep]
}
flank_table <- function(ring="k11_50",use="training",fields=NULL,version="recorded") {
  paths <- paste0(ring,"_",chromosome_set(use))
  parts <- lapply(paths,function(key) {
    d <- readRDS(file.path(flank_root,paste0(key,".rds")))
    d <- early_values(d,key,version,"landmark")
    if (is.null(fields)) return(d)
    retain <- unique(c("landmark","adequate",fields))
    missing <- setdiff(retain,names(d))
    if (length(missing)) stop("Missing in ",key," ",paste(missing,collapse=" "))
    d[,..retain]
  })
  d <- rbindlist(parts)
  stopifnot(!anyDuplicated(d$landmark))
  d
}
attach_flanks <- function(sites,flanks,prefix="f_") {
  i <- match(sites$landmark,flanks$landmark)
  if (anyNA(i)) stop("Missing flank for ",sites$landmark[which(is.na(i))[1L]])
  add <- flanks[i,!"landmark"]
  setnames(add,paste0(prefix,names(add)))
  stopifnot(!length(intersect(names(sites),names(add))))
  cbind(sites,add)
}
main_flank_fields <- function(sites) {
  variables <- grep("_(c|m|d)$",names(sites),value=TRUE)
  c("nref","ncg",variables[!grepl("^(pc_|e_pc_|rna_)",variables)])
}
# These are overlapping descriptions of a summit. In particular
# neither promoter nor distal status exhausts the active class.
screen_membership <- function(d) {
  gain <- d$direction=="gain"
  active <- gain & d$epi_ac
  data.table(all_gain=gain,gain_ac=active,gain_ac_loss=active & d$ac_loss,
     gain_ac_no_me3=active & !d$epi_me3,gain_ac_distal=active & d$tss_dist>2000L & !d$cgi,
     gain_ac_promoter=active & d$tss_dist<=2000L,gain_paper=gain & d$normal_ac,
     gain_external=gain & !is.na(d$ext_ac_P60) & d$ext_ac_P60==2L,
     ac_other=d$direction=="other" & d$epi_ac,ac_loss=d$direction=="loss" & d$epi_ac,
     no_ac_gain=gain & !d$epi_ac,active_enh_gain=gain & d$wt_active_enh,
     active_prom_gain=gain & d$wt_active_prom)
}
