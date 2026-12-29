# 29_polycomb/active_loci.R
# Inputs for chromosome predictions and the distinct matched analyses.
# No predictor or outcome in this file is read from a prediction result.
source("29_polycomb/landmark_tables.R")
local_keys <- c("Fold","Conc_ctrl","lnwidth","ub_c","ub_d","n_ub_d","n_ub_c")
acetyl_keys <- c("ac_c","ac_d","n_ac_c","n_ac_d")
site_keys <- c("gc","lnref","depth","lntss","protein_body","cgi","e_me3_c","atac_c")
adult_keys <- c("atac_d","pc_c","pc_d","rna_cov_mean","rna_cov_change","f_ub_c","f_ub_d","f_ac_c","f_ac_d")
context_keys <- c("f_me3_c","f_me3_d","e_me3_d","e_ac_c","e_ub_c","e_ub_d","e_ac_d")
branch_inputs <- unique(c(local_keys,acetyl_keys,site_keys,adult_keys,context_keys))
prediction_root <- "29_polycomb/tables/prediction"

# 'n_' denotes the 1,001 bp or TSS measurement. 'f_' denotes flanks
# 11–50 tile centers away. The focal residual and Z contrasts are
# differences of two single-precision fields in the original analysis.
predictor_values <- function(local,near,flanks) {
  ids <- match(local$landmark,near$landmark)
  if (anyNA(ids)) stop("No near-site signal at ",local$landmark[which(is.na(ids))[1L]])
  near <- near[ids]
  select <- grep("_(c|m|d)$",names(near),value=TRUE)
  d <- cbind(local,setnames(near[,..select],paste0("n_",select)))
  d[,gc:=near$gc]
  d[,lnref:=log1p(near$nref)]
  if ("tss_dist" %in% names(d)) {
    d[,lntss:=log1p(tss_dist)]
    d[,lntss_coding:=log1p(tss_dist_coding)]
    d[,lnwidth:=log1p(width)]
  }
  d <- attach_flanks(d,flanks)
  d[,f_lnref:=log1p(f_nref)]
  d[,focal_d:=float32(me3_d-f_me3_d)]
  d[,z_minus_ac:=float32(z_c-ac_c)]
  d[,z_minus_zac:=float32(z_c-zac_c)]
  d[,early_z_minus_ac:=float32(e_z_c-e_ac_c)]
  d[,early_z_minus_zac:=float32(e_z_c-e_zac_c)]
  d[,depth:=ncg/pmax(nref,1L)]
  stopifnot(!anyDuplicated(names(d)),!anyDuplicated(d$landmark))
  d
}

# The released comparisons use only the control-H3K27ac subset of
# H2AK119ub gains. Two additional caller options can be checked without
# changing the historical model population.
prediction_data <- function(population="active",version="recorded",use="all") {
  d <- readRDS(file.path(prediction_root,"gain_inputs.rds"))
  if (version!="recorded") {
    stopifnot(version %in% identity_options)
    alternative <- readRDS(file.path(prediction_root,paste0(version,"_fields.rds")))
    stopifnot(identical(d$landmark,alternative$landmark))
    fields <- setdiff(names(alternative),"landmark")
    d[,(fields):=alternative[,fields,with=FALSE]]
  }
  scope <- switch(population,active=d$epi_ac,ub_any=rep(TRUE,nrow(d)),
                   ub_in_ac_loss=d$epi_ac & d$ac_loss,stop("Unknown population ",population))
  d[which(scope & d$f_adequate & d$chrom %in% chromosome_set(use))]
}
# Every matched analysis begins with the same complete set. Additional
# restrictions are applied only after the shared eligibility step.
balanced_sites <- function(use="all",subset="main",version="recorded") {
  d <- prediction_data("active",version,use)
  d <- d[!epi_me3 & ncg>0L & complete.cases(d[,branch_inputs,with=FALSE])]
  d <- switch(subset,main=d,distal=d[tss_dist>2000L & !cgi],promoter=d[tss_dist<=2000L],
              aclost=d[ac_loss==TRUE],external=d[ext_ac_P60==2],stop("Unknown subgroup ",subset))
  ring <- fread("03_regions/tables/ring.tsv.gz")[clean==TRUE]
  sites <- centered_region(d,0L)
  d[,ring_gain:=touching(sites,ring[direction=="gain"])>0L]
  d[,ring_loss:=touching(sites,ring[direction=="loss"])>0L]
  d[,ring_touched:=touching(sites,ring)>0L]
  d[,historic_gain:=fifelse(is.na(historic_Fold),NA,historic_Fold>0 & historic_FDR<.05)]
  d
}
