# 29_ub_dependence/section_29x01_populations.R
# Does the H3K36me2 association require a called H2AK119ub gain?
# Unit    one active adult ub, H3K27ac or accessibility landmark with a measured K36 response
# Inputs  29b1–2 local and near panels, 03a calls, 27f mask, 29v01 and 29a8 laboratory identities
# Outputs 29_ub_dependence/tables/ enrolled rows and eligibility decisions, discrete and continuous definitions
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x01_populations.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/site_definitions.R")
out <- exposure_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ub <- fread("03_regions/tables/ub.tsv.gz")
gains <- ub[clean & valid_summit & direction=="gain",.(chrom,start=center,end=center+1L)]
known <- fread("29_visibility/tables/visibility_summit.tsv.gz",dec=".")
exposures <- c(primary_tracks("ub","ctrl"),primary_tracks("ub","mut"))
best <- fread("29_polycomb/tables/support/plot_best.tsv")[mark=="ub"][order(condition,sheet_rep)]
stopifnot(identical(best$plot,exposures),all(best$reciprocal & best$genotype_matches),all(best$sheet_rep==rep(1:6,2L)))

# 29x01.1  Keep clean summits active by the intended reference ----
# Most definitions require the adult H3K27ac peak itself.
# 'external' uses the independent P60 assay. Exclude existing
# control H3K27me3 peaks in both cases.
for (panel in names(labels)) {
  assay <- labels[[panel]]
  d <- landmark_set(assay,"local","all")
  active <- if (panel=="external") !is.na(d$ext_ac_P60) & d$ext_ac_P60==2L else d$epi_ac
  eligible <- active & !d$epi_me3
  chosen <- which(eligible)
  x <- d[chosen]
  near <- landmark_set(assay,"near","all")[match(x$landmark,landmark)]
  stopifnot(identical(near$chrom,x$chrom),all(near$center==x$center))
  for (id in c("ub_c","ub_d","ac_c","ac_d")) x[,(paste0("n_",id)):=near[[id]]]
  x[,gc:=near$gc]
  x[,lnref:=log1p(near$nref)]
  x[,lntss:=log1p(tss_dist)]
  required <- c("ub_c","ub_d","ac_c","ac_d","atac_c","lnref","lntss","gc","protein_body","cgi")
  if (panel=="flat") required <- setdiff(c(shared,acetylation,within_ub),c("hidden","baseline"))
  available <- complete.cases(x[,..required])

  # 29x01.2  Exclude ambiguous comparison sites before K36 selection ----
  # A control site cannot have a gain summit anywhere in the
  # 4,001 bp window. 'amount' instead compares ub-change quarters.
  # 'flat' postpones ub selection until measurements are split.
  adjacent <- touching(centered_region(x,2000L),gains)>0L
  if (panel=="flat") {
    positive <- other <- rep(FALSE,nrow(x))
  } else if (panel=="amount") {
    cut <- quantile(x$ub_d,c(.25,.75))
    positive <- x$ub_d>=cut[2L]
    other <- x$ub_d<=cut[1L]
    print(cut)
  } else if (assay=="ub") {
    positive <- x$direction=="gain"
    other <- x$direction=="other" & !adjacent
  } else {
    positive <- x$ub_gain & !x$ub_loss
    other <- !x$ub_gain & !x$ub_loss & !adjacent
  }
  stopifnot(!any(positive & other))
  include <- available & (positive | other | panel=="flat")
  record <- d[,.(landmark,chrom,center,epi_ac,epi_me3)]
  record[,c("active","preselected"):=list(active,eligible)]
  record[which(eligible),c("available","gain_nearby","higher","other","included"):=
                 list(available,adjacent,positive,other,include)]
  write_precise(record,file.path(out,paste0(panel,"_eligibility.tsv.gz")))
  x[,positive:=positive]
  x <- x[which(include)]
  print(data.table(panel,available=sum(available),eligible=sum(eligible),selected=nrow(x),higher=sum(x$positive)))

  # 29x01.3  Count hidden bases in the original laboratory index ----
  x[,hidden:=0.0]
  for (chr in autos) {
    mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
    x[chrom==chr,hidden:=hidden_bases(mask,center-2000L,center+2001L)/4001]
  }
  if (panel=="primary") {
    q <- x[positive==TRUE]
    stopifnot(max(abs(q$hidden-known$fraction[match(q$landmark,known$landmark)]))<1e-9)
  }

  # 29x01.4  Track all six K36 pairs and preserve two ub measurement widths ----
  k <- six_pairs(x,assay,"local",k36_ids)
  earlier <- c(1:3,5:6)
  stopifnot(max(abs(rowMeans(k[,2L,earlier]-k[,1L,earlier])-x$k36me2_d))<1e-6)
  fields <- c("landmark","chrom","center","positive","held","epi_ac","epi_me3","hidden","ac_c","ac_d",
      "ub_c","ub_d","e_me3_c","me3_c","me3_d","k36me2_d","gc","lnref","lntss","protein_body","cgi","atac_c","pc_c")
  file <- paste0("cross_",panel,"_positions.tsv.gz")
  data <- list(d=x[,unique(c(fields,"row","n_ub_c","n_ac_c","n_ub_d","n_ac_d")),with=FALSE],k=k)
  if (panel=="flat") {
    data$u <- list()
    for (zone in c("local","near")) {
      prefix <- if (zone=="near") "n_" else ""
      u <- six_pairs(x,"ac",zone,exposures)
      stopifnot(max(abs(rowMeans(u[,1L,])-x[[paste0(prefix,"ub_c")]]))<1e-6,
              max(abs(rowMeans(u[,2L,]-u[,1L,])-x[[paste0(prefix,"ub_d")]]))<1e-6)
      data$u[[zone]] <- u
    }
    file <- "flat_positions.tsv.gz"
    fields <- c("landmark","chrom","center","row","held","ub_gain","ub_loss","epi_ac","epi_me3",
      "hidden","ac_c","ac_d","atac_c","me3_c","e_me3_c","ub_c","ub_d","k36me2_d","n_ub_c",
      "n_ac_c","n_ub_d","n_ac_d","gc","lnref","lntss","protein_body","cgi")
  }
  write_precise(x[,..fields],file.path(out,file))
  saveRDS(data,file.path(out,paste0(panel,"_measurements.rds")))
}
cat("Saved all six enrollment decisions in",out,"\n")
