# 59_masking/visible_panels.R
# Keep the source peak as the unit even if the same base appears
# under two assays. A missing peak is distinct from a tested change
# that falls short of the original significance threshold.
source("59_masking/mask_inputs.R")
visibility_groups <- function(x) {
  panels <- list()
  for (assay in c("atac","ac","ub","ring","me3")) for (status in c("gain","loss","other")) {
    panels[[paste(assay,status,sep="_")]] <- x$source==assay & x$direction==status
  }
  for (assay in c("ring","ub")) {
    gain <- x$source==assay & x$ub_direction=="gain"
    for (status in c("gain","loss","other","none")) {
      use <- gain & x$ring_direction==status
      if (!any(use)) next
      key <- paste0(assay,"_Uup_R",status)
      panels[[key]] <- use
      for (ac in c("loss","none")) {
        also <- use & x$ac_direction==ac
        if (any(also)) panels[[paste0(key,"_ac",ac)]] <- also
      }
    }
  }
  for (age in c("Late","Early","Both"))
    panels[[paste0("Frank_",age)]] <- x$source=="frank" & x$direction==age
  # Many primary lineage anchors have no cell-type label. A
  # missing label cannot qualify as a specific granule class.
  for (name in c("GC_mature_P63","GC_mature_P14","GC_diff_P14","GC_mature_P4P7","GCP_postnatal"))
    panels[[name]] <- x$source=="lineage" & x$direction %in% name
  stopifnot(!any(vapply(panels,anyNA,TRUE)))
  panels
}
mask_coverage <- function(x) {
  summary <- list(n_all=nrow(x),summit_visible=sum(x$summit_unmasked),
       center401_clear=sum(x$bases200==401L),center1001_clear=sum(x$bases500==1001L),
       full4k_clear=sum(x$bases2000==4001L),unmasked401=mean(x$bases200)/401,
       unmasked1001=mean(x$bases500)/1001,unmasked_flank=mean(x$bases2000-x$bases500)/3000)
  for (tag in visibility_sets) for (zone in c("core","flank")) {
    n <- x[[paste0(zone,"_",tag)]]
    summary[[paste(zone,"N",tag,sep="_")]] <- sum(n)
    summary[[paste(zone,"any",tag,sep="_")]] <- sum(n>0)
  }
  as.data.frame(summary)
}
# A restricted grid can remove an element altogether. Preserve
# its original full-grid estimate on each identical set of retained
# elements to isolate changes in the positions within those elements.
supported_loci <- function(x) {
  complete <- x$core_all>0 & x$flank_all>0
  keep <- list(all=complete)
  for (tag in visibility_sets[-1]) {
    keep[[tag]] <- complete & x[[paste0("core_",tag)]]>0 & x[[paste0("flank_",tag)]]>0
  }
  keep$clear401 <- complete & x$bases200==401
  keep$clear1001 <- complete & x$bases500==1001
  keep$clear4k <- complete & x$bases2000==4001
  keep$mostly_4k <- complete & x$bases2000>=3601L
  keep
}
# Load the three windows of one grid into original panel order.
# Column names alternate mc, hmc, total inside each DNA pool.
masked_signals <- function(x,grid,pools) {
  fields <- lab_fields(pools)
  result <- array(NA_real_,dim=c(nrow(x),3L,length(fields)),
                    dimnames=list(NULL,c("core","near","flank"),fields))
  for (chr in autosomes) {
    piece <- masked_regions(chr)
    i <- which(x$chrom==chr)
    stopifnot(identical(i-1L,piece$id),identical(piece$fields,fields))
    result[i, , ] <- piece$estimates[[grid]]
  }
  result
}
