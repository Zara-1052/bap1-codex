# 45_acquisition/nearest_element.R
# Attach the closest clean atlas element, including sites without a marker
# label. Resolve an exact tie in favor of the lower genomic coordinate.
atlas_activity <- function(directory = "42_lineage/tables") {
  x <- readRDS(file.path(directory,"anchors.rds"))
  s <- read.delim(file.path(directory,"samples.tsv"),quote="")
  cpm <- readRDS(file.path(directory,"gc_cpm.rds"))
  stopifnot(all(x$order==cpm$order))
  stages <- c("P04_progenitor","P04_diff","P04_mature","P07_progenitor","P07_diff",
              "P07_mature","P14_diff","P14_mature","P63_mature")
  used <- character()
  for (name in stages) {
    tokens <- strsplit(name,"_",fixed=TRUE)[[1]]
    prefix <- switch(tokens[2],progenitor="GCP_postnatal",diff="GC_diff_",mature="GC_mature_")
    pair <- s[s$Dev_stage==tokens[1] & startsWith(s$Cell_type,prefix) & s$key_id %in% names(cpm), ]
    stopifnot(nrow(pair)==2L,setequal(pair$Sex,c("F","M")))
    for (j in 1:2) x[[paste(name,pair$Sex[j],sep="_")]] <- cpm[[pair$key_id[j]]]
    x[[name]] <- rowMeans(cpm[pair$key_id])
    used <- c(used,pair$key_id)
  }
  stopifnot(!anyDuplicated(used),setequal(used,setdiff(names(cpm),"order")))
  x[x$clean, ]
}
nearest_element <- function(sites,atlas) {
  row <- integer(nrow(sites))
  for (chr in unique(sites$chrom)) {
    i <- which(sites$chrom==chr)
    ref <- which(atlas$chrom==chr)
    sorted <- ref[order(atlas$center[ref])]
    pos <- atlas$center[sorted]
    center <- sites$center[i]
    left <- findInterval(center,pos,left.open=TRUE)
    before <- pmax(1L,left)
    after <- pmin(length(pos),left+1L)
    selected <- ifelse(abs(pos[before]-center)<=abs(pos[after]-center),before,after)
    row[i] <- sorted[selected]
  }
  matched <- atlas[row, ]
  stopifnot(all(matched$chrom==sites$chrom))
  matched$distance <- abs(matched$center-sites$center)
  fields <- c("peak","order","ref_type","gc_trajectory","global_cluster","distance",
              grep("^P(04|07|14|63)_",names(matched),value=TRUE))
  setNames(matched[fields],paste0("cre_",fields))
}
