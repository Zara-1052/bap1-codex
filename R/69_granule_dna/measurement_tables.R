# 69_granule_dna/measurement_tables.R
# Stack autosomes in numerical order. Each row retains the same position
# under every technical rule, including observations with zero depth.
source("56_direction/selected_sites.R")
granule_chrom <- paste0("chr",1:19)
granule_modes <- c("main","r1","r2","lane1","lane2","earliest","latest",
                   "high_quality","long","short","last_copy")
granule_phases <- c("first_three","first_six","all")
granule_screens <- c("11","12","21","22")

bind_sites <- function(parts) {
  first <- parts[[1]]
  shape <- dim(first)
  labels <- dimnames(first)
  stopifnot(all(vapply(parts,function(x)
    identical(dim(x)[-1],shape[-1]) && identical(dimnames(x)[-1],labels[-1]),TRUE)))
  shape[1] <- sum(vapply(parts,nrow,0L))
  values <- do.call(rbind,lapply(parts,function(x) matrix(x,nrow=nrow(x))))
  array(values,dim=shape,dimnames=labels)
}
read_granule_sites <- function(panels) {
  parts <- lapply(granule_chrom,function(chr) readRDS(file.path(panels,"targets",paste0(chr,".rds"))))
  id <- do.call(rbind,lapply(parts,function(x) data.frame(chrom=x$chrom,pos=x$pos,window=x$region,
               grid=x$grid,code=x$code,shift=x$shift)))
  masks <- do.call(rbind,lapply(parts,"[[","masks"))
  meth <- bind_sites(lapply(parts,"[[","meth"))
  stopifnot(identical(colnames(masks),screen_labels),all(diff(id$chrom*1e9+id$pos)>0),
            nrow(meth)==nrow(masks),nrow(masks)==nrow(id))
  list(id=id,masks=masks,meth=meth)
}
read_granule_counts <- function(panels,phase,mode) {
  pieces <- lapply(granule_chrom,function(chr) {
    counts <- readRDS(file.path(panels,phase,paste0(chr,".rds")))
    stopifnot(setequal(dimnames(counts)[[1]],granule_modes))
    counts[mode,,,,]
  })
  out <- bind_sites(pieces)
  stopifnot(identical(dimnames(out)[[2]],c("P7_BS","P7_OxBS","P21_BS","P21_OxBS")),
            identical(dimnames(out)[[3]],c("plus","minus")),identical(dimnames(out)[[4]],c("T","C")))
  out
}

# The masks are at 500 bp resolution. The same genomic site can be
# selected in several screens. Preserve each assignment until estimating
# age changes. KR and Ac exclude the overlap from both subgroups.
granule_populations <- function(masks,screen) {
  member <- function(name) masks[,paste(name,screen,sep="_")]
  gain <- member("gain")
  loss <- member("loss")
  kr <- member("gain_both")
  ac <- member("gain_ac_loss")
  stopifnot(!any(gain & loss),!any((kr | ac) & !gain))
  list(gain=gain,loss=loss,gain_KR=kr & !ac,gain_Aclow=ac & !kr,
       gain_others=gain & !kr & !ac,loss_ac=member("loss_ac_loss"),
       gain_neither_noac=member("gain_neither") & !ac)
}

# An undefined percentage stays missing. Keep integer numerators and
# denominators available on their original scale in 69gd05.
percent_retained <- function(cytosine,depth) {
  stopifnot(all(cytosine>=0L & cytosine<=depth))
  pct <- 100*cytosine/depth
  pct[depth==0] <- NA_real_
  pct
}
granule_rates <- function(counts) {
  retained <- counts[,,,"C"]
  depth <- counts[,,,"T"]+retained
  rate <- percent_retained(retained,depth)
  # T is ordinary BS protection. M is the oxidized assay. H is the
  # signed BS-minus-OxBS estimate, including negative measurements.
  bs <- rate[,c("P7_BS","P21_BS"),]
  ox <- rate[,c("P7_OxBS","P21_OxBS"),]
  dimnames(bs)[[2]] <- dimnames(ox)[[2]] <- c("P7","P21")
  profile <- list(T=bs,M=ox,H=bs-ox)
  totals <- depth[,,"plus"]+depth[,,"minus"]
  merged <- percent_retained(retained[,,"plus"]+retained[,,"minus"],totals)
  # Paired support refers to the minimum over both sides and both ages.
  # Merged support permits complementary missing sides across libraries.
  side <- pmin(depth[,,"plus"],depth[,,"minus"])
  bs_low <- pmin(side[,1],side[,3])
  ox_low <- pmin(side[,2],side[,4])
  limits <- list(BS=bs_low,OxBS=ox_low,both=pmin(bs_low,ox_low),
                 any=pmin(totals[,1],totals[,2],totals[,3],totals[,4]),
                 T_only=pmin(totals[,1],totals[,3]))
  list(depth=depth,rate=rate,profile=profile,merged=merged,minimum=limits)
}
