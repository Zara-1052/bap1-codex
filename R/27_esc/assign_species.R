# 27_esc/assign_species.R
# A mouse fragment is callable only when the fly alignment has
# neither a unique hit nor a suppressed hit for that same spot.
# These functions take decoded records from paired_alignments.R.

spot_groups <- function(spot,blocks) {
  k <- findInterval(spot,blocks$start)
  if (any(k==0L) || any(spot>blocks$end[k])) {
    bad <- which(k==0L | spot>blocks$end[pmax(k,1L)])[1L]
    stop("Unexpected spot ",spot[bad]," in ",blocks$run[1L])
  }
  blocks$stratum[k]
}
species_assignment <- function(mouse,fly,blocks,survived) {
  stopifnot(!anyDuplicated(mouse$spot),!anyDuplicated(fly$spot),
            all(mouse$ch %in% 0:23),all(fly$ch %in% c(0L,24L)),
            all((mouse$ch>0L)==(mouse$span>0L)),all((fly$ch>0L)==(fly$span>0L)))
  mouse[,stratum:=spot_groups(spot,blocks)]
  fly[,stratum:=spot_groups(spot,blocks)]
  joint <- merge(mouse[,.(spot,mouse_hit=ch>0L)],fly[,.(spot,fly_hit=ch>0L)],by="spot")
  stopifnot(nrow(mouse)+nrow(fly)-nrow(joint)<=survived)
  only_mouse <- mouse[!fly,on="spot"][ch>0L]
  only_fly <- fly[!mouse,on="spot"][ch>0L]
  fractions <- data.table(both_unique=sum(joint$mouse_hit & joint$fly_hit),both_any=nrow(joint),
        mouse_unique_fly_suppressed=sum(joint$mouse_hit & !joint$fly_hit),
        fly_unique_mouse_suppressed=sum(!joint$mouse_hit & joint$fly_hit),
        mouse_only=nrow(only_mouse),fly_only=nrow(only_fly),
        mouse_X=sum(only_mouse$ch==20L),mouse_Y=sum(only_mouse$ch==21L),
        mouse_mt=sum(only_mouse$ch==22L),mouse_other=sum(only_mouse$ch==23L))
  # The denominator for calibration includes all mouse contigs. Spatial
  # comparisons use autosomal pairs, ordered by coordinate and then ID.
  hits <- only_mouse[ch<=19L]
  setorder(hits,ch,left,span,forward,spot)
  hits[,duplicate:=duplicated(hits,by=c("ch","left","span"))]
  fractions[,`:=`(autosomes=nrow(hits),unique_endpoints=sum(!hits$duplicate),median_span=median(hits$span))]
  count <- function(x) tabulate(x+1L,nbins=16L)
  by_block <- data.table(stratum=0:15,fly=count(only_fly$stratum),mouse=count(only_mouse$stratum),
                         auto=count(hits$stratum),kept=count(hits$stratum[!hits$duplicate]))
  list(metrics=fractions,blocks=by_block,hits=hits,fly=only_fly,common=joint)
}

# Read all saved compact records from a species. Retained outputs for
# the WT-EV H3K36me2 profile permit this step on both references.
mapped_spots <- function(folder,parts,organism) {
  info <- parts[species==organism][order(offset)]
  stopifnot(all(info$offset==c(0L,head(cumsum(info$number),-1L))))
  d <- rbindlist(lapply(seq_len(nrow(info)),function(i) {
    x <- info[i]
    path <- file.path(folder,"mapped_pilot",paste0(organism,"_",x$offset,".bin"))
    statement <- jsonlite::read_json(sub("[.]bin$",".json",path),simplifyVector=TRUE)
    for (k in names(statement)) stopifnot(identical(as.character(statement[[k]]),as.character(x[[k]])))
    stopifnot(sha_file(path)==x$sha)
    records <- read_compact(path)
    stopifnot(nrow(records)==x$mapped+x$suppressed,sum(records$ch==0L)==x$suppressed)
    records
  }))
  setorder(d,spot)
  d
}
