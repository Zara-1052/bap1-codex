# 29_visibility/fragment_visibility.R
# Use one mate-aware definition across the probe, adult profiles
# and the restricted comparisons involving the first P12 date.
source("shared/formats.R")
source("shared/precision.R")
source("29_visibility/map_same_mates.R")
window_path <- "29_polycomb/tables/window_rna"
out <- "29_visibility/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
mask_modes <- c("hard","full","hard_unique","full_unique","same_coordinates",
                "gained","lost","changed_full","changed_hard")
mask_outcomes <- c("none","one_mate","two_unpaired","proper_other","autosome_low","autosome_high")

# Convert the two half-open mate intervals to the left of the two
# middle bases for an even-length template. A non-proper pair never
# contributes a midpoint, even when one end maps confidently.
mapped_interval <- function(pairs,ref) {
  prefix <- paste0(ref,"_")
  z <- pairs[,startsWith(names(pairs),prefix),with=FALSE]
  setnames(z,substring(names(z),nchar(prefix)+1L))
  auto <- z$ch %in% 1:19
  stopifnot(!any(auto & z$state!=3L))
  z[,outcome:=state]
  z[which(auto),outcome:=4L]
  z[which(auto & z$mapq>=30L),outcome:=5L]
  z[,left:=pmin(first,second)]
  z[,right:=pmax(first+len1,second+len2)]
  z[,span:=right-left]
  z[,mid:=left+(span-1L)%/%2L]
  z
}

# An interval touches the additional hard mask when at least one
# run starts before its end and has not ended at its start. CIGAR
# deletion widths belong to the mate interval on the reference.
added_mask <- function() {
  labels <- paste0("chr",1:19)
  files <- file.path("27_esc/tables/regions/hidden",paste0(labels,".rds"))
  setNames(lapply(files,readRDS),labels)
}
contact_class <- function(z,mask) {
  groups <- split(which(z$outcome==5L),z$ch[z$outcome==5L])
  label <- rep("outside_HQ",nrow(z))
  for (chr in names(groups)) {
    m <- mask[[paste0("chr",chr)]]
    i <- groups[[chr]]
    intersects <- function(start,end)
      findInterval(end,m$start,left.open=TRUE)>findInterval(start,m$end)
    one <- intersects(z$first[i],z$first[i]+z$len1[i])
    two <- intersects(z$second[i],z$second[i]+z$len2[i])
    any_base <- intersects(z$left[i],z$right[i])
    stopifnot(!any((one|two) & !any_base))
    label[i] <- c("no_contact","gap_only","one_mate","both_mates")[1L+any_base+one+two]
  }
  label
}

# Loss and gain refer to the full versus laboratory index on the
# very same spot. Require the chromosome, both outer coordinates
# and the first-mate strand for the shared placement category.
paired_placements <- function(pairs,mask) {
  hard <- mapped_interval(pairs,"hard")
  full <- mapped_interval(pairs,"full")
  h <- hard$outcome==5L
  f <- full$outcome==5L
  shared <- f & h
  same <- shared & full$ch==hard$ch & full$left==hard$left &
           full$right==hard$right & full$forward==hard$forward
  moved <- shared & !same
  status <- data.table(hard=mask_outcomes[hard$outcome+1L],full=mask_outcomes[full$outcome+1L],
             same,moved,block=pairs$stratum,lab_proper=hard$state==3L,full_proper=full$state==3L,
             hard_HQ=h,full_HQ=f)
  states <- status[,.(pairs=.N,identical=sum(same),changed=sum(moved)),by=.(hard,full)]
  blocks <- status[,.(n=.N,proper_hard=sum(lab_proper),proper_full=sum(full_proper),
           hard_HQ=sum(hard_HQ),full_HQ=sum(full_HQ),same=sum(same),altered_both=sum(moved)),by=block]
  stopifnot(sum(states$pairs)==nrow(pairs),sum(blocks$n)==nrow(pairs))

  # The large set of lost reads may be concentrated in one
  # size class or in fragments whose mate crosses a hidden base.
  recovery <- function(z,other,ref) {
    contact <- contact_class(z,mask)
    size <- fifelse(z$span<120L,"short",fifelse(z$span<=220L,"mono","long"))
    d <- data.table(contact,size,other,same,moved)
    result <- d[contact!="outside_HQ",.(n=.N,also_HQ=sum(other),identical=sum(same),
           displaced=sum(moved),missing=sum(!other)),by=.(contact,size)]
    stopifnot(all(result[,n==identical+displaced+missing]),sum(result$n)==sum(z$outcome==5L))
    result[,reference:=ref]
    result
  }
  counts <- rbind(recovery(hard,f,"hard"),recovery(full,h,"full"))
  # For duplicate sensitivity use both ends, ignoring R1 orientation.
  # Keep the first eligible spot in numerical source order.
  coordinates <- function(z,i) z[which(i),.(ch,left,right,mid)]
  ht <- coordinates(hard,h)
  ft <- coordinates(full,f)
  ends <- c("ch","left","right")
  hits <- list(hard=ht,full=ft,hard_unique=unique(ht,by=ends),full_unique=unique(ft,by=ends),
          same_coordinates=coordinates(full,same),gained=coordinates(full,f & !h),lost=coordinates(hard,h & !f),
          changed_full=coordinates(full,moved),changed_hard=coordinates(hard,moved))
  list(hits=hits,states=states,blocks=blocks,recovery=counts)
}

# Count all half-open pieces separately and then sum disjoint
# pieces belonging to the same gene interior. A midpoint can count
# toward multiple overlapping windows when the units differ.
visibility_windows <- function() {
  windows <- fread(file.path(window_path,"mask_windows.tsv.gz"))
  units <- fread(file.path(window_path,"mask_units.tsv.gz"))
  by <- c("key","chrom","panel","region")
  stopifnot(!anyDuplicated(units,by=by))
  group <- units[windows,on=by,which=TRUE]
  stopifnot(!anyNA(group),setequal(group,seq_len(nrow(units))),
            all(rowsum(windows$bp,group)==units$bp))
  list(windows=windows,units=units,group=group,indices=split(seq_len(nrow(windows)),windows$chrom))
}
interval_totals <- function(hits,layout) {
  pieces <- layout$windows
  obs <- matrix(0L,nrow(layout$units),length(mask_modes),dimnames=list(NULL,mask_modes))
  checked <- 0L
  for (mode in mask_modes) {
    positions <- hits[[mode]]
    by_chrom <- split(positions$mid,paste0("chr",positions$ch))
    n <- integer(nrow(pieces))
    for (chr in names(layout$indices)) {
      j <- layout$indices[[chr]]
      mid <- by_chrom[[chr]]
      if (!length(mid)) {
        stopifnot(mode %in% c("lost","changed_full","changed_hard","gained"))
        next
      }
      mid <- sort.int(mid,method="radix")
      n[j] <- findInterval(pieces$end[j],mid,left.open=TRUE)-
              findInterval(pieces$start[j],mid,left.open=TRUE)
      for (panel in split(j,pieces$panel[j])) {
        row <- panel[length(panel)%/%2L+1L]
        direct <- sum(mid>=pieces$start[row] & mid<pieces$end[row])
        if (direct!=n[row]) stop("Inspect ",mode," ",chr," ",pieces$key[row])
        checked <- checked+1L
      }
    }
    obs[,mode] <- rowsum(n,layout$group)
    stopifnot(sum(obs[,mode])==sum(n))
  }
  stopifnot(all(obs[,"full"]==obs[,"gained"]+obs[,"changed_full"]+obs[,"same_coordinates"]),
        all(obs[,"hard"]==obs[,"lost"]+obs[,"changed_hard"]+obs[,"same_coordinates"]),
        all(obs[,"hard_unique"]<=obs[,"hard"]),all(obs[,"full_unique"]<=obs[,"full"]))
  list(counts=obs,checks=checked)
}
read_paired_spots <- function(id) {
  table <- fread(file.path(out,"mapping_receipts.tsv"))[run==id]
  file <- file.path(mask_files(work),paste0(id,".parquet"))
  stopifnot(nrow(table)==1L,table$sha==mask_hash(file))
  x <- as.data.table(read_parquet(file))
  stopifnot(nrow(x)==table$posttrim,all(diff(x$spot)>0L))
  x
}
