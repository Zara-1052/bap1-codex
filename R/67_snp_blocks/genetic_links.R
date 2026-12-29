# 67_snp_blocks/genetic_links.R
# Return the measured dosage and a stricter version used only when
# asking whether two libraries could have come from the same animal.
# The original search includes chrX. Its later autosomal summary does not.
dosage_matrices <- function(windows,ids,earlier=FALSE) {
  keys <- unique(windows[c("chrom","mb")])
  keys <- keys[order(keys$chrom,keys$mb,method="radix"),]
  rownames(keys) <- NULL
  positions <- function(d) paste(d$chrom,d$mb,sep=":")
  i <- match(positions(windows),positions(keys))
  j <- match(windows$lib,ids)
  stopifnot(!anyNA(i),!anyNA(j),!anyDuplicated(cbind(i,j)))
  values <- function(x) {
    result <- matrix(NA_real_,nrow(keys),length(ids),dimnames=list(positions(keys),ids))
    result[cbind(i,j)] <- x
    result
  }
  measured <- if (earlier) windows$reads_all_sites>=20 else windows$shared_site_reads>=10
  dose <- windows$dose
  dose[!measured] <- NA_integer_
  confident <- with(windows,(state!="B6" & het_vs_B6>20 & abs(hom_vs_het)>20) |
                               (state=="B6" & het_vs_B6< -20))
  strict <- dose
  strict[!confident] <- NA_integer_
  d <- values(dose)
  c <- values(strict)
  any_library <- rowSums(!is.na(d))>0L
  any_confident <- rowSums(!is.na(c))>0L
  # When entire rows drop out, pandas unstack orders the remaining
  # megabase levels by first appearance in the sorted grouped table.
  # Preserve this order for the displayed list of discordant windows.
  # Never rely on it to define physical adjacency.
  pivot_order <- function(keep) {
    k <- which(keep)
    level <- match(keys$mb[k],unique(keys$mb[k]))
    k[order(keys$chrom[k],level,method="radix")]
  }
  measured_rows <- pivot_order(any_library)
  confident_rows <- pivot_order(any_confident)
  list(keys=keys[measured_rows,],dose=d[measured_rows,,drop=FALSE],
       depth=values(windows$shared_site_reads)[measured_rows,,drop=FALSE],
       confident=c[confident_rows,,drop=FALSE])
}

# Consider only windows with strict calls in both libraries. The
# denominator for disagreement is non-B6 in either library, not all
# jointly measured windows. Retain up to 12 discordant coordinates.
compare_libraries <- function(a,b,ids,dose) {
  measured <- which(!is.na(dose[,a]) & !is.na(dose[,b]))
  if (!length(measured)) return(NULL)
  x <- dose[measured,a]
  y <- dose[measured,b]
  either <- sum(x>0 | y>0)
  different <- x!=y
  loci <- rownames(dose)[measured[different]]
  data.frame(lib1=ids[a],lib2=ids[b],joint_confident_windows=length(measured),
     nonB6_either=either,dose_discordant=sum(different),disc_frac_of_nonB6=sum(different)/max(either,1),
     carrier_discordant=sum((x>0)!=(y>0)),discordant_windows=paste(head(loci,12),collapse=","))
}
metadata_match <- function(pairs,libraries) {
  a <- libraries[match(pairs$lib1,libraries$lib),]
  b <- libraries[match(pairs$lib2,libraries$lib),]
  compatible <- function(x,y) is.na(x) | is.na(y) | x==y
  a$genotype==b$genotype & compatible(a$collection_date,b$collection_date) & compatible(a$sex,b$sex)
}

# Use transitive connected components, without treating linked marks
# as separate observations. The animal number depends only on the
# first listed library of each component in the original assay order.
link_animals <- function(pairs,libraries,matrix,cutoff=.10,metadata=TRUE) {
  genetic <- pairs$nonB6_either>=20 & pairs$dose_discordant<=3 &
             pairs$disc_frac_of_nonB6<=cutoff
  keep <- genetic & (!metadata | pairs$metadata_compatible)
  ids <- libraries$lib
  group <- setNames(seq_along(ids),ids)
  for (i in which(keep)) {
    x <- group[pairs$lib1[i]]
    y <- group[pairs$lib2[i]]
    group[group==x] <- y
  }
  members <- split(ids,group)
  first <- vapply(members,"[","",1L)
  members <- members[order(first,method="radix")]
  names(members) <- sprintf("A%02d",seq_along(members))
  collapse <- function(x) {
    y <- sort(unique(x[!is.na(x)]),method="radix")
    if (length(y)) paste(y,collapse=",") else NA_character_
  }
  result <- do.call(rbind,lapply(names(members),function(name) {
    ids <- members[[name]]
    rows <- libraries[match(ids,libraries$lib),]
    groups <- unique(rows$genotype)
    label <- if (length(groups)==1L) groups else paste0("CONFLICT:",paste(sort(groups),collapse="/"))
    observed <- matrix$dose[,ids,drop=FALSE]
    data.frame(animal=name,libraries=paste(ids,collapse=","),n_libraries=length(ids),
       genotype=label,assays=collapse(rows$assay),collection_dates=collapse(rows$collection_date),
       sexes=collapse(rows$sex),nonB6_windows=sum(rowSums(observed>0,na.rm=TRUE)>0))
  }))
  list(animals=result,members=members,genetic=genetic,kept=keep)
}

# Take one library per animal per window, with greatest shared-site
# depth among measured libraries. For a tie keep its first occurrence.
consensus_by_animal <- function(matrix,members) {
  dose <- matrix$dose
  choose <- values <- matrix(NA_real_,nrow(dose),length(members),
                              dimnames=list(rownames(dose),names(members)))
  tied <- matrix(FALSE,nrow(dose),length(members),dimnames=dimnames(values))
  for (animal in names(members)) {
    ids <- members[[animal]]
    support <- matrix$depth[,ids,drop=FALSE]
    arm <- dose[,ids,drop=FALSE]
    support[is.na(arm)] <- -1
    best <- max.col(support,ties.method="first")
    take <- cbind(seq_len(nrow(arm)),best)
    used <- support[take]>=0
    tied[,animal] <- used & rowSums(support==support[take])>1L
    values[used,animal] <- arm[take][used]
    choose[used,animal] <- match(ids[best[used]],colnames(dose))
  }
  list(dose=values,selected=choose,tied=tied,library_order=colnames(dose))
}
