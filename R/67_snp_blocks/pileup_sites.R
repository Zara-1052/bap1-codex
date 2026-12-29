# 67_snp_blocks/pileup_sites.R
# The independent bit order puts all classical strains first. The
# same positions are stored in chromosome files by 67d. Use v_mask,
# not the original mask, whenever a verifier bit is tested.
review_order <- function(panel) {
  b6 <- c("C57BL_6NJ","C57BL_10J")
  strains <- c(setdiff(panel$strain,b6),b6)
  setNames(bitwShiftL(1L,seq_along(strains)-1L),strains)
}

# The exact local ranges use 1-based positions. Return one logical
# vector for each observed pileup list and each diagnostic BED.
review_targets <- function(sites,bits) {
  classical <- !sites$labN & !sites$b6sub_alt
  autosomal <- sites$chrom!="chrX"
  regional <- with(sites,(chrom=="chr8" & pos1>28e6 & pos1<=75e6) |
                          (chrom=="chr14" & pos1>28e6 & pos1<=35e6))
  union <- regional & !sites$labN
  all11 <- classical & sites$n_classical==11L
  informative <- sum(bits[c("129S1_SvImJ","129P2_OlaHsd","129S5SvEvBrd")])
  alt129 <- bitwAnd(sites$mask,informative)>0L
  ref129 <- with(sites,chrom=="chr14" & pos1>30e6 & pos1<=32e6) & classical & alt129
  b6n <- !sites$labN & sites$mask==bits[["C57BL_6NJ"]]
  list(shared11=all11,ref129_chr14=ref129,b6nj_private=b6n,regional_positions=union,
       regional_first=union & all11,k6_autosomal=autosomal & classical & sites$n_classical>=6L,
       private1=autosomal & classical & sites$n_classical==1L)
}

# Read one chromosome with the verifier's names and bit order.
sites_for_review <- function(folder,chr) {
  x <- readRDS(file.path(folder,paste0(chr,".rds")))
  data.frame(chrom=chr,pos1=x$pos1,ref=x$ref,alt=x$alt,
             mask=x$v_mask,n_classical=x$n_classical,labN=x$labN,b6sub_alt=x$b6sub_alt)
}
# A position contributes one row even when multiple reads support it.
# Keep third bases explicit. No duplicate key or unmatched pileup can
# disappear in the join.
assign_alleles <- function(d,sites,id) {
  key <- function(x) paste(x$chrom,x$pos1,sep=":")
  j <- match(key(d),key(sites))
  if (anyNA(j)) stop("Unregistered pileup ",key(d)[which(is.na(j))[1]]," in ",id)
  stopifnot(!anyDuplicated(d[c("chrom","pos1")]),!anyDuplicated(sites[c("chrom","pos1")]))
  letters <- c("A","C","G","T")
  bases <- as.matrix(d[letters])
  result <- sites[j,,drop=FALSE]
  rownames(result) <- NULL
  result$lib <- rep(id,nrow(result))
  result$nref <- bases[cbind(seq_len(nrow(d)),match(result$ref,letters))]
  result$nalt <- bases[cbind(seq_len(nrow(d)),match(result$alt,letters))]
  result$n <- result$nref+result$nalt
  result$noth <- rowSums(bases)-result$n
  stopifnot(!anyNA(result$n),all(result$noth>=0L))
  result
}
