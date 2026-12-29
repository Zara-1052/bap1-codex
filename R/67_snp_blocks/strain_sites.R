# 67_snp_blocks/strain_sites.R
# One row per PASS, homozygous alternate SNP, retaining the two
# inspection rules separately. A one-character ALT cannot be a list.
# Positive positions are GRCm38 VCF coordinates, still 1-based here.
read_strain <- function(path,bit,chromosomes) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  accepted <- list()
  repeat {
    lines <- readLines(stream,n=125000L)
    if (!length(lines)) break
    lines <- lines[!startsWith(lines,"#")]
    if (!length(lines)) next
    fields <- data.table::tstrsplit(lines,"\t",fixed=TRUE,keep=c(1,2,4,5,7,9,10))
    chromosome <- match(fields[[1]],chromosomes)
    pos <- as.integer(fields[[2]])
    ref <- fields[[3]]
    alt <- fields[[4]]
    single <- !is.na(chromosome) & fields[[5]]=="PASS" & nchar(ref)==1L & nchar(alt)==1L
    if (!any(single)) next
    format <- fields[[6]][single]
    sample <- fields[[7]][single]
    # The first reader assumed GT first and FI last.
    original <- grepl("^1/1:.*:1$|^1/1:1$",sample) &
                ref[single] %in% c("A","C","G","T") & alt[single] %in% c("A","C","G","T")
    # The verifier locates both fields by name in each FORMAT.
    named <- logical(length(sample))
    for (layout in unique(format)) {
      subset <- which(format==layout)
      position <- match(c("GT","FI"),strsplit(layout,":",fixed=TRUE)[[1]])
      if (anyNA(position)) next
      calls <- data.table::tstrsplit(sample[subset],":",fixed=TRUE,fill="")
      if (max(position)>length(calls)) next
      named[subset] <- calls[[position[1]]]=="1/1" & calls[[position[2]]]=="1"
    }
    include <- original | named
    if (!any(include)) next
    index <- which(single)[include]
    accepted[[length(accepted)+1L]] <- data.table::data.table(ci=chromosome[index]-1L,
      pos1=pos[index],ref=ref[index],alt=alt[index],mask=bit,
      positional=original[include],named=named[include])
  }
  data.table::rbindlist(accepted)
}

# Collapse all strains at a position, keeping one bit per strain.
# An inconsistent reference or ALT does not enter the original table.
# The verifier checked ALT conflicts and then tested the FASTA bases.
combine_strains <- function(rows,rule) {
  d <- data.table::copy(rows[which(rows[[rule]])])
  data.table::setorder(d,pos1)
  group <- data.table::rleid(d$pos1)
  first <- which(!duplicated(group))
  end <- c(first[-1L]-1L,nrow(d))
  if (anyDuplicated(d,by=c("pos1","mask"))) {
    repeated <- d[duplicated(d,by=c("pos1","mask"))]
    print(head(repeated))
    stop("Repeated strain membership before bit addition")
  }
  bad_alt <- d$alt!=d$alt[first[group]]
  bad_ref <- d$ref!=d$ref[first[group]]
  mask <- rowsum(d$mask,group,reorder=FALSE)[,1]
  remove <- bad_alt | (rule=="positional" & bad_ref)
  conflict <- tabulate(group[remove],nbins=length(first))>0L
  one <- data.frame(pos1=d$pos1[first],ref=d$ref[first],alt=d$alt[first],mask=mask,
                    strains=end-first+1L,conflict)
  one
}
# Read one chromosome at a time. ASCII values keep base comparisons
# independent of DNAString's internal alphabet codes.
sequence_bases <- function(path,chrom,pos) {
  region <- GenomicRanges::GRanges(chrom,IRanges::IRanges(1L,max(pos)))
  seq <- Rsamtools::scanFa(path,region)[[1]]
  rawToChar(charToRaw(as.character(seq))[pos],multiple=TRUE)
}
bit_count <- function(mask,bits) {
  total <- integer(length(mask))
  for (bit in bits) total <- total+as.integer(bitwAnd(mask,bit)>0L)
  total
}
