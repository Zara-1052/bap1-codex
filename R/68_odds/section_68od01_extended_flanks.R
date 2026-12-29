# 68_odds/section_68od01_extended_flanks.R
# Can two more bases on either side of a matched CpG explain the strand contrast?
# Unit: a ten- or twelve-base forward context, anchored at an eligible mm10 CpG.
# Inputs: 68ns02 sites, 04a mm10 identities, 68a mm39 2bit file and 68b orientation.
# Outputs: 68_odds/tables/extended.tsv, outer.rds and outer_probes.tsv.gz.
# Working directory: research/R
# Rscript 68_odds/section_68od01_extended_flanks.R

source("68_orientation/oriented_rates.R")
source("68_nanopore/reference_blocks.R")
folder <- "68_odds/tables"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
sites <- tail_sites()
profile <- read_preferences()
genome <- file.path(nano_downloads,"mm39.2bit")
manifest <- read.delim(file.path(nano_tables,"downloads.tsv"))
stopifnot(digest::digest(file=genome,algo="sha256")==manifest$sha256[manifest$name==basename(genome)])
index <- two_bit_index(genome)
hashes <- read.delim("04_reference/tables/sequence.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
bases <- charToRaw("ACGT")
digits <- rep(-1L,256)
digits[1L+as.integer(bases)] <- 0:3

extend <- function(chr) {
  # 1. Start from the exact central eight bases. The partner of the
  # plus C at offset zero is at offset one. An inverted map exchanges
  # these positions, so offset j maps to 1-j on the target.
  mm10 <- reference_bytes(chr)
  stopifnot(digest::digest(mm10,algo="sha256",serialize=FALSE)==hashes$sha_full[hashes$chrom==chr])
  mm39 <- read_two_bit(index,chr)
  map <- read_nano_map(chr)
  use <- which(sites$chrom==match(chr,autosomes))
  p <- sites$pos[use]
  hit <- match(p,map$pos10)
  q <- map$pos39[hit]
  reverse <- map$strand[hit]<0
  stopifnot(all(map$visible[hit]),all(q==sites$pos39[use]),all(reverse==sites$inverted[use]),
            min(p,q)>=5,max(p)+6<length(mm10),max(q)+6<length(mm39$bases))

  # 2. Add one ordered base pair at a time. Keep -1 for an unknown
  # or discordant flank. The original 8-mer is the low six base-4
  # digits because the central CG never varies.
  code <- sites$words[use]
  exact <- rep(TRUE,length(use))
  expanded <- list()
  for (depth in 4:5) {
    outer <- list()
    for (offset in c(-depth,1L+depth)) {
      a <- digits[1L+as.integer(mm10[p+offset+1L])]
      b <- digits[1L+as.integer(mm39$bases[q+ifelse(reverse,1L-offset,offset)+1L])]
      b[reverse] <- 3L-b[reverse]
      exact <- exact & a>=0L & a==b
      outer[[length(outer)+1L]] <- a
    }
    code <- code+as.integer(4^(2*(depth-1)))*(4L*outer[[1]]+outer[[2]])
    stopifnot(all(code[exact]%%4096==sites$words[use[exact]]),max(code[exact])<4^(2*depth))
    expanded[[paste0("w",depth*2+2)]] <- replace(code,!exact,-1L)
  }
  unmasked <- exact & !masked_bases(mm39$soft,q-5L,q+7L)
  # 3. Decode the full sequences afresh for every 257th exact site.
  # Compare the two references and a direct ten-digit code.
  j <- which(exact)[seq(1,sum(exact),by=257)]
  probe <- lapply(j,function(k) {
    s <- rawToChar(mm10[(p[k]-4L):(p[k]+7L)])
    other <- rawToChar(mm39$bases[(q[k]-4L):(q[k]+7L)])
    if (reverse[k]) other <- chartr("ACGT","TGCA",paste0(rev(strsplit(other,"")[[1]]),collapse=""))
    b <- charToRaw(s)[c(1,12,2,11,3,4,5,8,9,10)]
    value <- sum((match(b,bases)-1L)*4^(9:0))
    stopifnot(s==other,substr(s,3,10)==profile$words[1+sites$words[use[k]]],value==code[k])
    data.frame(chrom=chr,pos=p[k],target=q[k],inverted=reverse[k],word=s,value)
  })
  counts <- data.frame(chrom=chr,sites=length(use),inversions=sum(reverse),
         exact10=sum(expanded$w10>=0),exact12=sum(exact),unmasked12=sum(unmasked))
  print(counts)
  list(support=counts,probe=dplyr::bind_rows(probe),w10=expanded$w10,w12=expanded$w12,unmasked=unmasked)
}
parts <- parallel::mclapply(autosomes,extend,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
extended <- dplyr::bind_rows(lapply(parts,"[[","support"))
probes <- dplyr::bind_rows(lapply(parts,"[[","probe"))
full <- function(field) unlist(lapply(parts,"[[",field),use.names=FALSE)
outer <- list(w10=full("w10"),w12=full("w12"),unmasked=full("unmasked"))
stopifnot(all(lengths(outer)==length(sites$words)),all(outer$w12<0 | outer$w10>=0))
saveRDS(outer,file.path(folder,"outer.rds"))
write_precise(extended,file.path(folder,"extended.tsv"))
write_precise(probes,file.path(folder,"outer_probes.tsv.gz"))
cat("Saved",nrow(probes),"probes and",sum(extended$sites),"extended site codes in",folder,"\n")
