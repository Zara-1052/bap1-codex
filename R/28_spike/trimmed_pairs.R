# 28_spike/trimmed_pairs.R
# Inspect names and extract synchronized blocks from two FASTQs.
# Return counts and the first name, plus the positions of every sample
# in the streamed input when the 1,5,9,... scheme is used.

read_prefix <- function(files,output,limit=Inf,stride=1L,batch=20000L) {
  stopifnot(length(files)==2L,length(output)==2L,all(file.exists(files)),stride>=1L)
  input <- lapply(files,function(p) if(grepl("[.]gz$",p)) gzfile(p,"rt") else file(p,"rt"))
  streams <- lapply(output,file,open="wt")
  on.exit(invisible(lapply(c(input,streams),close)))
  name <- function(headers) {
    if (!all(startsWith(headers,"@"))) stop("Missing FASTQ header")
    sub("/[12]$","",sub("[[:space:]].*$","",substring(headers,2L)))
  }
  n <- selected <- mismatches <- 0L
  first <- NA_character_
  repeat {
    k <- min(batch,limit-n)
    if (k==0L) break
    block <- lapply(input,readLines,n=4L*k)
    lengths <- lengths(block)
    if (any(lengths%%4L!=0L) || lengths[1L]!=lengths[2L]) stop("Incomplete or unequal FASTQs at pair ",n+1L)
    if (!lengths[1L]) break
    headers <- seq.int(1L,lengths[1L],4L)
    a <- name(block[[1L]][headers])
    b <- name(block[[2L]][headers])
    if (!n) first <- a[1L]
    ok <- a==b
    if (!all(ok) && !mismatches) {
      index <- which(!ok)[1L]
      cat("First read-name disagreement at",n+index,a[index],b[index],"\n")
    }
    mismatches <- mismatches+sum(!ok)
    # Count records after trimming without resetting the phase at
    # block boundaries. Keep pairs 1, 5, 9 and so on for stride 4.
    rows <- headers[(n+seq_along(headers)-1L)%%stride==0L]
    lines <- as.vector(outer(0:3,rows,"+"))
    for (mate in 1:2) writeLines(block[[mate]][lines],streams[[mate]],useBytes=TRUE)
    n <- n+length(headers)
    selected <- selected+length(rows)
  }
  if ((is.finite(limit) && n!=limit) || mismatches>0L) stop(n," pairs and ",mismatches," name discrepancies")
  data.table(pairs=n,name_mismatches=mismatches,first_read=first,selected=selected)
}

# Use Bowtie2 for the two concordant passes and the unpaired local
# pass. The permissive mouse recheck on candidates is in 28p.
map_trimmed <- function(trimmed,subsample,reference,mouse,lib,dest,bin,threads) {
  bowtie <- paste(shQuote(file.path(bin,"bowtie2")),"-p",threads)
  samtools <- shQuote(file.path(bin,"samtools"))
  concordant <- "--dovetail --no-mixed --no-discordant -I 10 -X 700 --phred33"
  pair <- function(files) paste("-1",shQuote(files[1L]),"-2",shQuote(files[2L]))
  commands <- c(
    nonmouse=paste(bowtie,concordant,"--no-unal -x",shQuote(file.path(reference,"nonmouse")),pair(trimmed)),
    mouse_sub=paste(bowtie,concordant,"-x",shQuote(mouse),pair(subsample)),
    vectors=paste(bowtie,"--local --no-unal --phred33 -x",shQuote(file.path(reference,"vectors")),
                        "-U",shQuote(paste(trimmed,collapse=","))))
  for (pass in names(commands)) {
    # The original mouse BAM contains mapped primary proper pairs only.
    # Preserve that storage rule, and retain every non-mouse hit.
    flags <- if(pass=="mouse_sub") "-f 2 -F 0x900" else ""
    bam <- file.path(dest,paste0(lib,".",pass,".bam"))
    cmd <- paste(commands[pass],"|",samtools,"view -b",flags,"-o",shQuote(bam),"-")
    cat(cmd,"\n")
    if (system2("bash",c("-o","pipefail","-c",shQuote(cmd)))!=0L) stop(pass," failed for ",lib)
  }
}
