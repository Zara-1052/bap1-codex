# 69_granule_dna/section_69gd04_verify_orientation.R
# Does each proposed event correspond to a compatible original fragment?
# Unit    A probe cytosine, before discarding contradictory fragments.
# Inputs  69gd03 proposed locations, same local probe reads and 04a reference.
# Outputs 69_granule_dna/tables/event_checks_{BS,all}.tsv and probe_overlaps.tsv.gz.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd04_verify_orientation.R

source("shared/precision.R")
source("69_granule_dna/paired_windows.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
blocks <- file.path(work,"retained/granule_dna/blocks")
tables <- "69_granule_dna/tables"
probes <- "69_granule_dna/probes"
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
genome <- granule_reference(fasta)
lanes <- read.delim(file.path(tables,"runs.tsv"))
rc <- function(s) chartr("ACGT","TGCA",stringi::stri_reverse(s))

# 1. Reconstruct each oriented fragment independently of the seed lookup.
# The reverse cytosine lies one base past the forward C when viewed
# on the forward reference. A cycle is always numbered on the raw mate.
check_lane <- function(run) {
  lane <- lanes[lanes$run==run,]
  reads <- decode_spots(readLines(file.path(blocks,run,"1","probe.tab")),151L,1L)
  x <- readRDS(file.path(probes,paste0(run,".rds")))$calls
  stopifnot(nrow(x)>500,!anyDuplicated(x[c("spot","mate","cycle")]),
            all(x$mate %in% 0:1),all(x$length %in% 74:1000))
  fragment <- vapply(seq_len(nrow(x)),function(i) {
    oriented_reference(genome[[x$chr[i]]],x$left[i],x$left[i]+x$length[i],x$reverse[i])
  },"")
  start <- x$left+x$offset
  reverse <- x$reverse==1L
  second <- x$mate==1L
  coordinate <- ifelse(reverse,lengths(genome)[x$chr]-start-2L,start)
  cycle <- ifelse(second,x$length-1L-x$offset,x$offset)
  sequence <- ifelse(second,reads$b[x$spot],reads$a[x$spot])
  quality <- ifelse(second,reads$qb[x$spot],reads$qa[x$spot])
  base <- substring(sequence,cycle+1L,cycle+1L)
  base[second] <- rc(base[second])
  q <- utf8ToInt(paste0(substring(quality,cycle+1L,cycle+1L),collapse=""))-33L
  valid <- x$cycle==cycle & x$pos==coordinate & q==x$quality & q>=20L &
           substring(fragment,x$offset+1L,x$offset+2L)=="CG" &
           base %in% c("C","T") & x$retained==(base=="C")
  if (!all(valid)) {
    print(x[which(!valid)[1],])
    stop("Unexpected position or base in ",run)
  }

  # 2. Check all 64 letters. The opposite mate supplies a separate
  # 24-base match in which genomic and observed C/T are interchangeable.
  lo <- ifelse(second,10L,6L)+25L*x$block
  hi <- lo+64L
  stopifnot(all(cycle>=lo+19L+x$mate & cycle<lo+44L+x$mate))
  motif <- substring(sequence,lo+1L,hi)
  motif[second] <- rc(motif[second])
  genomic <- substring(fragment,ifelse(second,x$length-hi,lo)+1L,ifelse(second,x$length-lo,hi))
  observed <- charToRaw(paste0(motif,collapse=""))
  expected <- charToRaw(paste0(genomic,collapse=""))
  matches <- observed==expected | (expected==charToRaw("C") & observed==charToRaw("T"))
  bad <- which(!matches)
  if (length(bad)) {
    print(x[(bad[1]-1L)%/%64L+1L,])
    stop("Window mismatch in ",run)
  }
  other <- ifelse(second,substr(reads$a[x$spot],27L,50L),rc(substr(reads$b[x$spot],31L,54L)))
  partner <- ifelse(second,substr(fragment,27L,50L),substring(fragment,x$length-53L,x$length-30L))
  stopifnot(all(nchar(motif)==64L & nchar(genomic)==64L),!any(grepl("N",other,fixed=TRUE)),
            all(chartr("C","T",other)==chartr("C","T",partner)))

  # 3. A second genomic placement disqualifies both mates. Identify
  # overlapping events after this exclusion and preserve discordant pairs.
  endpoints <- unique(x[c("spot","chr","reverse","left","length")])
  rejected <- unique(endpoints$spot[duplicated(endpoints$spot) | duplicated(endpoints$spot,fromLast=TRUE)])
  clean <- x[!x$spot %in% rejected,]
  repeated <- duplicated(clean[c("spot","pos")]) | duplicated(clean[c("spot","pos")],fromLast=TRUE)
  pairs <- clean[repeated,]
  stopifnot(all(table(paste(pairs$spot,pairs$pos))==2L),length(unique(clean$chr))==19L)
  agreement <- aggregate(retained~spot+pos,pairs,sum)
  disputed <- agreement$spot[agreement$retained==1L]
  details <- data.frame(run,pairs,disputed_spot=pairs$spot %in% disputed)
  counts <- data.frame(run,GSM=lane$gsm,channel=lane$channel,stage=lane$stage,example_pairs=nrow(reads),
          events_checked=nrow(x),agreeing_events=nrow(clean),overlap=nrow(agreement),
          mate_disagrees=length(disputed),excluded_pairs=length(rejected),
          reverse=sum(clean$reverse),forward=sum(1L-clean$reverse),
          positive=sum(clean$retained),negative=sum(1L-clean$retained))
  list(counts=counts,overlaps=details)
}

# 4. The earlier BS-only check included four of the eight lanes. It is a
# strict subset of this complete validation.
first <- check_lane(lanes$run[1])
print(first$counts)
print(head(first$overlaps))
results <- c(list(first),lapply(lanes$run[-1],check_lane))
counts <- do.call(rbind,lapply(results,"[[","counts"))
overlaps <- do.call(rbind,lapply(results,"[[","overlaps"))
print(counts)
print(overlaps[overlaps$disputed_spot,])
write_precise(counts[counts$channel=="BS",],file.path(tables,"event_checks_BS.tsv"))
write_precise(counts,file.path(tables,"event_checks_all.tsv"))
write_precise(overlaps,file.path(tables,"probe_overlaps.tsv.gz"))
cat("Saved",nrow(overlaps)/2,"overlaps from",sum(counts$example_pairs),"paired reads in",tables,"\n")
