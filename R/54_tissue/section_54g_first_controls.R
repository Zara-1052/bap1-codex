# 54_tissue/section_54g_first_controls.R
# What first suggested incomplete protection, and do the two read exports agree?
# Unit: a candidate fragment and its individual cytosine observations.
# Inputs: 54f, two retained ENA pilot call tables and SRA candidate reads.
# Outputs: 54_tissue/tables/gu_first_{hits,cg,exports}.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54g_first_controls.R

source("shared/formats.R")
source("shared/precision.R")
source("54_tissue/control_placements.R")
tables <- "54_tissue/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- file.path(work,"retained/sequence")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
ref <- control_reference(file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa"))
pilot <- read.delim(file.path(tables,"gu_prefix_first.tsv"))
runs <- unique(pilot$run)
first <- readRDS(file.path("54_tissue/calls",paste0(runs[1],"_prefix.rds")))
stopifnot(runs[1]=="SRR16892995")

# 1. During transfer the first 500,000 spots of the sorted WT
# suggested lower retention. Only four paired pUC19 fragments
# contributed. Reproduce that earlier question before the full analysis.
early <- subset(first$fragments,spot<=500000)
hits <- data.frame(run=runs[1],pairs=500000,name=ref$name,reverse=ref$reverse,
           hit1=tabulate(early$first,4L),hit2=tabulate(early$second,4L),
           paired=tabulate(early$first[early$accepted],4L))
calls <- subset(first$calls,spot<=500000 & cg==1 & phred>=20 & cycle>=10 & cycle<=140)
initial <- calls[!duplicated(calls[c("spot","offset")]), ]
print(hits)
print(aggregate(cbind(kept=retained,total=rep(1L,nrow(initial)))~name+reverse,initial,sum))
write_precise(hits,file.path(tables,"gu_first_hits.tsv"))
write_precise(initial,file.path(tables,"gu_first_cg.tsv"))

# 2. Check calls by directly building each fragment and tracing the
# forward base and reverse-complemented end through its read cycles.
# Placement is supplied here. This is a second way to score the same bases.
direct_calls <- function(run,placements) {
  prefix <- file.path(retained,"em_ranges",paste0(run,"_prefix"))
  records <- lapply(1:2,function(k)
     matrix(readLines(file.path(prefix,paste0("raw_",k,".fq"))),ncol=4,byrow=TRUE))
  stopifnot(identical(records[[1]][,1],records[[2]][,1]))
  spot <- as.integer(sub(".*[.]","",records[[1]][,1]))
  z <- placements[placements$spot<=750000 & !duplicated(placements$spot), ]
  data.table::rbindlist(lapply(seq_len(nrow(z)),function(i) {
    hit <- z[i, ]
    j <- match(hit$spot,spot)
    strand <- which(ref$name==hit$name & ref$reverse==hit$reverse)
    n <- ref$n[strand]
    seq <- ref$bases[strand]
    fragment <- substr(paste0(seq,seq),hit$start+1,hit$start+hit$length)
    size <- min(nchar(fragment),151L)
    templates <- c(substr(fragment,1,size),reverse_bases(substr(fragment,nchar(fragment)-size+1,nchar(fragment))))
    data.table::rbindlist(lapply(1:2,function(m) {
      ref_c <- c("C","G")[m]
      read <- strsplit(records[[m]][j,2],"",fixed=TRUE)[[1]][seq_len(size)]
      template <- strsplit(templates[m],"",fixed=TRUE)[[1]]
      ok <- which(template==ref_c & read %in% c(ref_c,c("T","A")[m]))
      cycle <- ok-1L
      offset <- if (m==1) cycle else hit$length-1L-cycle
      p <- (hit$start+offset) %% n
      base <- if (hit$reverse==1) n-1-p else p
      next_base <- (p+1) %% n+1
      data.frame(spot=rep(hit$spot,length(ok)),mate=rep(m,length(ok)),cycle,offset,pos0=base,
        cg=as.integer(substring(seq,next_base,next_base)=="G"),
        retained=as.integer(read[ok]==ref_c),phred=utf8ToInt(records[[m]][j,4])[ok]-33L)
    }))
  })) |> as.data.frame()
}

# 3. ENA preserved the original pilot calls, including base qualities.
# The earlier FASTQs are absent. The fresh call route starts with the
# corresponding SRA candidate reads. Compare each actual cycle.
compare_exports <- function(run) {
  sra <- readRDS(file.path("54_tissue/calls",paste0(run,"_prefix.rds")))$calls
  ena <- read_parquet(file.path(retained,"gu",paste0(run,"_calls.parquet")))
  by_read <- direct_calls(run,ena)
  subset <- ena[ena$spot<=750000,names(by_read)]
  stopifnot(nrow(subset)==nrow(by_read),nrow(sra)==nrow(ena))
  for (key in names(by_read)) if (!all(by_read[[key]]==subset[[key]])) stop(run," direct call ",key)
  for (key in setdiff(names(sra),"phred")) if (!all(sra[[key]]==ena[[key]])) stop(run," mismatch in ",key)
  data.frame(run,paired=length(unique(sra$spot)),matching_calls=nrow(sra),
   q_equal=sum(sra$phred==ena$phred),q20_equal=sum((sra$phred>=20)==(ena$phred>=20)),
   scored_directly=nrow(by_read))
}
exports <- do.call(rbind,lapply(runs,compare_exports))
print(exports)
write_precise(exports,file.path(tables,"gu_first_exports.tsv"))
cat("Saved first-block checks in",tables,"\n")
