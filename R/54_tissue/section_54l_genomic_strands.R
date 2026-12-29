# 54_tissue/section_54l_genomic_strands.R
# Does the sequence bias seen on pUC19 also appear on mouse DNA?
# Unit: opposing strands of a CpG in one P21 EM-seq library.
# Inputs: 54a roster, 53d–f words and exact flanks, retained mouse
# alignment events from the first 8M pairs per run. See 69 for the mapper.
# Outputs: 54_tissue/strands/chr*.rds and tables/strand_sources_all.tsv,
# genomic_strands_complete_sums.tsv.gz and genomic_moments.rds.
# Working directory: research/R
# Rscript 54_tissue/section_54l_genomic_strands.R

source("shared/geo_records.R")
source("shared/precision.R")
source("69_strand_index/strand_events.R")
source("53_sequence/word_grid.R")
source("54_tissue/genomic_pairs.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- file.path(work,"retained")
input <- file.path(retained,"sequence/em_genome")
output <- "54_tissue/strands"
tables <- "54_tissue/tables"
dir.create(output,showWarnings=FALSE)
libraries <- read.delim(file.path(tables,"gu_sequencing.tsv"))
genome <- read.delim("04_reference/tables/sequence.tsv")
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
scores <- read_preferences()
predictors <- strand_predictors(scores)

# 1. These sparse raw records precede deduplication, pairing and
# sequence-context selection. Confirm the genome, software and exact
# run IDs against each stored alignment receipt before using them.
source_files <- c(file.path(work,"reference_data/mm10.fa"),file.path(retained,"tet_reference/unique40.bin"),
      file.path(retained,"sequence/gu/genome"),file.path("../investigations/tet_reference/code",
       c("full_map.cpp","map40.cpp")),"../investigations/sequence/em_genome.py")
digests <- setNames(vapply(source_files,file_sha,""),basename(source_files))
receipts <- setNames(lapply(libraries$run,function(run)
    jsonlite::fromJSON(file.path(input,run,"complete.json"))),libraries$run)
for (i in seq_len(nrow(libraries))) {
  lib <- libraries[i, ]
  receipt <- receipts[[lib$run]]$input
  hashes <- unlist(receipt$genome_code)
  stopifnot(all(digests==hashes[match(names(digests),basename(names(hashes)))]),
       receipt$run==lib$run,receipt$md5==lib$md5,receipt$sra_url==lib$archive,
       receipt$spot_count==8000000,lib$spots>receipt$spot_count,lib$bases==302*lib$spots)
}

# 2. Follow one dyad in the sorted WT pilot. The position is that
# of the plus C even on reverse-strand reads. A zero insert means
# no compatible mate. Repeated observations are identified before
# using earlier or later blocks, separately for paired and single ends.
run <- "SRR16892995"
events <- decode_events(file.path(input,run,"chr19.ev"))
grid <- read_words("chr19")
trial <- opposite_strands(events,grid)
example <- trial$either[1, ]
position <- grid$pos[example$i]
print(events[events$position==position, ])
print(example)
print(predictors[grid$codes[example$i]+1L, ])

# 3. Use all concordant R1 observations on a strand if available.
# The corresponding R2 observations enter only if R1 has none. The
# other seven rules test this choice, deduplication, block and length.
measure_chromosome <- function(chr) {
  grid <- read_words(chr)
  same <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  length_bp <- genome$length[match(chr,genome$chrom)]
  source <- pairs <- summaries <- moments <- list()
  for (i in seq_len(nrow(libraries))) {
    sample <- libraries[i, ]
    run <- sample$run
    file <- file.path(input,run,paste0(chr,".ev"))
    digest <- file_sha(file)
    stopifnot(receipts[[run]]$sha256[[chr]]==digest)
    e <- decode_events(file)
    stopifnot(max(e$position)<length_bp-1L,identical(sort(unique(e$block)),0:15),all(e$insert<=1000L))
    source[[i]] <- data.frame(chrom=chr,run,spots=8000000,events=nrow(e),mate1=sum(e$mate==1L),
             plus=sum(e$strand==0L),partner=sum(e$insert>0L),bytes=file.size(file),sha256=digest)
    matched <- opposite_strands(e,grid)
    for (rule in names(matched)) {
      # 4. Require valid actual and shifted contexts and the cross-build
      # flank match. Use the within-dyad strand difference even when
      # the two fractions have different read denominators.
      stats <- paired_statistics(matched[[rule]],grid,same,predictors)
      label <- paste(run,rule)
      summaries[[label]] <- data.frame(chrom=chr,sample[c("run","material","genotype","rep")],
                          rule,stats$table,row.names=NULL)
      moments[[label]] <- stats$moment
      pairs[[label]] <- data.frame(pos0=grid$pos[matched[[rule]]$i],matched[[rule]],kept=stats$keep)
      if (rule=="either" && stats$table$n>200L) {
        for (model in strand_models) {
          use <- c("constant",model)
          direct <- lm.fit(stats$design[,use],stats$design[,"difference"])$coefficients
          fitted <- solve(stats$moment[use,use],stats$moment[use,"difference"])
          stopifnot(max(abs(direct-fitted))<1e-8)
        }
      }
    }
  }
  saveRDS(pairs,file.path(output,paste0(chr,".rds")))
  cat(chr,length(summaries),"run and rule combinations\n")
  list(inputs=dplyr::bind_rows(source),totals=dplyr::bind_rows(summaries),matrices=moments)
}
parts <- parallel::mclapply(auto,measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
inputs <- dplyr::bind_rows(lapply(parts,"[[","inputs"))
stats <- dplyr::bind_rows(lapply(parts,"[[","totals"))
moments <- unlist(lapply(parts,"[[","matrices"),recursive=FALSE,use.names=FALSE)
stopifnot(length(moments)==nrow(stats),all(stats$higher+stats$lower+stats$ties==stats$strong))
write_precise(inputs,file.path(tables,"strand_sources_all.tsv"))
write_precise(stats,file.path(tables,"genomic_strands_complete_sums.tsv.gz"))
saveRDS(moments,file.path(tables,"genomic_moments.rds"))
cat(sum(inputs$events),"events across",nrow(libraries),"runs. Saved results in",tables,"\n")
