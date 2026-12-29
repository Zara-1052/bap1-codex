# 44_valleys/section_44n_additional_fragments.R
# Which additional ubiquitin and alternative-assembly comparisons can be calculated?
# Unit: one public library and assembly at the same two panels as 46c.
# Inputs: 20a metadata, 46a peaks, public fragment Parquet files and completion records.
# Outputs: 44_valleys/extra_counts/ and tables/additional_fragments.tsv
# Working directory: research/R
# Rscript 44_valleys/section_44n_additional_fragments.R
# Optional branches of the archived code. Only base and me1 were reported.
# For new results from complete additional sets, run 44m again after this section.

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/count_midpoints.R")
tables <- "44_valleys/tables"
folder <- "44_valleys/extra_counts"
dir.create(folder,showWarnings=FALSE)
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
peaks <- readRDS("46_ring_dna/tables/peaks.rds")
public <- read.delim("20_fragments/tables/public_metadata.tsv",na.strings="NA")
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
data.table::setDTthreads(1L)

# 1. A full collection is required to reproduce the prespecified group.
# Show unavailable inputs individually. An incomplete panel cannot be
# assigned the missing samples' genotype or batch.
adult <- public %>% mutate(assay=sub("_(control|mutant)$","",xml_title)) %>%
  filter(assay %in% c("H2AK119ub_late","H3K27ac_late")) %>%
  transmute(sample=run_accession,name=public_name,assay,collection=collection_date,age,sex,
            gt=if_else(endsWith(xml_title,"_control"),"ctrl","mut"),stage="adult")
ub <- adult %>% filter(assay=="H2AK119ub_late") %>% mutate(set="ub",assembly="lab")
alternative <- adult %>% mutate(set=if_else(assay=="H2AK119ub_late","full_ub","full_ac"),assembly="full")
panel <- bind_rows(ub,alternative) %>%
  mutate(file=file.path(retained,if_else(assembly=="lab","fragments","masking/fragments"),paste0(sample,".parquet")),
         record=file.path("../investigations",if_else(assembly=="lab","fragments/results","masking/results/full"),
                          paste0(sample,"_complete.json")),
         count_file=file.path(folder,paste0(sample,"_",assembly,".rds")),
         present=file.exists(file) & file.exists(record)) %>%
  group_by(set) %>% mutate(complete_set=all(present),included=complete_set) %>% ungroup()
print(count(panel,set,present,complete_set))
print(filter(panel,!present) %>% select(set,sample,name,collection,gt))
stopifnot(sum(panel$set=="ub")==12L,sum(panel$set=="full_ac")==10L,sum(panel$set=="full_ub")==12L)

# 2. Recount all available libraries, including those in incomplete sets.
# Use the same coordinate convention and chromosome probes as 46c.
recount <- function(i) {
  row <- panel[i, ]
  if (!row$present) return(as.data.frame(row))
  meta <- jsonlite::fromJSON(row$record)
  source_hash <- digest::digest(file=row$file,algo="sha256")
  stopifnot(meta$label==row$name,meta$accession==row$sample,source_hash==meta$sha256)
  pairs <- read_parquet(row$file,c("ch","left","span","mapq"))
  stopifnot(!is.unsorted(pairs$ch),nrow(pairs)==meta$autosomes,sum(pairs$mapq>=30)==meta$mapq30)
  end <- c(0L,findInterval(1:19,pairs$ch))
  counts <- list()
  depth <- 0
  for (k in 1:19) {
    chr <- paste0("chr",k)
    selected <- which(peaks$chrom==chr)
    f <- pairs[(end[k]+1L):end[k+1L], ]
    result <- count_midpoints(f,peaks$center[selected],sizes[chr],3172L+k)
    depth <- depth+result$depth
    counts[[k]] <- data.frame(index=selected,result$summits)
  }
  stopifnot(depth["proper"]==nrow(pairs),depth["q30"]==meta$mapq30)
  joined <- bind_rows(counts) %>% arrange(index)
  stopifnot(identical(joined$index,seq_len(nrow(peaks))))
  y <- bind_cols(peaks[c("panel","row","chrom","center")],joined[-1])
  saveRDS(y,row$count_file)
  cat(row$sample,row$assembly,"unique fragments",depth["unique"],"\n")
  data.frame(row,source=source_hash,as.list(depth))
}
results <- parallel::mclapply(seq_len(nrow(panel)),recount,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) {print(panel[bad, ]);stop(results[[bad[1]]])}
data.table::fwrite(bind_rows(results),file.path(tables,"additional_fragments.tsv"),sep="\t",na="NA")
cat("Saved counts and missing-input register in",tables,"\n")
