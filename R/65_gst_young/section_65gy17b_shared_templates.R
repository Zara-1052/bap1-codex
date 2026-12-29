# 65_gst_young/section_65gy17b_shared_templates.R
# Does summing paired-end counts over peaks double count any templates?
# Unit    One aligned pair in at least one autosomal peak.
# Inputs  65gy04 adult region and end counts, original indexed GST BAMs.
# Outputs 65_gst_young/tables/ peak_union.saf, aligned_union.tsv, union_fragments.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_young/section_65gy17b_shared_templates.R

source("65_gst_runs/input_tables.R")
tool <- Sys.getenv("FEATURECOUNTS","/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts")
threads <- as.integer(Sys.getenv("GST_FC_THREADS","3"))
data <- read_gst("fc_counts.rds",young_tables)
lib <- read_gst("fc_libraries.tsv",young_tables)
d <- data$regions
up <- d$FDR<threshold & d$Fold>0
paths <- read_gst("featurecounts_order.tsv",young_tables)$bam
stopifnot(identical(lib$lib,colnames(data$adult)),identical(basename(paths),lib$bam))

# 1. A peak-specific assignment can appear more than once per
# molecule. Give every peak on a chromosome the same feature ID.
# A mapped nonchimeric pair then contributes at most once to that
# chromosome's peak union. Count adult gains as a separate feature.
feature <- function(label,rows) {
  data.frame(GeneID=paste0(label,"_",d$chrom[rows]),Chr=d$chrom[rows],
             Start=d$a[rows]+1L,End=d$b[rows],Strand="+")
}
saf <- rbind(feature("all",seq_len(nrow(d))),feature("gain",which(up)))
file <- file.path(young_tables,"peak_union.saf")
write.table(saf,file,sep="\t",quote=FALSE,row.names=FALSE)
print(table(saf$GeneID))

# 2. Hold the paired-end flags and MAPQ rule from 65gy02 fixed.
# Require both ends mapped and reject chimeras. An overlap of at
# least one aligned base assigns a template to a meta-feature.
result <- file.path(young_tables,"aligned_union.tsv")
temporary <- tempfile("featurecounts_union_",tmpdir=tempdir())
stopifnot(dir.create(temporary))
arguments <- c("-F","SAF","-a",file,"-o",result,"-p","--countReadPairs","-B","-C","-Q","15",
               "-O","--minOverlap","1","-T",threads,"--tmpDir",temporary,paths)
cat(tool,paste(arguments,collapse=" "),"\n")
status <- system2(tool,shQuote(arguments))
if (status!=0L) stop("Failed counting the adult union, exit code ",status)
grouped <- data.table::fread(result,skip=1,sep="\t",check.names=FALSE,data.table=FALSE)
stopifnot(identical(names(grouped)[-(1:6)],paths),setequal(grouped$Geneid,saf$GeneID))
matrix <- as.matrix(grouped[paths])
all_templates <- colSums(matrix[startsWith(grouped$Geneid,"all_"),])
gain_templates <- colSums(matrix[startsWith(grouped$Geneid,"gain_"),])
observations <- data.frame(lib=lib$lib,all_assignments=colSums(data$adult),all_templates,
                      gain_assignments=colSums(data$adult[up,]),gain_templates,row.names=NULL)
observations$overcount <- observations$all_assignments-observations$all_templates
observations$overcount_gain <- observations$gain_assignments-observations$gain_templates
stopifnot(all(observations$overcount>=observations$overcount_gain),all(observations$overcount_gain>=0))
print(observations)
write_precise(observations,file.path(young_tables,"union_fragments.tsv"))
cat("Saved repeated assignments and union counts in",young_tables,"\n")
