# 65_gst_young/section_65gy02_end_counts.R
# Does counting the aligned ends instead of positive-TLEN insert spans
# reproduce the per-library signals in the adult and P13 regions?
# Unit    One paired observation represented by at least one aligned end.
# Inputs  65ga01 alignment paths and 65gy01 SAFs. Requires featureCounts 2.1.1.
# Outputs 65_gst_young/tables/ aligned_ends_{adult,p13}.tsv and summary files,
#         plus the ordered library list featurecounts_order.tsv.
# From research/R on EC2 run   Rscript 65_gst_young/section_65gy02_end_counts.R

source("65_gst_runs/input_tables.R")
tool <- Sys.getenv("FEATURECOUNTS","/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts")
threads <- as.integer(Sys.getenv("GST_FC_THREADS","3"))
lib <- gst_libraries()
lib <- lib[order(lib$bam,method="radix"),]
selected <- strsplit(Sys.getenv("GST_END_SETS","adult,p13"),",",fixed=TRUE)[[1]]
stopifnot(all(selected %in% c("adult","p13")),all(file.exists(lib$bam)),file.exists(tool))
cat("Counting paired reads with",system2(tool,"-v",stdout=TRUE,stderr=TRUE),"\n")

# 1. The adult independent check used every GST BAM. The P13 check
# took only the 14 primary adult libraries and 10 P13 libraries.
p13 <- lib$batch %in% c("250724","250917","260226")
stopifnot(sum(p13)==24L)
order <- data.frame(lib[c("track","bam","lib","group","genotype","stage","role")],p13)
write_precise(order,file.path(young_tables,"featurecounts_order.tsv"))
print(with(order,table(group,p13)))

# 2. Require both mates mapped on compatible chromosomes, MAPQ ≥15
# on at least one end and at least one aligned base touching a feature.
# Retain duplicates. Each pair contributes to every feature it overlaps,
# including the separate whole-chromosome features in the first SAF.
for (set in selected) {
  paths <- if (set=="adult") lib$bam else lib$bam[p13]
  saf <- file.path(young_tables,if(set=="adult") "adult_regions_plus_whole.saf" else "p13_windows.saf")
  output <- file.path(young_tables,paste0("aligned_ends_",set,".tsv"))
  temporary <- tempfile("featurecounts_",tmpdir=tempdir())
  stopifnot(dir.create(temporary),file.exists(saf))
  arguments <- c("-F","SAF","-a",saf,"-o",output,"-p","--countReadPairs","-B","-C","-Q","15",
                 "-O","--minOverlap","1","-T",threads,"--tmpDir",temporary,paths)
  cat(tool,paste(arguments,collapse=" "),"\n")
  status <- system2(tool,shQuote(arguments))
  if (status!=0L) stop("Failed counting ",set," with exit code ",status)
  observed <- data.table::fread(output,skip=1,sep="\t",check.names=FALSE)
  input <- data.table::fread(saf)
  stopifnot(identical(observed$Geneid,input$GeneID),identical(names(observed)[-(1:6)],paths))
  cat("Saved",nrow(observed),"features and",length(paths),"libraries to",output,"\n")
}
