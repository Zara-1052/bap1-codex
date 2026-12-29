# Rscript verification/external/segment_parsing.R
# The fresh TSVs are byte-identical to the segment files. Is the first
# difference in a mean caused by parsing the TSV with pandas vs fread?
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
current <- readRDS(file.path(tables,"regions.rds"))
archive <- read_parquet(file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/valleys/regions.parquet"))
files <- read_tsv(file.path(tables,"segments_all.tsv"))
files <- files[order(files$chrom,method="radix"), ]
pd <- reticulate::import("pandas", convert=FALSE)
columns <- c("chrom","start","end","pmeth","site_mean")
historical <- dplyr::bind_rows(lapply(files$file,function(file) {
  path <- file.path("44_valleys/segments",file)
  reticulate::py_to_r(pd$read_csv(path,sep="\t",usecols=as.list(columns)))
}))
stopifnot(all(historical$chrom==current$chrom),all(historical$start==current$start),
          all(historical$end==current$end))
fields <- c("pmeth","site_mean")
examples <- lapply(fields,function(field) {
  v <- current[[field]]
  h <- historical[[field]]
  changed <- which(v!=h)
  worst <- which.max(abs(v-h))
  print(data.frame(id=current$id[worst],field,R=sprintf("%.17g",v[worst]),parser=sprintf("%.17g",h[worst])))
  data.frame(field,changed=length(changed),above_criterion=sum(abs(v-h)>1e-14*abs(h)),
             largest=max(abs(v-h)),cross_10=sum((v<=.1)!=(h<=.1)),cross_15=sum((v<=.15)!=(h<=.15)))
})
stats <- dplyr::bind_rows(examples)
print(stats)
data.table::fwrite(stats,"verification/external/44c_precision.tsv",sep="\t")
replay <- current
replay[fields] <- historical[fields]
save_comparison(compare_tables(replay,archive,"historical_parser"),
                "verification/external/44c_replay.tsv")
