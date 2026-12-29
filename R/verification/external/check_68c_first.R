# Rscript verification/external/check_68c_first.R
# Reproduce the original missing-namespace stop using the re-created probes.
# The archived program writes into its PROJ/results directory on success.
# Redirect that directory and both chain copies before executing the file.
source_file <- "../investigations/nanopore/provenance/initial/check_map.R"
id <- digest::digest(file=source_file,algo="sha256")
print(id)
private <- tempfile("earlier_mapping_")
dir.create(file.path(private,"results"),recursive=TRUE)
download <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/nanopore")
Sys.setenv(PROJ=private,DL=download,TMPDIR=private)
stopifnot(file.copy("68_nanopore/tables/mapping_check.tsv.gz",file.path(private,"results")))
for (direction in c("mm10ToMm39","mm39ToMm10")) {
  path <- paste0(direction,".over.chain")
  stopifnot(system2("gzip",c("-dc",file.path(download,paste0(path,".gz"))),
                     stdout=file.path(private,path))==0L)
}
failure <- tryCatch({sys.source(source_file,new.env()); ""},error=function(e) conditionMessage(e))
print(failure)
stopifnot(grepl("could not find function.*reverseComplement",failure))
cat("Earlier mapping check stopped before its report\n")
