source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/four_marks.R")
source("29_coding/gene_regions.R")
ref <- file.path(reference,"rebalance")
# Identical coordinates, tile validity, gaps, array order and
# every integer count. Permit 1e-12 on PC1 text parsing and
# native/log averages. Raw individual tile heights must be exact.
read_both <- function(name,folder=ref) {
  current <- readRDS(file.path(out,paste0(name,".rds")))
  prior <- as.data.table(read_parquet(file.path(folder,paste0(name,".parquet"))))
  stopifnot(identical(current$landmark,prior$landmark))
  if (!setequal(names(current),names(prior))) {
    print(setdiff(names(current),names(prior)))
    print(setdiff(names(prior),names(current)))
    stop(name)
  }
  list(current=current,prior=prior)
}
sources <- new("flank_tracks.tsv")
compare_tables("29mr16_sheet",sources,record(ref,"flank_tracks.tsv"),"track")
x <- read_both("flank_tiles_3_10")
compare_tables("29mr16_tiles",x$current,x$prior,c("rowid","offset"),
          grep("^(e_)?pc_(ctrl|mut)",names(x$current),value=TRUE),1e-12)
for (name in c("flank_3_10","flanks")) {
  x <- read_both(name)
  continuous <- mr_fields(x$current,c("start","end","center","expected_tiles","valid_tiles","hidden_bp",
                                    "artifact","cre","gap","pc_tiles","e_pc_tiles"))
  compare_tables(paste0("29mr17_",name),x$current,x$prior,c("landmark","region","side"),continuous,1e-12,1e-13)
}
compare_tables("29mr17_coverage",new("flank_qc.tsv"),record(ref,"flank_qc.tsv"),c("region","side"))
verify_files <- function(path,name,field) {
  x <- record(path,name)
  files <- file.path(path,x[[field]])
  stopifnot(all(file.size(files)==x$size),all(fingerprint(files)==x$sha256))
}
for (path in c(ref,out)) verify_files(path,"flank_sources.tsv","file")
for (phase in c("initial","ub")) {
  folder <- if (phase=="initial") ref else file.path(replay,"counts")
  name <- paste0("flank_libraries_",phase,".tsv")
  # RNA effective depths passed through 15-significant-digit TMM
  # text previously. A relative error of 1e-13 is 20 times that
  # rounding unit and still far below one fragment.
  compare_tables(paste0("29mr18_",phase,"_libraries"),new(name,chars="collection"),
            record(folder,name,chars="collection"),"key","denominator",1e-10,1e-13)
  name <- paste0("flank_counts_",phase)
  x <- read_both(name,folder)
  stopifnot(identical(names(x$current),names(x$prior)))
  compare_tables(paste0("29mr18_",phase),x$current,x$prior,c("landmark","region","side"))
  for (path in c(folder,out)) verify_files(path,paste0(name,"_inventory.tsv"),"name")
}
cat("Both flank releases checked, including source receipts.\n")
