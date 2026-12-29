# Confirm the old grid assertion by exact version and all recovered
# intermediate tables, including the previously evaluated withheld rows.
# Require every literal key, membership and focal split to agree.
# Neighbor averaging allows 1e-11 absolute for summation order.
source("verification/contacts/compare.R")
source("shared/formats.R")
study <- "../investigations/polycomb"
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
out <- "29_contacts/tables"
program <- readLines(file.path(study,"code/partners.py"))
recovered <- program[!grepl("The 5 kb input has a partial last bin",program,fixed=TRUE)]
recovered <- sub("((LENGTHS[chrom]+4999)//5000)//5","LENGTHS[chrom]//25000",recovered,fixed=TRUE)
sha <- digest::digest(paste0(paste(recovered,collapse="\n"),"\n"),serialize=FALSE,algo="sha256")
log <- readLines(file.path(study,"logs/contact_training_build.log"))
stopifnot(any(startsWith(log,sha)))
grid <- fread(file.path(out,"neighbor_grid.tsv"))
size <- grid[chrom=="chr1",original_full]
shape <- dim(readRDS("35_partners/tables/band25/P13_ice_chr1.rds")$oe)
message <- sprintf("AssertionError: ('chr1', %d, (%d, %d, %d))",size,shape[1],shape[2],shape[3])
stopifnot(message %in% log,size!=shape[1],grid[chrom=="chr1",bins]==shape[1])
print(message)
print(grid[bins!=original_full])
writeLines(recovered,"verification/contacts/29n01_failed.py.txt")
# Check all original input file identities including every map.
# This use of the original manifest is isolated from the R calculations.
sets <- c("training","holdout","all")
files <- rbindlist(setNames(lapply(sets,function(id) {
   fread(file.path(study,"results",paste0("contact_sources_",id,".tsv")))
}),sets),idcol="scope")
known <- unique(files[,.(source,size,sha256)])
known[,actual:=vapply(source,function(p)digest::digest(file=p,algo="sha256"),"")]
stopifnot(!anyDuplicated(known$source),all(known$sha256==known$actual),all(file.size(known$source)==known$size))
fwrite(files,"verification/contacts/29n01_source_roles.tsv",sep="\t")
fwrite(known,"verification/contacts/29n01_sources.tsv",sep="\t")
focal <- readRDS(file.path(out,"neighbor_focal.rds"))
measurements <- readRDS(file.path(out,"neighbor_features.rds"))
contrasts <- readRDS(file.path(out,"neighbor_contrasts.rds"))
checks <- list()
for (group in sets) {
  chr <- if (group=="all") unique(focal$chrom) else unique(focal$chrom[focal$held==(group=="holdout")])
  expected <- function(prefix) as.data.table(read_parquet(file.path(folder,paste0(prefix,"_",group,".parquet"))))
  x <- expected("partner_features")
  y <- expected("partner_contrasts")
  a <- measurements[chrom %in% chr]
  b <- contrasts[chrom %in% chr]
  stopifnot(identical(names(x),names(a)),identical(names(y),names(b)))
  checks[[paste0(group," features")]] <- check_columns(a,x,paste(group,"weighted features"),
       exact=grep("^N[0-9]",names(x),value=TRUE),tolerance=1e-11)
  checks[[paste0(group," pairs")]] <- check_columns(b,y,paste(group,"favored partners"),
       exact=c("n","focal","favored_closer","other_closer"),tolerance=1e-11)
}
write_comparisons(checks,"29n14.tsv")
