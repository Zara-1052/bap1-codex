# Rscript verification/external/check_56qrs.R
source("56_direction/within_word_odds.R")
source("verification/external/direction_checks.R")
panel <- paired_panel()
key <- c("series","rule","class_name","screen","omit","animal")
est <- c("series","rule","class_name","animal","metric")
tests <- list()
for (stage in discordant_series) {
  name <- paste0("discordant_",stage)
  cells <- readRDS(file.path(direction_tables,"discordant",paste0(stage,".rds")))
  captured <- read_tsv(file.path(direction_checks,name,"sites.tsv"))
  hashes <- vapply(seq_len(nrow(captured)),function(j) {
    info <- captured[j,]
    z <- cells[[paste(info$rule,info$mouse+1,info$class_name)]]
    take <- which(panel_mask(panel,info$group,info$screen)[z$site])
    stopifnot(length(take)==info$n)
    direction_hash(z$site[take]-1L,z$flip[take],z$word[take])
  },"")
  if (any(hashes!=captured$sha)) {print(head(captured[hashes!=captured$sha,]));stop("Selected rows or strands differ")}
  cat(stage,length(hashes),"ordered selections match including repeats\n")
  # Summed fractional contributions over up to a million observations
  # allow 1e-7. Weighted log ratios allow 1e-9. Require exact support,
  # shared words, sparsity decisions, overall signs and interval decisions.
  a <- paste0(name,"_counts")
  b <- paste0(name,"_estimates")
  oriented <- paste0(name,"_oriented")
  missing <- paste0(name,"_missing.tsv")
  tests[[a]] <- direction_file(a,name,c(key,"group"),1e-7,0,c("n","one","plus"))
  tests[[b]] <- direction_file(b,name,key,1e-9,1e-11,c("shared_motifs","shared_pairs"))
  tests[[name]] <- direction_file(name,name,est,1e-9,1e-11,character(),c("value","lo","hi"))
  tests[[oriented]] <- direction_file(oriented,name,c(est,"group"),1e-9,1e-11,character(),c("value","lo","hi"))
  stopifnot(nrow(read_tsv(file.path(original_direction,missing)))==0,
            nrow(read_tsv(file.path(direction_tables,missing)))==0)
}
# Both stopping points were triggered using the actual records in the
# source versions. Check the previously written values before each stop.
path <- "56_direction/historical/discordant"
earlier <- file.path(direction_checks,"discordant_initial")
for (name in c("estimates","summary")) {
  a <- read_tsv(file.path(path,paste0("initial_",name,".tsv.gz")))
  b <- read_parquet(file.path(earlier,paste0("discordant_granule",if (name=="estimates") "_estimates" else "",".parquet")))
  by <- if (name=="estimates") key else est
  a$screen <- if ("screen" %in% names(a)) as.character(a$screen) else NULL
  tests[[name]] <- compare_tables(a,b,paste("historical",name),by,
             setdiff(names(b),c(by,"shared_motifs","shared_pairs")),1e-9,1e-11)
}
differences <- read_tsv(file.path(path,"unit_error.tsv"))
stopifnot(sum(differences$cells)==1752214,sum(differences$historical_check)==1410621,
          sum(differences$restored_check)==0)
for (f in c("disco_granule_part1","disco_cells_part1","disco_wgbs_part1","disco_total_part1")) {
  record <- readLines(file.path("../logs",paste0(f,".log")))
  src <- switch(f,disco_granule_part1="earlier/discordant_initial",disco_total_part1="discordant","earlier/discordant_scale")
  sha <- digest::digest(file=file.path("../investigations/direction",paste0(src,".py")),algo="sha256")
  stopifnot(any(startsWith(record,sha)))
  if (f=="disco_granule_part1") stopifnot(any(grepl("favored_coordinate_is_plus",record)))
  if (f=="disco_wgbs_part1") stopifnot(any(grepl("1410621 / 1752214",record,fixed=TRUE)))
}
save_comparison(do.call(rbind,tests),"verification/external/56qrs.tsv")
