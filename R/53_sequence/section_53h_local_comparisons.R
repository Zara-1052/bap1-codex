# 53_sequence/section_53h_local_comparisons.R
# Does sequence distinguish CpGs with different levels inside the same window?
# Unit: a CpG within a clean window and one of sixteen libraries.
# Inputs: 53d scores, 53e sequences, 53g populations and 01c integer counts.
# Outputs: 53_sequence/{lab,sensitivity,full_end}/chr*.rds and tables/*_files.tsv
# Working directory: research/R
# Rscript 53_sequence/section_53h_local_comparisons.R

source("53_sequence/within_window.R")
tables <- "53_sequence/tables"
root <- "53_sequence"
stages <- c("lab","sensitivity","full_end")
for (stage in stages) dir.create(file.path(root,stage),recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
scores <- read_preferences()
versions <- c("lim_free","no_extra","max_strand","geometric","rescue","shifted","site_weights",
              "tet1","tet2","titration1","titration2","depth5","palindrome")

# 1. Inspect the first window. Its intercept absorbs a shared level.
# A coefficient asks how the outcome changes across CpGs with different
# biochemical preferences inside the window, per reference SD.
measure_chromosome <- function(chr) {
  location <- word_population(chr)
  y <- lab_measurements(chr,location)
  tile <- location$windows
  region <- location$region
  expected <- as.matrix(tile[paste0("total",0:15)])
  calculated <- rowsum(y[,seq(1,80,5)],region,reorder=FALSE)/tile$n
  stopifnot(max(abs(calculated-expected))<1e-5)
  direct <- NULL
  if (chr %in% c("chr1","chr19")) {
    rows <- 1:250
    predictors <- scores$profiles["primary",location$code[rows]+1L, ]
    response <- y[rows,c(1,3,5,41,43,61)]
    first <- region[rows]==1L
    print(head(data.frame(pos=location$grid[location$sub[rows[first]]],
               predictors[first,c("A","B","TM")],response[first, ])))
    direct <- data.frame(chrom=chr,check_intercepts(predictors,response,region[rows]))
  }
  # 2. Repeat measurements on the same windows or recompute support
  # after a context or coverage exclusion. Keep one record per rule.
  main <- word_groups(location,y,scores,"primary","lab","all")
  lab <- save_moments(list(main),chr,file.path(root,"lab"))
  alternative <- lapply(versions,function(v) word_groups(location,y,scores,v,"lab","all",mode="reduced"))
  sensitivity <- save_moments(alternative,chr,file.path(root,"sensitivity"))

  # 3. Isolate the one-base endpoint choice for all affected P20 models.
  # These windows were deliberately conservative in the original study.
  location$masks <- readRDS(file.path(root,"populations",paste0(chr,".rds")))$full_end
  full <- c(list(word_groups(location,y,scores,"primary","lab","all")),
       lapply(versions,function(v) word_groups(location,y,scores,v,"lab","all",mode="reduced")))
  full_end <- save_moments(full,chr,file.path(root,"full_end"))
  list(lab=lab,sensitivity=sensitivity,full_end=full_end,direct=direct)
}
parts <- parallel::mclapply(paste0("chr",1:19),measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
for (stage in stages) {
  files <- dplyr::bind_rows(lapply(parts,"[[",stage))
  write_precise(files,file.path(tables,paste0(stage,"_files.tsv")))
}
direct <- dplyr::bind_rows(lapply(parts,"[[","direct"))
print(direct)
write_precise(direct,file.path(tables,"explicit_intercepts.tsv"))
cat("Saved primary and alternative within-window moments in",root,"\n")
