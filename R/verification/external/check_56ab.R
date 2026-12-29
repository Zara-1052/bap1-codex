# Rscript verification/external/check_56ab.R
# Compare the regenerated draw, order, compression and all panel flags.
# Exercise the R slot exporter with the historical software fixture,
# including the actual eight positive controls. These are not genomic observations.
source("verification/core/compare.R")
source("shared/formats.R")
source("56_direction/methylkit_slots.R")
data.table::setDTthreads(1L)
tables <- "56_direction/tables"
old <- "../investigations/direction"
kit <- file.path(old,"external_check")
x <- readRDS(file.path(tables,"em_panel.rds"))
y <- read_parquet(file.path(old,"results/em_panel.parquet"))
targets <- read_tsv(file.path(tables,"sites.tsv.gz"))
labels <- jsonlite::read_json(file.path(tables,"panel.json"),simplifyVector=TRUE)
prior <- jsonlite::read_json(file.path(kit,"panel.json"),simplifyVector=TRUE)
stopifnot(identical(labels,prior),all(x$chrom==targets$chrom),all(x$pos0+1L==targets$base),
          digest::digest(file=file.path(tables,"sites.tsv.gz"),algo="sha256")==prior$sha256)
ev <- list(panel=compare_tables(x,y,"sampled_targets"),
           manifest=compare_tables(labels$libraries,prior$libraries,"controls"),
           sites=compare_tables(targets,file.path(kit,"sites.tsv.gz"),"request"))
controls <- read_tsv("50_assay_controls/tables/em_inputs.tsv")
folder <- tempfile("slot_test_")
dir.create(folder)
keys <- slot_keys(targets)
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(21834L)
take <- array_from_file(rng$choice(nrow(x),size=5000L,replace=FALSE))
draw <- sort(unique(c(0,take,nrow(x)-(3:1))))
i <- rep(draw,each=2)
k <- rep(0:1,times=length(draw))
retain <- (i+k)%%7!=2
i <- i[retain]
k <- k[retain]
report <- list()
for (j in 0:7) {
  library <- labels$libraries[j+1L, ]
  input <- controls$path[match(library$sample,controls$sample)]
  stopifnot(digest::digest(file=input,algo="sha256")==controls$sha256[j+1L])
  control_lines <- readLines(input)
  if (j==0L) {
    # The first source split off the key then indexed the shortened row
    # as if the key were still present. Check the literal seen in its log.
    first <- strsplit(control_lines[2],"\t",fixed=TRUE)[[1]][-1L]
    stopifnot(trimws(first[5])=="100.00",!grepl("^[0-9]+$",trimws(first[5])))
    cat("Historical depth parse failed on",first[5],"after removing the coordinate key\n")
  }
  n <- 5+(i+j+k)%%97
  m <- (3*i+5*j+9*k)%%(n+1)
  value <- 100*m/n
  chr <- targets$chrom[1L+i]
  if (j%%3==0L) chr <- sub("^chr","",chr)
  base <- targets$base[1L+i]+k
  rows <- sprintf("%s.%d\t%s\t%d\t%s\t%d\t%6.2f\t%6.2f",chr,base,chr,base,
                  c("F","R")[1L+k],n,value,100-value)
  compressed <- j%%2L==0L
  path <- file.path(folder,paste0(library$prefix,"_CpG.methylKit",if (compressed) ".gz" else ""))
  con <- if (compressed) gzfile(path,"wt") else file(path,"wt")
  writeLines(c(control_lines,"chrY.101\tchrY\t101\tF\t30\t100.00\t0.00",rows),con)
  close(con)
  expected <- data.frame(n=numeric(length(keys)),pct=numeric(length(keys)))
  expected$n[1L+i*2L+k] <- n
  expected$pct[1L+i*2L+k] <- round(as.numeric(sprintf("%.2f",value))*100)
  actual <- methylkit_slots(path,keys,library,block=2400L)
  slots <- unpack_slots(actual$bytes)
  decoded <- data.frame(n=as.vector(t(slots$n)),pct=as.vector(t(slots$hundredths)))
  stopifnot(length(actual$bytes)==12*nrow(x),actual$meta$control_matches,
            actual$meta$control_rows==346,actual$meta$panel_paired==3560)
  ev[[library$sample]] <- compare_tables(decoded,expected,library$sample)
  report[[library$sample]] <- actual$meta
  cat(library$sample,actual$meta$records_sha256,"\n")
}
stopifnot(length(library_files(folder,labels$libraries))==8L)
# Malformed targets must be rejected explicitly. Use distinct files
# to retain each failure for the lifetime of this test.
hit <- sprintf("%s\t%s\t%d\tF\t31\t100.00\t0.00",keys[1],targets$chrom[1],targets$base[1])
failures <- list("Wrong target strand"=sub("\tF\t","\tR\t",hit),"Duplicate target"=c(hit,hit),
                 "Invalid rate or depth"=sub("100.00","100.20",hit,fixed=TRUE))
for (reason in names(failures)) {
  path <- file.path(folder,paste0(reason,".tsv"))
  writeLines(c(control_lines[1],failures[[reason]]),path)
  message <- tryCatch(methylkit_slots(path,keys,library),error=function(e) conditionMessage(e))
  stopifnot(is.character(message),startsWith(message,reason))
  cat("Rejected",message,"\n")
}
write_precise(dplyr::bind_rows(report),"verification/external/56b_synthetic.tsv")
save_comparison(do.call(rbind,ev),"verification/external/56ab.tsv")
