# 29_contacts/section_29z18a_loop_release.R
# Which lab loop release was available for the original Zic example?
# Unit    a complete pre-annotation loop table, one per age
# Inputs  preserved pre-bivalent laboratory exports and original map file identities
# Outputs 29_contacts/tables/loop_sources/ recovered TSVs, zic_loop_inputs.tsv
# Working directory research/R on EC2
# Rscript 29_contacts/section_29z18a_loop_release.R

library(data.table)
setDTthreads(1L)
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"hic/cool")
current <- file.path(lab,"edger_differential/loops_edger/results")
override <- Sys.getenv("DIFFHIC_RESULTS","")
out <- "29_contacts/tables"
storage <- file.path(out,"loop_sources")
dir.create(storage,recursive=TRUE,showWarnings=FALSE)
manifest <- fread("../investigations/contacts/results/map_files.tsv",integer64="double")
digest_file <- function(file) digest::digest(file=file,algo="sha256")

# 29z18a.1  Reconstruct the pre-revision files when the original paths moved ----
# The later plain files have different winners among neighboring
# loop calls. The archived annotated export preserved all original
# fields in order, before appending its new annotation columns.
sources <- list()
for (stage in c("P13","adult")) {
  name <- paste0("diffhic_3x3_loops_",stage,".tsv")
  recorded <- manifest[basename(path)==name]
  stopifnot(nrow(recorded)==1L)
  current_name <- sub("^diffhic","edger",name)
  annotated <- file.path(current,sub(".tsv$","_annotated.pre_bivalent_2026-12-19.tsv",current_name))
  now <- file.path(current,current_name)
  target <- file.path(storage,name)
  if (nzchar(override)) {
    source_path <- file.path(override,name)
    stopifnot(digest_file(source_path)==recorded$sha256)
    original <- readLines(source_path)
  } else {
    source_path <- annotated
    full <- readLines(annotated)
    # Work in text to retain the original exponent formatting,
    # significant digits, missing fields and line endings.
    header <- strsplit(full[1],"\t",fixed=TRUE)[[1]]
    stopifnot(header[15]=="loop_id",header[16]=="anchor1_type")
    original <- sub("^((?:[^\t]*\t){14}[^\t]*)\t.*$","\\1",full,perl=TRUE)
  }
  raw_text <- charToRaw(paste0(paste(original,collapse="\n"),"\n"))
  actual <- digest::digest(raw_text,algo="sha256",serialize=FALSE)
  if (actual!=recorded$sha256 || length(raw_text)!=recorded$bytes)
    stop("Historical version mismatch for ",name," from ",source_path)
  if (!file.exists(target)) writeBin(raw_text,target)
  stopifnot(digest_file(target)==recorded$sha256)
  sources[[stage]] <- data.table(age=stage,source=source_path,recorded_path=recorded$path,
      bytes=length(raw_text),sha256=actual,recovered=target,current_renamed=now,
      current_sha256=digest_file(now),matches_current=digest_file(now)==actual)
}
versions <- rbindlist(sources)
print(versions[,.(age,bytes,sha256,matches_current)])
fwrite(versions,file.path(out,"zic_loop_inputs.tsv"),sep="\t")
cat("Saved verified unannotated loop inputs in",storage,"\n")
