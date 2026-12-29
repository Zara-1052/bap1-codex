# verification/chromatin/prepare_54b_reading_index.R
# Build the small metadata-only index for 54b10c from the original
# reviewer's temporary, local reading copies. No article body is copied.
# From research/R use Rscript verification/chromatin/prepare_54b_reading_index.R
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
copies <- file.path(work,"scratch/strand_biology")
inputs <- "54_biochemical_review/inputs"
dir.create(inputs,showWarnings=FALSE,recursive=TRUE)
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)

# Title and receipt for each archived reading file.
reading <- function(file) {
  format <- basename(dirname(file))
  title <- readLines(file,n=1L,encoding="UTF-8")
  if (format=="pmc") {
    stopifnot(startsWith(title,"0 front "))
    title <- trimws(sub("^0 front ","",title))
  }
  stopifnot(nchar(title)>0)
  data.frame(format,pmcid=tools::file_path_sans_ext(basename(file)),title,
      saved_lines=length(readLines(file,encoding="UTF-8")),
      saved_bytes=file.size(file),saved_sha256=sha(file))
}
files <- list.files(file.path(copies,c("pmc","xml")),pattern="^PMC[0-9]+[.]txt$",full.names=TRUE)
index <- dplyr::bind_rows(lapply(files,reading))
stopifnot(!anyDuplicated(index[c("format","pmcid")]))
print(index[nchar(index$title)>200,c("format","pmcid")])
print(table(index$format))
write_precise(index,file.path(inputs,"reading_index.tsv"))

# Identify the available raw responses as separate inputs. A copy
# elsewhere on EC2 counts only when the version and digest agree.
folders <- c(shared=file.path(work,"downloads/literature"),
             polycomb=file.path(work,"retained/polycomb/downloads/literature"),
             mechanism=file.path(work,"scratch/synthesis_mechanism/downloads/literature"))
documents <- dplyr::bind_rows(lapply(names(folders),function(label) {
  available <- list.files(folders[label],pattern="^PMC[0-9]+[.]xml$",full.names=TRUE)
  id <- tools::file_path_sans_ext(basename(available))
  keep <- id %in% index$pmcid[index$format=="xml"]
  if (!any(keep)) return(NULL)
  data.frame(format="xml",pmcid=id[keep],collection=label,local=basename(available[keep]),
             bytes=file.size(available[keep]),sha256=unname(vapply(available[keep],sha,"")))
}))
for (name in c("test","e51449.xml")) {
  path <- file.path(copies,name)
  if (name=="test") {
    id <- jsonlite::read_json(path)[[1]]$documents[[1]]$id
    format <- "pmc"
  } else {
    id <- "PMC6957317"
    format <- "xml"
  }
  documents <- rbind(documents,data.frame(format,pmcid=id,collection="review",local=name,
                              bytes=file.size(path),sha256=sha(path)))
}
print(table(documents$format,documents$collection))
print(table(documents$format,!duplicated(documents$sha256)))
write_precise(documents,file.path(inputs,"article_inputs.tsv"))
cat("Saved metadata in",inputs,"\n")
