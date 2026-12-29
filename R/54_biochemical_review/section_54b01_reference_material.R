# 54_biochemical_review/section_54b01_reference_material.R
# Which public files define the TET3 and methyltransferase comparisons?
# Unit    One archive member or one deposited Bismark library.
# Inputs  Three frozen release catalogues, WGBS listing, GEO sample logs and the EC2 assay files.
# Outputs 54_biochemical_review/tables with the three manifests, choices and hairpin lengths.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b01_reference_material.R

source("54_enzyme_controls/enzyme_inputs.R")
chapter <- "54_biochemical_review"
inputs <- file.path(chapter,"inputs")
tables <- file.path(chapter,"tables")
dir.create(tables, showWarnings=FALSE, recursive=TRUE)
harvard <- "https://dataverse.harvard.edu/api/access/datafile/"
darus <- "https://darus.uni-stuttgart.de/api/access/datafile/"
ncbi <- "https://ftp.ncbi.nlm.nih.gov/geo/samples"

# 1. These identifiers fix the paper, substrate, reactant and dose.
# Keep other deposits visible so an omitted enzyme trial is easy to find.
tet_files <- c(call_hexamers.py=6330202, summarize.py=6330193, kinetics.R=6330200,
               motifs.R=6330215, tet3_cells.Rmd=6330210, tet3_vitro.Rmd=6330204,
               slopes.txt=6330203, tet3_cells.xlsx=6330216, tet3.xlsx=6330192,
               tet1.xlsx=6330198, tet2.xlsx=6330205, ranks.R=6330196)
island_files <- c(CpG_Il_mm10.bed=6330191, classify_CGI.py=6330212)
hairpin_files <- c(adam_readme.pdf=196372, adam_hm.tsv=195289, dukatz_readme.pdf=148702,
                   dukatz_r1.tsv=133712, dukatz_r2.tsv=133707, dukatz_control.tsv=133711)
archives <- read.delim(file.path(inputs,"file_catalogues.tsv"), colClasses="character")
archives$id <- as.integer(archives$id)
archives$bytes <- as.numeric(archives$bytes)
selection <- c(tet_files,island_files,hairpin_files)
stopifnot(!anyDuplicated(archives$id), all(selection %in% archives$id))
archives$local <- names(selection)[match(archives$id, selection)]
other_deposits <- subset(archives, is.na(local))
print(table(archives$accession, kept=!is.na(archives$local)))

# A release ID, the public checksum and the bytes on disk must agree
# before the file can supply a rate or sequence.
identify_files <- function(keys, folder, release, licence) {
  selected <- archives[match(keys, archives$id), ]
  files <- file.path(source_data, folder, selected$local)
  observed <- unname(tools::md5sum(files))
  bad <- which(!file.exists(files) | selected$type != "MD5" |
               observed != selected$value | file.size(files) != selected$bytes |
               selected$release != release | selected$licence != licence)
  if (length(bad)) {
    print(selected[bad,])
    stop("Check release, licence or file integrity")
  }
  selected$sha256 <- unname(vapply(files,sha,""))
  selected
}
tet <- identify_files(tet_files, "tet", "1.0", "CC0-1.0")
islands <- identify_files(island_files, "geo", "1.0", "CC0-1.0")
controls <- identify_files(hairpin_files, "controls", c(rep("2.1",2),rep("1.0",4)), "CC BY 4.0")
stopifnot(all(c(tet$accession,islands$accession) == "doi:10.7910/DVN/UTMEWY"),
          all(controls$accession == paste0("doi:10.18419/DARUS-", c(3334,3334,rep(2993,4)))))
tet_manifest <- with(tet, data.frame(id, url=paste0(harvard,id), filename=label,
                            stored_as=local, bytes, md5=value, sha256))
control_manifest <- with(controls, data.frame(
  doi=sub("DARUS","darus",sub("doi:","",accession)), release, license=licence,
  id, url=paste0(darus,id), label=filename, local, bytes, md5=value, sha256))

# 2. The two cellular assays use different endpoints. Order the
# triplicates within each combination, even when sample IDs skip a number.
design <- data.frame(study=rep(c("GSE159205","GSE199083"),each=6),
                     assay=rep(c("WGBS","ACE"),each=6),
                     hour=rep(c(6,18,0,12),each=3),rep=rep(c("A","B","C"),4))
design$title <- with(design, paste0("ESC_TET_TKO_TET3_", ifelse(hour==0,"Ctr","Dox"),
                        "_",hour,"h_",rep,ifelse(assay=="ACE","_5hmC","")))
listing <- read.delim(file.path(inputs,"wgbslist.tsv"),check.names=FALSE,comment.char="")
wgbs_names <- listing$Name[listing[[1]]=="File"]
# The complete ACE listing was lost. These are the retained candidate
# names only. Check their exact GEO accession, title and assembly below.
ace_names <- list.files(file.path(source_data,"geo"), pattern="_5hmC[.]txt[.]gz$")
choose_name <- function(title, available) {
  choices <- available[endsWith(available,paste0("_",title,".txt.gz"))]
  if (length(choices)!=1L) stop(title," matches ",paste(choices,collapse=", "))
  choices
}
design$name <- c(vapply(design$title[1:6],choose_name,"",available=wgbs_names),
                 vapply(design$title[7:12],choose_name,"",available=ace_names))
other_wgbs <- subset(listing, listing[[1]]=="File" & !Name %in% design$name)
design$gsm <- sub("_.*","",design$name)
design$url <- with(design,paste(ncbi,sub("...$","nnn",gsm),gsm,"suppl",name,sep="/"))
geo <- readLines(file.path(study,"get_endpoints.log"))
start <- which(grepl("^GSM[0-9]+$", geo))
stopifnot(!anyDuplicated(design$gsm),setequal(geo[start],design$gsm))
metadata <- lapply(seq_along(start),function(i) {
  last <- if (i==length(start)) length(geo) else start[i+1L]-1L
  geo[start[i]:last]
})
names(metadata) <- geo[start]
for (i in seq_len(nrow(design))) {
  lib <- design[i,]
  lines <- metadata[[lib$gsm]]
  title <- sub("^!Sample_title = ","",grep("^!Sample_title =",lines,value=TRUE))
  checked_name <- sub("^!Sample_supplementary_file_1 = ftp:", "https:",
                      grep("^!Sample_supplementary_file_1 =",lines,value=TRUE))
  if (!identical(lib$title,gsub("[ ,_-]+","_",title)) ||
      !identical(lib$url,checked_name) || !any(grepl("GRCm38",lines))) {
    print(lib)
    stop("Check accession, title, assembly or filename")
  }
}
samples <- file.path(source_data,"geo",design$name)
design$bytes <- file.size(samples)
design$sha256 <- unname(vapply(samples,sha,""))
stopifnot(all(design$bytes[1:6]==listing$Size[match(design$name[1:6],listing$Name)]))
for (file in samples) {
  if (system2("gzip",c("-t",shQuote(file)))!=0L) stop("Damaged file ",file)
}
print(design[c("study","assay","hour","rep","gsm","bytes")])
reference <- with(islands, data.frame(study=accession,assay="reference",hour=NA,rep=NA,
                                       gsm=NA,url=paste0(harvard,id),name=local,bytes,sha256))
endpoints <- rbind(reference,design[names(reference)])

# 3. A read pair appears as a single line in these substrate files.
# Before defining the two halves in 54e05, check if the length varies.
reads <- grep("[.]tsv$",controls$local,value=TRUE)
lengths_by_file <- do.call(rbind,lapply(reads,function(name) {
  x <- readLines(file.path(source_data,"controls",name))
  counts <- table(nchar(x,type="bytes"))
  data.frame(file=name,bases=as.integer(names(counts)),reads=as.integer(counts))
}))
print(lengths_by_file)
write_precise(archives,file.path(tables,"deposit_choices.tsv"))
write_precise(tet_manifest,file.path(tables,"tet_files.tsv"))
write_precise(control_manifest,file.path(tables,"hairpin_files.tsv"))
write_precise(lengths_by_file,file.path(tables,"hairpin_lengths.tsv"))
write_precise(other_wgbs,file.path(tables,"other_wgbs.tsv"))
write_precise(endpoints,file.path(tables,"endpoints.tsv"))
cat("Saved",nrow(tet_manifest)+nrow(control_manifest)+nrow(endpoints),
    "file identities in",tables,"\n")
