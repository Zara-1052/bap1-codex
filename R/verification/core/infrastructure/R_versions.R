# Rscript verification/core/infrastructure/R_versions.R
# Compare installed versions in place, without installing packages or
# borrowing a more recent version from another environment.
source("shared/precision.R")
folder <- "verification/core/infrastructure"
historical <- "../environments/verified"
packed <- "../environments/mariner_env-packed"
read_inventory <- function(f)
    read.delim(f,colClasses="character",quote="",na.strings=character())
labels <- c("active","segmentation","cleave","diffHiC","R_env","R_pg")

# 1. Read each library's own metadata, including additional entries
# absent in the original library inventory. Do not load code built with
# a different R or change this session's library search path.
one_library <- function(label) {
    earlier <- read_inventory(file.path(historical,paste0(label,"_R.tsv")))
    prefix <- unique(earlier$LibPath)
    stopifnot(length(prefix)==1L,dir.exists(prefix))
    present <- installed.packages(lib.loc=prefix,noCache=TRUE)
    current <- as.data.frame(present[,c("Package","Version","LibPath","Built")])
    keys <- c("Package","LibPath")
    stopifnot(!anyDuplicated(earlier[keys]),!anyDuplicated(current[keys]))
    both <- merge(earlier,current,by=keys,all=TRUE,suffixes=c("_then","_now"))
    both$status <- with(both,ifelse(is.na(Version_then),"later addition",
        ifelse(is.na(Version_now),"absent",
        ifelse(Version_then==Version_now & Built_then==Built_now,"same","changed"))))
    data.frame(environment=label,both)
}
results <- do.call(rbind,lapply(labels,one_library))
print(table(results$environment,results$status))
print(subset(results,status!="same",select=-LibPath))
write_precise(results,file.path(folder,"R_versions.tsv"))

# 2. The packed inventory uses normalized numeric versions rather
# than DESCRIPTION spelling. Keep both forms. Compare all packages
# active in the source prefix, including paths marked external.
a <- read_inventory(file.path(packed,"R-active.tsv"))
b <- read_inventory(file.path(packed,"ec2/R-active.tsv"))
ab <- merge(a,b,by="Package",all=TRUE,suffixes=c("_source","_ec2"))
actual <- subset(results,environment=="active")
ab$installed <- actual$Version_now[match(ab$Package,actual$Package)]
ab$effective <- as.character(package_version(ab$installed))
ab$equal <- with(ab,Version_source==Version_ec2 & Version_ec2==effective)
write_precise(ab,file.path(folder,"relocation.tsv"))
print(table(ab$equal,useNA="ifany"))
print(subset(ab,!equal | is.na(equal),select=c(Package,Version_source,Version_ec2,installed)))
# Preserve the failed source-to-EC2 comparison. The preflight record
# names 11 differences at lines 1537–39. Verify both identities and
# their relationship to the frozen YAML. The relevant runtime for the
# original fits is the installed EC2 prefix recorded at analysis time.
notes <- readLines("../astra-bap1/setup/verification/preflight.md")
pos <- grep("The 11 differences affect",notes,fixed=TRUE)
description <- paste(notes[c(pos,pos+1L)],collapse=" ")
original_mismatches <- strsplit(gsub(" and ",", ",
    sub("[.]$","",sub("The 11 differences affect ","",description))),", ")[[1]]
recorded <- ab[!ab$equal,]
spec <- readLines(file.path(packed,"mariner_env.yml"))
pins <- grep("^  - (r|bioconductor)-[^=]+=",spec,value=TRUE)
fields <- strsplit(sub("^  - (r|bioconductor)-","",pins),"=",fixed=TRUE)
key <- vapply(fields,`[`,"",1)
number <- vapply(fields,`[`,"",2)
recorded$yaml <- gsub("_",".",number[match(tolower(recorded$Package),key)],fixed=TRUE)
print(recorded[c("Package","Version_source","Version_ec2","effective","yaml")])
write_precise(recorded,file.path(folder,"preflight_differences.tsv"))
stopifnot(all(ab$External_ec2=="FALSE"),all(ab$Version_ec2==ab$effective),
    setequal(original_mismatches,recorded$Package),all(recorded$Version_ec2==recorded$yaml),
    all(results$status=="same"))

# 3. The first script stopped in the shared DNA prefix on the RNA
# library check. Check the recorded separation and the current search.
library_rows <- subset(results,Package %in% c("DESeq2","tximport","mariner",
    "GenomicRanges","edgeR","MethylSeekR","regioneR","regioneReloaded"))
print(library_rows[c("environment","Package","Version_now","Built_now")])
stopifnot(!any(with(results,environment=="active" & Package=="DESeq2")),
    all(c("DESeq2","tximport") %in% library_rows$Package[library_rows$environment=="cleave"]))
print(sessionInfo())
