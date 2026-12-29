# 90_genotype/section_90l2_shared_mates.R
# When libraries share an exact Cre read, is its mate also identical?
# Unit  matching sequence on one mate across distinct adult RNA libraries
# Inputs  90l shared observations and original opposite-mate FASTQ streams
# Outputs  90_genotype/tables/cre_mates.tsv and cre_shared_groups.tsv
# Working directory  research/R. Rscript 90_genotype/section_90l2_shared_mates.R

source("90_genotype/rna_words.R")
out <- "90_genotype/tables"
shared <- fread(file.path(out,"cre_shared.tsv"))
registry <- fread(file.path(out,"reads/registry.tsv"))
shared[,opposite:=3L-mate]
shared[registry,on=.(library=name,opposite=mate),path:=i.path]
stopifnot(all(file.exists(shared$path)))
print(shared[,.(library,mate,spot,flowcell,lane,tile)])

# 90l2.1  Retrieve every opposite mate by exact spot ID ---------------------
# Read through gzip's end marker to check stream integrity even if a
# header matches early. An unmatched or repeated header stops the check.
other_mate <- function(path,spot) {
    key <- paste0("@",spot," ")
    pipeline <- paste("gzip -dc",shQuote(path),"| LC_ALL=C grep -F -A 1",shQuote(key))
    lines <- system2("bash",c("-o","pipefail","-c",shQuote(pipeline)),stdout=TRUE)
    if (!is.null(attr(lines,"status")) || length(lines)!=2L || !startsWith(lines[1],key))
        stop("Ambiguous mate lookup for ",spot)
    cat("Found mate of",spot,"\n")
    lines[2]
}
shared[,opposite_read:=mapply(other_mate,path,spot)]
groups <- shared[,.(libraries=uniqueN(library),spots=uniqueN(spot),other_sequences=uniqueN(opposite_read),
                    both_mates_identical=uniqueN(opposite_read)==1L,flowcells=uniqueN(flowcell),
                    tiles=uniqueN(tile),sources=paste(sort(unique(library)),collapse=",")),by=seq]
print(groups[,.(sources,spots,flowcells,tiles,both_mates_identical)])
write_precise(shared,file.path(out,"cre_mates.tsv"))
write_precise(groups,file.path(out,"cre_shared_groups.tsv"))
cat("Saved both mates for the",nrow(groups),"cross-library matches in",out,"\n")
