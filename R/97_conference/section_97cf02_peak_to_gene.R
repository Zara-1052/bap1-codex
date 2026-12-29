# 97_conference/section_97cf02_peak_to_gene.R
# Which genes inherit the four chromatin measurements on conference pages
# 8–10? Unit: an input test row and each returned gene assignment.
# Inputs: four adult DiffBind releases, ATAC submissions, two aging GST
# releases, mm10 knownGene and org.Mm.eg.db. Independent of 97cf01.
# Outputs: tables/assignments/*.tsv.gz, annotation_counts.tsv and peak_files.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf02_peak_to_gene.R

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(ChIPseeker)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(dplyr)
})
source("shared/precision.R")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
peak_dir <- file.path(root,"peaks")
age_dir <- file.path(root,"biomodal/downstream/peaks")
out <- "97_conference/tables"
assignments <- file.path(out,"assignments")
dir.create(assignments, showWarnings = FALSE, recursive = TRUE)
db <- TxDb.Mmusculus.UCSC.mm10.knownGene
diffbind <- c(atac="ATAC_allATAC",k27ac="K27ac",k27me3="K27me3",k119ub="K119ub")
bed <- c(up="ATAC_up",down="ATAC_down",control="consensus_control")
paths <- c(setNames(file.path(peak_dir,"diffbind",paste0(diffbind,"_diffbind_results_summit_appended_ap.txt")),
                    names(diffbind)),
           setNames(file.path(peak_dir,"atac_seq",paste0(bed,".bed")), names(bed)),
           setNames(file.path(age_dir,paste0("MeCP2_",c("ctrl","mut"),"_adultvsyoung_diffbind_results.txt")),
                    c("age_control","age_mutant")))
files <- data.frame(source=names(paths), path=unname(paths),
                    sha256=vapply(paths,function(f) digest::digest(file=f,algo="sha256"),""))
write_precise(files,file.path(out,"peak_files.tsv"))
print(vapply(c("ChIPseeker","TxDb.Mmusculus.UCSC.mm10.knownGene","org.Mm.eg.db"),
             function(k) as.character(packageVersion(k)),""))
data.table::setDTthreads(1L)

# 1. Use the literal one-based input to reconstruct the old analysis.
# Retain the input row across the ChIPseeker join, including absent
# summit coordinates and records with no returned gene or symbol.
assign_genes <- function(x,name) {
    usable <- filter(x,!is.na(chrom),!is.na(start),!is.na(end))
    ranges <- GRanges(usable$chrom,IRanges(usable$start,usable$end),source_row=usable$source_row)
    calls <- suppressMessages(ChIPseeker::annotatePeak(ranges,TxDb=db,annoDb="org.Mm.eg.db",
                             level="gene",verbose=FALSE)) %>% as.data.frame()
    links <- calls %>% transmute(source_row,returned=row_number(), gene=SYMBOL, entrez=geneId,
                                 distance=distanceToTSS)
    stopifnot(all(links$source_row %in% x$source_row), !anyDuplicated(x$source_row))
    linked <- x %>% left_join(links,by="source_row",relationship="one-to-many") %>%
        mutate(reason=case_when(is.na(start)|is.na(end)|is.na(chrom)~"missing interval",
                is.na(returned)~"no annotation",is.na(gene)|gene==""~"no symbol",TRUE~"assigned"))
    cat(name, nrow(x),"input rows,",nrow(calls),"annotation rows,",sum(linked$reason=="assigned"),
        "symbol assignments\n")
    print(head(filter(linked,reason!="assigned"),1))
    write_precise(linked, file.path(assignments,paste0(name,".tsv.gz")))
    data.frame(source=name, inputs=nrow(x), valid=nrow(usable), returned=nrow(calls),
               absent=sum(is.na(linked$returned)), symbols=n_distinct(linked$gene[linked$reason=="assigned"]),
               duplicated_input=sum(duplicated(links$source_row)))
}

# 2. ATAC up and down use two lists. These files were supplied as BED
# but were historically passed straight to IRanges. Check the standard
# BED interpretation too. It shifts the left end only. Preserve both.
read_atac <- function(label) {
    data.table::fread(paths[[label]],header=FALSE,select=1:3,data.table=FALSE,
                      col.names=c("chrom","start","end")) %>% mutate(source_row = row_number())
}
up <- read_atac("up")
print(head(up))
records <- list(up=assign_genes(up,"up"))
for (label in c("down","control")) records[[label]] <- assign_genes(read_atac(label),label)
for (label in names(bed)) {
    name <- paste0(label,"_bed")
    converted <- read_atac(label) %>% mutate(start=start+1L)
    records[[name]] <- assign_genes(converted,name)
}

# 3. The four-mark regression annotated every test at its supplied
# summit, including tests below significance. Fold points from control
# toward mutant. Retain rows with missing summits in the diagnostic file.
for (label in names(diffbind)) {
    tests <- read.delim(paths[[label]],stringsAsFactors=FALSE) %>%
        transmute(source_row=row_number(),chrom=Summit_Chr,start=Summit_Start,end=Summit_End,
                  peak_chrom=Peak_Chr, peak_start=Peak_Start, peak_end=Peak_End, Fold, FDR)
    records[[label]] <- assign_genes(tests,label)
}

# 4. An increase with age uses the opposite of this file's Fold.
# Preserve both signs and the original ordinal before selecting gains.
# These submissions already use one-based ranges.
for (label in c("age_control","age_mutant")) {
    tests <- read.delim(paths[[label]],quote="",stringsAsFactors=FALSE) %>%
        transmute(source_row=row_number(),chrom=seqnames,start,end,Conc_young,Conc_adult,
                  supplied=Fold, adult_minus_young = -Fold, FDR,
                  direction=case_when(FDR>=.05~"below",adult_minus_young>0~"gain",
                                      adult_minus_young<0~"loss",TRUE~"tie"))
    print(count(tests,direction))
    write_precise(tests,file.path(out,paste0(label,".tsv.gz")))
    gains <- filter(tests,direction=="gain")
    records[[label]] <- assign_genes(gains,label)
}
counts <- bind_rows(records)
write_precise(counts,file.path(out,"annotation_counts.tsv"))
print(counts)
cat("Saved the full peak-to-gene records in",assignments,"\n")
