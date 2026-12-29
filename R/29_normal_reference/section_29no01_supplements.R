# 29_normal_reference/section_29no01_supplements.R
# Do the published gene measurements identify the same genes in the two panels?
# Unit    one submitted reagent, genomic mask row or physical spreadsheet row
# Inputs  retained Parmar supplements and the laboratory exclusion BED
# Outputs 29_normal_reference/tables/ source inventory, reagents, masks, 8C and 9C records
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no01_supplements.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_normal_reference/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
base <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
files <- file.path(base,paste0("pgen.1011843.s00",1:4,".",c("docx","xlsx","xlsx","tif")))
mask <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/250123blacklist.bed")
url <- "https://pmc-oa-opendata.s3.amazonaws.com/PMC12500107.1/"
record <- data.table(path=files,url=paste0(url,basename(files)),sha256=fingerprint(files),size=file.size(files))
write_precise(record,file.path(out,"parmar_supplements.tsv"))

# 29no01.1  Check the reagent strings as submitted ----
# The first version compared labels without stripping spaces.
# Retain that match count before inspecting all four reagents.
connection <- unz(files[1L],"word/document.xml","rb")
doc <- xml2::read_xml(connection)
close(connection)
rows <- xml2::xml_find_all(doc,"//*[local-name()='tr']")
cells <- lapply(rows,function(row) xml2::xml_text(xml2::xml_find_all(row,"./*[local-name()='tc']")))
targets <- c("H3K27me1","H3K27me3","H3K27ac","H3K4me3")
previous <- Filter(function(x) length(x)>0 && x[1L] %in% targets,cells)
current <- Filter(function(x) length(x)>0 && x[1L] %in% targets,lapply(cells,trimws))
cat("Rows with and without whitespace removal",length(current),length(previous),"\n")
stopifnot(length(current)==4L)
reagents <- as.data.table(do.call(rbind,current))
setnames(reagents,c("target","supplier","identifier"))
print(reagents)
write_precise(reagents,file.path(out,"parmar_reagents.tsv"))

# 29no01.2  Compare unique coordinates, then the earlier Cartesian join ----
regions <- as.data.table(readxl::read_excel(files[2L],col_names=coordinates))
lab <- read_intervals(mask)
stopifnot(all(regions$start<regions$end))
old <- merge(regions,lab,by=coordinates,allow.cartesian=TRUE)
shared <- merge(unique(regions),unique(lab),by=coordinates)
audit <- data.table(rows=nrow(regions),duplicates=sum(duplicated(regions)),lab_rows=nrow(lab),
       lab_duplicates=sum(duplicated(lab)),original_matches=nrow(old),distinct_matches=nrow(shared))
print(audit)
write_precise(regions,file.path(out,"parmar_mask.tsv"))
write_precise(audit,file.path(out,"mask_comparison.tsv"))

# 29no01.3  Preserve the order, unnamed row and separate age records ----
# Sheet 9C contains no gene ID. Equal measurements in another
# table cannot establish a gene crosswalk.
book <- files[3L]
print(readxl::excel_sheets(book))
eight <- as.data.table(readxl::read_excel(book,sheet="8C",.name_repair="minimal"))
nine <- as.data.table(readxl::read_excel(book,sheet="9C",.name_repair="minimal"))
stopifnot(identical(names(eight),c("","H3K27me1_ctrl1","H3K27me1_ctrl2","RNAseq_1","RNAseq_2")),
         identical(trimws(names(nine)),c("early","late")),nrow(eight)==15419L,nrow(nine)==20994L)
setnames(eight,c("name","me1_1","me1_2","rna1","rna2"))
setnames(nine,c("early","late"))
stopifnot(sum(is.na(eight$name))==1L,uniqueN(na.omit(eight$name))==15418L,!anyNA(nine))
cat("Unnamed Excel row",which(is.na(eight$name))+1L,"\n")
print(eight[name %in% c("Mctp1","Rims1","Zbtb20","Lsamp","Syt1","Drosha")])
unnamed <- as.data.table(readxl::read_excel(book,sheet="S13A",col_names=FALSE,.name_repair="unique"))
print(dim(unnamed))
print(head(unnamed,4L))
print(tail(unnamed,3L))
for (field in c("me1_1","me1_2","mean")) {
  x <- if (field=="mean") (eight$me1_1+eight$me1_2)/2 else eight[[field]]
  cat(field,"early and late equal-value rows",sum(x %in% nine$early),sum(x %in% nine$late),"\n")
}
write_precise(eight,file.path(out,"parmar_8C.tsv.gz"))
write_precise(nine,file.path(out,"parmar_9C.tsv.gz"))
cat("Saved the submitted measurements in",out,"\n")
