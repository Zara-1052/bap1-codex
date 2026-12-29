# Reconstruct the original paper capture and its second dated pass.
# Record later revisions independently. The files have continued to
# change since these checks and may no longer retain their archived text.
source("verification/contacts/compare.R")
suppressPackageStartupMessages({library(xml2);library(jsonlite)})
folder <- "../paper"
out <- "verification/contacts"
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
manuscript <- file.path(lab,"hic/cool/paper")
audit <- "../reviews/audit_contacts"
hash_path <- function(p) if (file.exists(p)) digest::digest(file=p,algo="sha256") else NA_character_
hash_text <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
read_text <- function(p) rawToChar(readBin(p,"raw",file.info(p)$size))
record <- function(edition) {
  x <- fread(file.path(folder,edition,"manifest.tsv"),na.strings=c("","NA"))
  stopifnot(!anyDuplicated(x$source_relative_to_lab_root),nrow(x)==52L,sum(!is.na(x$copy))==36L)
  # The second manifest preserved only changed snapshots. Find the
  # matching bytes in the earlier tree for every identical copy.
  x[,snapshot:=file.path(folder,edition,copy)]
  x[!file.exists(snapshot),snapshot:=file.path(folder,"sources",copy)]
  x[is.na(copy),snapshot:=NA_character_]
  x[!is.na(copy),frozen:=vapply(snapshot,hash_path,"")]
  stopifnot(all(x[!is.na(copy),frozen==sha256 & file.size(snapshot)==bytes]))
  x[,path:=file.path(lab,sub("diffhic_3x3_loops_","edger_3x3_loops_",source_relative_to_lab_root))]
  x[,today:=vapply(path,hash_path,"")]
  x[,status:=fcase(is.na(today),"absent",today==sha256,"unchanged",default="changed")]
  x
}
first <- record("sources")
next_version <- record("revision")
full <- rbindlist(list(sources=first,revision=next_version),idcol="edition")
fwrite(full,file.path(out,"31q8_manifests.tsv"),sep="\t",na="NA")
print(full[,.N,by=.(edition,status)])
# During the intermediate pass, five files had changed content and
# four had changed paths. The Methods and 2E README then changed again.
extra <- fread(file.path(audit,"loops/inputs.tsv"))[grepl("diffhic_3x3_loops_",path)]
extra <- extra[,.(earlier_path=sub("^/data2/rs_256/","",path),original=sha256)]
original <- rbind(first[,.(earlier_path=source_relative_to_lab_root,original=sha256)],extra)
original[,live_path:=gsub("diffhic_3x3_loops_","edger_3x3_loops_",
                         gsub("diffhic/diffhic_troubleshoot","edger_differential/loops_edger",earlier_path))]
mid <- fread(file.path(folder,"evidence/live_sources.tsv"))
original[,changed_path:=live_path!=earlier_path]
checks <- list(check_columns(original,mid,"renamed files",fields=names(original)))
stopifnot(sum(mid$changed_path)==4L,sum(mid$same_bytes)==49L,all(mid$same_bytes==(mid$current==mid$original)))
x <- merge(mid,next_version[,.(live_path=source_relative_to_lab_root,after=sha256)],by="live_path",all.x=TRUE)
print(x[!is.na(after) & after!=current,live_path])
stopifnot(setequal(basename(x[!is.na(after) & after!=current,live_path]),c("METHODS_hic_analysis.docx","README.md")))
fwrite(x,file.path(out,"31q8_dated.tsv"),sep="\t",na="NA")
# Check the two renamed loop inputs by digest in the separately
# reconstituted pre-revision release recovered for the Zic study.
loops <- fread("29_contacts/tables/zic_loop_inputs.tsv")
stopifnot(setequal(extra$original,loops$sha256),all(!loops$matches_current))
# Link the sole Methods revision captured between supplement scans
# to the contemporaneous panel verification, retaining all three digests.
supp <- "../reviews/paper_supplement"
earliest <- fread(file.path(supp,"scope_inputs_initial.tsv"))
later <- fread(file.path(supp,"scope_inputs.tsv"))
stopifnot(identical(earliest$path,later$path))
modified <- which(earliest$sha256!=later$sha256)
stopifnot(length(modified)==1L,basename(later$path[modified])=="METHODS_hic_analysis.docx")
m <- mid[endsWith(live_path,"METHODS_hic_analysis.docx")]
stopifnot(earliest$sha256[modified]==m$original,later$sha256[modified]==m$current)
# The initial full-table equality check failed on a final newline.
# Reproduce the operation using the same archived row, then check all
# seven table entries after the original newline removal.
excerpt <- read_text(file.path(folder,"sources/methods_excerpt.txt"))
raw <- strsplit(excerpt,"\n\n",fixed=TRUE)[[1]]
clean <- strsplit(sub("\n$","",excerpt),"\n\n",fixed=TRUE)[[1]]
stopifnot(endsWith(raw[length(raw)],"\n"),!tail(clean,1)%in%raw)
print(grep("^[0-9]+[.] ",clean,value=TRUE)[1] |> substr(1L,60L))
# Capture the new Word and notebook role identities, retaining only
# metadata about currently shared documents. A mismatch is expected.
connection <- unz(file.path(manuscript,"METHODS_hic_analysis.docx"),"word/document.xml",open="rb")
document <- xml_ns_strip(read_xml(connection))
close(connection)
text <- function(node) paste(xml_text(xml_find_all(node,".//w:t")),collapse="")
paragraphs <- vapply(xml_find_all(document,".//w:body/w:p"),text,"")
headings <- grep("Enrichment testing|Region-set enrichment|39,344|Supplementary Table Sx",paragraphs)
visible <- paste0(headings,". ",paragraphs[headings])
tables <- xml_find_all(document,".//w:body/w:tbl")
stopifnot(length(paragraphs)>0L,length(tables)>0L)
for (table in tables) for (row in xml_find_all(table,".//w:tr"))
  visible <- c(visible,paste(vapply(xml_find_all(row,".//w:tc"),text,""),collapse=" | "))
claims <- data.table(record=seq_along(clean),digest=vapply(clean,hash_text,""),in_current_text=clean %in% visible)
fwrite(claims,file.path(out,"31q8_methods.tsv"),sep="\t")
print(claims[,.N,by=in_current_text])
notebooks <- file.path(manuscript,c("Figure1_domain_remodeling/Figure1_plot.ipynb",
        "Figure2_active_cis_loops/Figure2_plot.ipynb","Supplementary/S1_data_quality_compartments/S1_plot.ipynb"))
labels <- c("1C","2E","S1F")
stems <- c("F1C_overlap_enrichment","F2E_overlap_enrichment","S1_overlap_cmpt_P13")
rows <- lapply(seq_along(notebooks),function(i) {
  notebook <- jsonlite::fromJSON(notebooks[i],simplifyVector=FALSE)
  cell <- vapply(notebook$cells,function(z) paste(z$source,collapse=""),"")
  selected <- which(grepl(stems[i],cell,fixed=TRUE) | grepl("reference render",cell,ignore.case=TRUE))
  stage <- paste0("cell ",selected-1L," (0-based)\n",cell[selected],collapse="\n\n")
  original <- read_text(file.path(folder,"sources",paste0(labels[i],"_plot.txt")))
  data.table(panel=labels[i],cells=paste(selected-1L,collapse=","),old=hash_text(original),now=hash_text(stage),
             same=identical(original,stage))
})
fwrite(rbindlist(rows),file.path(out,"31q8_notebooks.tsv"),sep="\t")
# Verify all corrected direction entries under their exact original keys.
name <- "F4G_k27me3_pc1_by_cko_direction.csv"
a <- fread(file.path(manuscript,"Figure4_development/results",name))
b <- fread(file.path(audit,"live",name))
stopifnot(nrow(a)==10233L,all((a$direction=="up")== (a$Fold>0)))
checks[[2]] <- check_columns(a,b,"4G after renaming",c("chrom","start","end","timepoint"),
         fields=c("direction","n_peaks","Fold","FDR","PC1_ctrl"),exact="n_peaks",tolerance=1e-12)
# Earlier assumptions in geometry.py and comparisons.py. Only the
# failures recorded in the logs are repeated, not unrecorded code.
width <- fread("31_panels/tables/summit_widths.tsv")
stopifnot(!all(width$min_width==width$max_width & width$max_width==401L),sum(width$wider)==4250L)
earlier <- fread("../reviews/paper_supplement/estimates.tsv")
stopifnot(!"others" %in% names(earlier),"other_n" %in% names(earlier))
print(width[wider>0L])
write_comparisons(checks,"31q8.tsv")
