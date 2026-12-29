# 29_normal_reference/section_29no03_gene_correspondence.R
# Which named H3K27me1 observations can be followed from the workbook to the measured coding genes?
# Unit    a physical Excel row in 8C or 9C and, only for 8C, a possible vM25 coding gene
# Inputs  29no01 workbook and receipt, 29c07 coding eligibility, preserved 8C and 9C rows
# Outputs 29_normal_reference/tables/ worksheet-level key, unmatched symbols and value multiplicities
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no03_gene_correspondence.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_comparisons.R")
source("shared/decimal_input.R")
out <- "29_normal_reference/tables"
base <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
book <- file.path(base,"pgen.1011843.s003.xlsx")
receipt <- fread(file.path(out,"parmar_supplements.tsv"))
genes <- fread(file.path(coding_tables,"coding_genes.tsv.gz"))
stopifnot(identical(fingerprint(book),receipt[basename(path)==basename(book),sha256]))

# 29no03.1  Return to physical workbook rows before considering any gene ----
# Re-read the deposited numbers. The earlier agreement test used a
# decimal export of 8C and 9C. Keep that parse distinct from the
# original cells when checking exact coincidences between sheets.
sheet <- function(label,columns) {
  cells <- as.data.table(readxl::read_excel(book,sheet=label,.name_repair="minimal"))
  setnames(cells,columns)
  path <- file.path(out,paste0("parmar_",label,".tsv.gz"))
  stored <- fread(path,dec=".",na.strings="NA")
  stopifnot(identical(names(cells),names(stored)),nrow(cells)==nrow(stored))
  for (key in columns) {
    a <- cells[[key]]
    b <- stored[[key]]
    stopifnot(identical(is.na(a),is.na(b)))
    if (key=="name") stopifnot(identical(a,b)) else
      stopifnot(all(abs(a-b)<=1e-12+1e-14*abs(a)))
  }
  cells[,excel_row:=.I+1L]
  setcolorder(cells,c("excel_row",columns))
  cells
}
eight <- sheet("8C",c("name","me1_1","me1_2","rna1","rna2"))
nine <- sheet("9C",c("early","late"))
print(eight[is.na(name)])
stopifnot(sum(nine$late>2*nine$early)==526L)
parsed8 <- as.data.table(reparse_decimal(eight))
parsed9 <- as.data.table(reparse_decimal(nine))

# 29no03.2  Match by an unambiguous symbol on both sides ----
# An eligible coding gene has enough retained sequence to measure
# consistently. The gene and source filters answer separate questions.
# Preserve all rejected rows before using the matched set.
published <- copy(eight)
published[,named:=!is.na(name) & name!=""]
published[,unique_label:=.N==1L,by=name]
roster <- genes[,.(name,id,chrom,gene_bp,retained_bp,eligible,ambiguous_symbol,intact)]
eligible <- roster[eligible==TRUE & ambiguous_symbol==FALSE]
unambiguous <- published[named==TRUE & unique_label==TRUE]
stopifnot(!anyDuplicated(eligible$name),!anyDuplicated(unambiguous$name),!anyDuplicated(eligible$id))
counts <- roster[,.(gene_candidates=.N,eligible_count=sum(eligible),
              unambiguous_count=sum(eligible & !ambiguous_symbol)),by=name]
published[counts,on="name",`:=`(candidates=i.gene_candidates,eligible_count=i.eligible_count,
                                  unambiguous_count=i.unambiguous_count)]
published[,reason:=fcase(!named,"unnamed row",!unique_label,"repeated workbook symbol",
   is.na(candidates),"no coding symbol",eligible_count==0L,"no eligible coding unit",
   unambiguous_count==0L,"ambiguous annotation",default="matched")]
published[,id_vM25:=eligible$id[match(name,eligible$name)]]
published[reason!="matched",id_vM25:=NA_character_]
excluded <- published[reason!="matched"]
matched <- merge(eligible,unambiguous,by="name",all=FALSE,sort=FALSE)
unmatched_genes <- eligible[!name %in% unambiguous$name]
stopifnot(!anyDuplicated(matched$id),nrow(matched)==11992L,
          identical(matched$id,published$id_vM25[match(matched$excel_row,published$excel_row)]))
print(published[,.(rows=.N),by=reason])
print(matched[name %in% c("Mctp1","Rims1","Syt1","Zbtb20","Lsamp","Drosha"),
               .(excel_row,name,id,chrom,gene_bp,retained_bp)])
eight[,id_vM25:=published$id_vM25]
write_precise(published,file.path(out,"workbook_assignment.tsv.gz"))
write_precise(unmatched_genes,file.path(out,"coding_symbols_without_8C.tsv.gz"))

# 29no03.3  How often can two numbers coincide without establishing identity? ----
# For one observed value shared a times and b times, at most
# min(a,b) distinct row pairs can be made. Count both directions
# and retain duplicate and zero measurements.
occurrences <- function(x,y) {
  keys <- unique(c(x,y))
  ix <- match(x,keys)
  iy <- match(y,keys)
  a <- tabulate(ix,length(keys))
  b <- tabulate(iy,length(keys))
  stats <- data.table(n_source=length(x),n_target=length(y),distinct_source=sum(a>0),
       distinct_target=sum(b>0),same_value_rows=sum(b[ix]>0),shared_values=sum(a*b>0),
       maximum_one_to_one=sum(pmin(a,b)),unique_nonzero=sum(a==1L & b==1L & keys!=0))
  list(source_hits=b[ix],target_hits=a[iy],stats=stats)
}
observed <- parsed <- list()
for (field in c("me1_1","me1_2","mean")) {
  measure <- function(x) if (field=="mean") (x$me1_1+x$me1_2)/2 else x[[field]]
  for (age in c("early","late")) {
    point <- occurrences(measure(eight),nine[[age]])
    from_text <- occurrences(measure(parsed8),parsed9[[age]])
    id <- data.table(source=field,target=age)
    observed[[length(observed)+1L]] <- cbind(id,point$stats)
    parsed[[length(parsed)+1L]] <- cbind(id,from_text$stats)
    eight[,(paste0(field,"_in_",age)):=point$source_hits]
    nine[,(paste0(age,"_in_",field)):=point$target_hits]
  }
}
comparison <- rbindlist(parsed)
print(comparison)
stopifnot(identical(rbindlist(observed),comparison) ||
    isTRUE(all.equal(as.data.frame(rbindlist(observed)),as.data.frame(comparison))))
write_precise(eight,file.path(out,"parmar_sheet8_rows.tsv.gz"))
write_precise(nine,file.path(out,"parmar_sheet9_rows.tsv.gz"))
write_precise(comparison,file.path(out,"parmar_supplement_overlap.tsv"))
cat("Saved",nrow(matched),"gene links and",nrow(excluded),"exclusions in",out,"\n")
