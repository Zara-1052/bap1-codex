# 29_reference/section_29f03_published_classes.R
# Which laboratory genes have an unambiguous published H3K27me3 trajectory or Kdm6b response?
# Unit    a published promoter or gene-list row before deduplication, then one eligible M25 gene
# Inputs  Ramesh supplementary Excel workbooks 2 and 3 and 03a genes
# Outputs 29_reference/tables/ ramesh_promoters.tsv.gz, ramesh_lists.tsv.gz, ramesh_gene_map.tsv.gz and mapping exclusions
# From research/R in mariner_env run
# Rscript 29_reference/section_29f03_published_classes.R

library(data.table)
setDTthreads(1L)
source("29_reference/chip_sources.R")
out <- public_root
supplement2 <- file.path(source_dir,"elife-86273-supp2.xlsx")
supplement3 <- file.path(source_dir,"elife-86273-supp3.xlsx")
genes <- m25()
stages <- c("p7","p14","p60")
classes <- c("Up","Fast","Slow")
sheet <- function(excel,title,skip=0L) readxl::read_excel(excel,sheet=title,skip=skip,
                                             col_types="list",.name_repair="minimal")

# 29f03.1  Confirm the promoter classes with multiplicity ----
# A gene can have several promoter entries. Compare each name's
# occurrence count between the two supplements before collapsing.
peak_cells <- sheet(supplement2,"Figure 2A - H3K27me3",2L)
promoters <- as.data.table(lapply(peak_cells,unlist,use.names=FALSE))
separate <- sheet(supplement3,"Figure 2")
stopifnot(identical(names(separate)[c(1,3,5)],c("H3K27me3 Up","H3K27me3 Down (Fast)","H3K27me3 Down (Slow)")))
for (i in 1:3) {
  published <- unlist(separate[[2L*i-1L]],use.names=FALSE)
  stopifnot(identical(sort(promoters[dendrogram_cut==i,id]),sort(published[!is.na(published)])))
}
promoters[,class:=classes[dendrogram_cut]]
for (stage in stages) {
  values <- paste0(stage,"_",1:3)
  promoters[,(stage):=rowMeans(.SD),.SDcols=values]
}
print(promoters[,lapply(.SD,mean),by=class,.SDcols=stages])
write_precise(promoters,file.path(out,"ramesh_promoters.tsv.gz"))

# 29f03.2  Preserve a date-like Excel cell as an unresolved identifier ----
# List-column reading avoids silently changing the date into a symbol
# or treating its serial number as a genuine transcript name.
read_ids <- function(values,group,category) {
  text <- vapply(values,is.character,TRUE)
  strings <- vapply(values,function(v) {
    if (is.na(v)) return(NA_character_)
    if (inherits(v,"POSIXt")) return(format(v,"%Y-%m-%d %H:%M:%S",tz="UTC"))
    as.character(v)
  },"")
  data.table(series=group,label=category,name=strings,text)[!is.na(name)]
}
rows <- list()
for (i in 1:3) rows[[i]] <- read_ids(peak_cells$id[promoters$dendrogram_cut==i],"wt_me3",classes[i])
source_lists <- list(kdm_me3=c("Figure 4D","Down"),zic_wt_loss=c("Figure 5B","other"),
                    zic_kdm_gain=c("Figure S7B","other"),invitro_me3=c("Figure 6D","Down"))
for (name in names(source_lists)) {
  info <- source_lists[[name]]
  x <- sheet(supplement3,info[1L],if (name=="kdm_me3") 2L else 0L)
  rows[[length(rows)+1L]] <- read_ids(x[[1L]],name,"Up")
  rows[[length(rows)+1L]] <- read_ids(x[[3L]],name,info[2L])
}

# 29f03.3  Label the two-pair RNA direction independently ----
# The source labels a tie as Down. Both pair means omit missing
# observations. This RNA sheet is separate from chromatin occupancy.
rna <- sheet(supplement2,"Figure S6 - Kdm6b-cKO",2L)
counts <- as.data.table(lapply(rna[c("WT_1","WT_2","KO_1","KO_2")],unlist))
counts[,wt:=rowMeans(cbind(WT_1,WT_2),na.rm=TRUE)]
counts[,ko:=rowMeans(cbind(KO_1,KO_2),na.rm=TRUE)]
counts[,label:=ifelse(ko>wt,"Up","Down")]
print(counts[,.N,by=label])
for (direction in c("Down","Up"))
  rows[[length(rows)+1L]] <- read_ids(rna$id[counts$label==direction],"kdm_rna",direction)
write_precise(cbind(read_ids(rna$id,"kdm_rna",counts$label),counts[,!"label"]),
              file.path(out,"ramesh_rna.tsv"))

# 29f03.4  A common direction may survive a conflicting time course ----
# Fast and slow decreases count together for direction only. A conflict
# between an increase and decrease excludes the gene in either analysis.
records <- rbindlist(rows)
records[,unique_group:=uniqueN(label)==1L,by=.(series,name)]
broad <- copy(records[series=="wt_me3"])
broad[,series:="wt_direction"]
broad[label %in% c("Fast","Slow"),label:="Down"]
broad[,unique_group:=uniqueN(label)==1L,by=name]
records <- rbind(records,broad)
records[,mapped:=name %in% genes[clean & !ambiguous_symbol,name]]
rejected <- records[!text | !unique_group | !mapped]
valid <- unique(records[unique_group & text & mapped],by=c("series","label","name"))
map <- dcast(valid,name~series,value.var="label")
print(records[text==FALSE])
print(valid[,.N,by=.(series,label)])
print(head(rejected[unique_group==FALSE]))
write_precise(records,file.path(out,"ramesh_lists.tsv.gz"))
write_precise(rejected,file.path(out,"ramesh_excluded.tsv.gz"))
write_precise(map,file.path(out,"ramesh_gene_map.tsv.gz"))
cat("Saved",nrow(map),"mapped names and",nrow(rejected),"excluded list occurrences in",out,"\n")
