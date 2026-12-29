# 19_long_genes/section_19k_mellen_reference.R
# Does an independent purified granule-cell preparation support the same loci?
# Unit    One RefSeq record per matched M10 gene, after overlap checks
# Inputs  Five retained GSE95628 subseries, three BioStudies workbooks and 19a genes
# Outputs 19_long_genes/tables/mellen_* including rejected lengths and ambiguous IDs
# From research/R in mariner_env run   Rscript 19_long_genes/section_19k_mellen_reference.R

suppressPackageStartupMessages({library(dplyr);library(readxl)})
source("shared/formats.R")
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
archive <- "/data2/codex/work/downloads/mellen"
series <- c("GSE95599","GSE95583","GSE95600","GSE95622","GSE95627")
sha256 <- function(f) digest::digest(file = f,algo = "sha256")
key <- c("name","refseq","chrom","start","end","strand")
minimum_overlap <- .8
save <- function(data,name) write_long(data,file.path(out,paste0("mellen_",name)))

# 19k.1  Reconstruct the source inventory from retained accessions
# Restrict to deposited tables. Each sample inherits its subseries ID.
# The initial file search missed names ending in genes.bed.txt.gz.
files <- notes <- list()
for (id in series) {
  path <- file.path(archive,paste0(id,".soft"))
  text <- readLines(path,warn = FALSE)
  stopifnot(any(grepl("28847947",text)),any(grepl("GSE95628",text)))
  sample <- startsWith(text,"^SAMPLE = ")
  owner <- c(id,sub("^.* = ","",text[sample]))[1L+cumsum(sample)]
  selected <- grep("^!(Series_(summary|overall_design|title)|Sample_(title|source_name|characteristics|data_processing|description|library_strategy))",text)
  notes[[id]] <- data.frame(series = id,unit = owner[selected],field = sub(" = .*","",text[selected]),
                            text = sub("^[^=]+ = ","",text[selected]))
  links <- grep("^!Series_supplementary_file = .*\\.txt\\.gz$",text,value = TRUE)
  urls <- sub("^.* = ftp:","https:",links)
  stopifnot(all(startsWith(urls,paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE95nnn/",id,"/suppl/",id,"_"))))
  paths <- c(path,file.path(archive,basename(urls)))
  source <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",id,"&targ=all&form=text&view=full")
  files[[id]] <- data.frame(series = id,file = basename(paths),url = c(source,urls),size = file.size(paths),
                            sha256 = vapply(paths,sha256,character(1),USE.NAMES = FALSE))
}
inventory <- bind_rows(files)
save(inventory,"files.tsv")
save(bind_rows(notes),"notes.tsv")
missed <- grep("^GSE95583_Nuclear.*genes\\.txt\\.gz$",inventory$file,value = TRUE)
cat(length(missed),"matches under the superseded nuclear RNA suffix\n")

# 19k.2  Preserve the sheet bounds and first five rows independently of
# the analytical cell range. openpyxl is only a spreadsheet decoder.
metadata <- jsonlite::fromJSON(file.path(archive,"supplements.json"),simplifyVector = FALSE)
stopifnot(metadata[[1]]$accno == "S-EPMC5604027",metadata[[2]]$files == 3L)
decoder <- reticulate::import("openpyxl",convert = FALSE)
python <- reticulate::import_builtins(convert = FALSE)
sheets <- list()
for (entry in metadata[[1]]$section$files) {
  file <- entry$path
  path <- file.path(archive,file)
  stopifnot(file.size(path) == entry$size)
  url <- paste0(metadata[[2]]$httpLink,"/Files/",file)
  book <- decoder$load_workbook(path,read_only = TRUE,data_only = TRUE)
  for (sheet in reticulate::py_to_r(book$sheetnames)) {
    tab <- book[[sheet]]
    bounds <- c(reticulate::py_to_r(tab$max_row),reticulate::py_to_r(tab$max_column))
    first <- reticulate::py_to_r(python$list(tab$iter_rows(min_row = 1L,max_row = 5L,values_only = TRUE)))
    rows <- vapply(first,function(cells) paste(unlist(cells),collapse = " / "),character(1))
    header <- substr(paste(rows,collapse = " | "),1,470)
    sheets[[length(sheets)+1L]] <- data.frame(file,sheet,rows = bounds[1],columns = bounds[2],header,url,
                                              size = file.size(path),sha256 = sha256(path))
  }
  book$close()
}
save(bind_rows(sheets),"supplements.tsv")

# 19k.3  Compare seven fields in the publisher's joint table with GEO
# Require the exact symbol, RefSeq ID, chromosome, endpoints and strand
# before comparing any value. Do not change the deposited endpoints.
geo <- function(pattern) {
  selected <- grep(pattern,inventory$file,value = TRUE)
  stopifnot(length(selected) == 1L)
  d <- read.delim(file.path(archive,selected),check.names = FALSE,quote = "",na.strings = c("NA",""))
  d <- d[rowSums(!is.na(d)) > 0, ]
  names(d) <- trimws(names(d))
  d <- rename(d,chrom = Chr,start = Start,end = End,strand = Strand,name = "Gene name",refseq = "Refseq ID")
  stopifnot(!anyDuplicated(d$refseq),all(complete.cases(d[key])),all(d$end > d$start))
  d
}
dna <- geo("^GSE95599_.*genes") %>%
  rename(m_ref = "5mCG/CG",h_ref = "5hmCG/CG",mca_ref = "5mCA/CA",hmca_ref = "5hmCA/CA")
rna <- geo("^GSE95583_Nuclear.*genes") %>% rename(rna_ref = "nuclear RNA-Seq RPKM")
binding <- geo("^GSE95600_.*genes") %>% rename(binding_ref = "MeCP2 enrichment")
ratio <- geo("^GSE95622_.*genes") %>% rename(chromatin_ref = "H3K9me3/H3K27ac ratio (HC/EC)")
all_geo <- Reduce(function(a,b) {
  unmatched <- anti_join(a,b,by = key)
  if (nrow(unmatched) || nrow(a) != nrow(b)) {print(head(unmatched));stop("GEO gene keys differ")}
  inner_join(a,b,by = key,relationship = "one-to-one")
},list(dna,rna,binding,ratio))
s2 <- file.path(archive,"pnas.1708044114.sd02.xlsx")
header <- read_xlsx(s2,range = "A2:Q2",col_names = FALSE,.name_repair = "minimal")
stopifnot(identical(as.character(header[15:17]),c("MeCP2 null Effect size","MeCP2 wt RNA-Seq RPKM",
                                                "MeCP2 null RNA-Seq RPKM")))
fields <- c("length","rna_ref","m_ref","h_ref","mca_ref","hmca_ref","binding_ref","chromatin_ref",
            "MeCP2_effect","MeCP2_wt","MeCP2_null")
joint <- read_xlsx(s2,range = "A3:Q31165",col_names = c(key,fields),
          col_types = c("text","text","text","numeric","numeric","text",rep("numeric",11))) %>%
  filter(if_any(everything(),~!is.na(.x)))
unmatched <- anti_join(joint,all_geo,by = key)
if (nrow(unmatched) || nrow(joint) != nrow(all_geo)) {print(head(unmatched));stop("Joint export keys differ")}
aligned <- inner_join(joint,all_geo,by = key,suffix = c("","_geo"),relationship = "one-to-one")
compare <- bind_rows(lapply(c("m_ref","h_ref","mca_ref","hmca_ref","binding_ref","chromatin_ref","rna_ref"),function(label) {
  value <- aligned[[label]]
  gap <- abs(value-aligned[[paste0(label,"_geo")]])
  data.frame(label,compared = sum(is.finite(gap)),largest = max(gap,na.rm = TRUE),
             different = sum(gap > 1e-7,na.rm = TRUE),nmissing = sum(is.na(value)),
             minimum = min(value,na.rm = TRUE),maximum = max(value,na.rm = TRUE))
}))
print(compare)
save(compare,"compare.tsv")

# 19k.4  Count conflicting lengths and check the meaning of reported effects
# A positive Dnmt3a effect field is not necessarily higher cKO RPKM. Use
# the signed difference of the two printed RNA columns as a separate check.
mismatch <- joint %>% filter(length != end-start) %>% select(all_of(key),length) %>%
  mutate(genomic_bp = end-start) %>% arrange(across(all_of(key)))
save(mismatch,"length_conflicts.tsv.gz")
d <- geo("^GSE95583_Dnmt.*genes")
signs <- function(label,effect,difference) {
  data.frame(target = label,effect_sign = sign(effect),difference_sign = sign(difference)) %>%
    count(target,effect_sign,difference_sign)
}
direction <- bind_rows(signs("MeCP2_null",joint$MeCP2_effect,joint$MeCP2_null-joint$MeCP2_wt),
  signs("Dnmt3a_cKO",d[["Dnmt3a cKO Effect size"]],d[["Dnmt3a cKO RNA-Seq RPKM"]]-d[["Dnmt3a wt RNA-Seq RPKM"]]))
print(direction)
save(direction,"direction.tsv")

# 19k.5  Compare M10 against one unambiguous, sufficiently overlapping RefSeq
# Require the shared bp to span at least 80% of the longer record. Maximize
# Jaccard overlap, breaking ties by RefSeq accession. Discard both genes if
# one RefSeq was selected twice. Preserve each historical failure separately.
reference <- joint %>% filter(chrom %in% autosomes) %>%
  mutate(consistent_ref = length == end-start,length = end-start) %>%
  rename(start_ref = start,end_ref = end,length_ref = length)
genes <- read_long(file.path(out,"genes.tsv.gz")) %>% select(gid,name,chrom,start,end,strand,length)
possible <- inner_join(genes,reference,by = c("name","chrom","strand"),relationship = "many-to-many") %>%
  mutate(common = pmax(0,pmin(end,end_ref)-pmax(start,start_ref)),jaccard = common/(length+length_ref-common),
         minimum_overlap = common/pmax(length,length_ref),sum_ref = m_ref+h_ref,frac_ref = h_ref/sum_ref)
eligible <- filter(possible,minimum_overlap >= .env$minimum_overlap,between(sum_ref,.000001,1.000001),
                   m_ref >= 0,h_ref >= 0)
select_one <- function(data) {
  data %>% arrange(gid,desc(jaccard),refseq) %>% distinct(gid,.keep_all = TRUE) %>%
    add_count(refseq,name = "selected_genes")
}
with_conflicts <- select_one(eligible)
preferred <- select_one(filter(eligible,consistent_ref))
ambiguous <- filter(preferred,selected_genes > 1L)
print(select(ambiguous,name,gid,refseq))
matched <- filter(preferred,selected_genes == 1L) %>% select(-selected_genes)
stopifnot(!anyDuplicated(matched$refseq),!anyDuplicated(matched$gid))
cat(nrow(mismatch),"length conflicts,",nrow(with_conflicts),"selections before length filter,",
    nrow(preferred),"after,",nrow(matched),"after ambiguous RefSeq exclusions\n")
save(possible,"candidates.tsv.gz")
save(with_conflicts,"before_length_filter.tsv.gz")
save(ambiguous,"ambiguous.tsv")
write_long(matched,file.path(out,"mellen_matched.tsv.gz"),digits = 10L)
