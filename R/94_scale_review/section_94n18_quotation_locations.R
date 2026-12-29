# 94_scale_review/section_94n18_quotation_locations.R
# Can a reader locate the attributed phrases in the saved evidence?
# Unit    A quoted phrase, its article assignment and a stored passage.
# Inputs  94n13 abstract lines, 94n15 source-specific passages and the two reviews.
# Outputs 94_scale_review/sources/{quotation_checks,quotation_locations,qualifiers}.tsv.
# From research/R run
# Rscript 94_scale_review/section_94n18_quotation_locations.R

source("94_scale_review/evidence_files.R")
abstracts <- read_scale("abstracts.tsv",evidence)
snippets <- read_scale("passages.tsv",evidence)
contexts <- read_scale("expression_contexts.tsv",evidence)
review <- load_lines("review.md",study)
second <- load_lines("verify/README.md",study)
# 1. Assign only quoted source phrases. Exclude section labels,
# search terms, proposed edits and comments about the lab's own data.
# Each row lists the source IDs for successive quoted phrases.
# A dash marks an intervening label that is not a source quotation.
first_map <- list(
 "18"="CST_blog","19"=rep("Patel2024",2),"20"=rep("Skene2017",2),"26"="Bonhoure2014",
 "75"=c("DiffBind_vignette","-","Lovén2012"),"76"=c("Robinson2010","DiffBind_vignette"),
 "77"="Lun2016","78"="Bonhoure2014","79"="Shao2012","80"=c("Patel2024","Dickson2020"),
 "81"=c("-","Meers2019","CST_blog","CST_blog"),"82"=c("Skene2017","Skene2017","CST_blog"),
 "83"="CST_blog","84"=c("SNAP_CUTANA_guide","-","-"),"85"="Grzybowski2015","86"="Dickson2020",
 "87"="ChIPseqSpikeInFree_README","89"=rep("Salzler2026",2),"91"="Guertin2018",
 "100"=c("DiffBind_vignette","Fursova2021"),"103"=rep("Ambani2026",2),
 "104"=rep("Ambani2026",3),"108"=rep("Meers2019",2),"115"=c("-","Meers2019"),
 "116"=c("EpiCypher_Ecoli_TDS","EpiCypher_Ecoli_TDS","-"),"122"="DiffBind_vignette",
 "168"=c("Meers2019","-","Fursova2021","Patel2024"),"179"="Skene2018")
second_map <- list(
 "11"="Parmar2025","15"="Ambani2026","69"=rep("Patel2024",2),"70"=rep("Skene2017",2),
 "71"="CST_blog","72"="Bonhoure2014","73"="Parmar2025","74"=c("-","-","-","Roule2026"),
 "85"=rep("Parmar2025",2),"86"=c("-","Parmar2025","Bonhoure2014"),
 "93"=rep("DiffBind_vignette",2),"94"="Lun2016","95"="Ambani2026",
 "97"="ChIPseqSpikeInFree_README","128"=rep("Salzler2026",3),"171"=rep("Fursova2021",2),
 "172"="Patel2024","173"=rep("Meers2019",2),"174"="Skene2018",
 "187"="Bonhoure2014","188"="Parmar2025","189"=rep("Patel2024",3),"190"="Skene2017",
 "191"=rep("Fursova2021",2),"192"="Kolovos2020","193"="Meers2019","194"="Lun2016",
 "195"="Lovén2012","196"="Egan2016","198"="Colando2025","200"="Skene2018",
 "203"=rep("Ambani2026",6),"204"=rep("CST_blog",3),"206"="Salzler2026","214"="Ambani2026")
quotations <- function(document,map,label) {
  do.call(rbind,lapply(names(map),function(index) {
    s <- document[as.integer(index)]
    q <- regmatches(s,gregexpr('"[^"]+"',s))[[1]]
    id <- map[[index]]
    stopifnot(length(q)==length(id))
    d <- data.frame(source=label,line=as.integer(index),ordinal=seq_along(q),id,
                    words=substring(q,2L,nchar(q)-1L))
    d[d$id!="-",]
  }))
}
quotes <- rbind(quotations(review,first_map,"review.md"),quotations(second,second_map,"verify/README.md"))
stopifnot(all(quotes$id %in% registry$id))

# 2. Match each phrase only to its attributed source. Some excerpts
# are split across adjacent lines in the local vignette or vendor PDF.
# Preserve the actual line number where possible, or the file section.
extract <- function(d,dir,prefix) {
  do.call(rbind,lapply(unique(d$file),function(file) {
    z <- d[d$file==file,]
    data.frame(id=z$id,file=paste0(prefix,file),line=z$line,
           words=load_lines(file,dir)[z$line])
  }))
}
corpus <- rbind(extract(snippets,primary,"logs/"),
                extract(contexts,followup,"verify/logs/"))
for (i in which(!is.na(abstracts$ref))) {
  d <- abstracts[i,]
  corpus <- rbind(corpus,data.frame(id=d$ref,file=paste0("logs/",d$file),line=d$line+3L,
                  words=load_lines(d$file)[d$line+3L]))
}
other <- c(DiffBind_vignette="diffbind_vignette.log",SNAP_CUTANA_guide="vendor_snap_cutana.log",
       EpiCypher_Ecoli_TDS="vendor_ecoli_yeast.log")
for (id in names(other)) {
  file <- other[[id]]
  text <- load_lines(file)
  if (id=="EpiCypher_Ecoli_TDS") text <- head(text,grep("^# CST ",text)-1L)
  corpus <- rbind(corpus,data.frame(id,file=paste0("logs/",file),line=1L,words=paste(text,collapse=" ")))
}
# 3. Exact phrases and typographic variants are different evidence.
# For an ellipsis retain only ordered matches within the same stored
# excerpt. Never infer that a failed literal search refutes the claim.
normalize <- function(z) {
  z <- stringi::stri_trans_nfkc(z)
  z <- gsub("\\DBA","DBA",z,fixed=TRUE)
  z <- gsub("[’‘]","'",z)
  z <- gsub("[‐‑–—]","-",z)
  z <- sub("[s]","",z,fixed=TRUE)
  z <- gsub("\\[ *([0-9]+) *\\]","[\\1]",z)
  tolower(gsub("[[:space:]]+"," ",z))
}
in_order <- function(x,parts) {
  for (part in parts[nzchar(parts)]) {
    i <- regexpr(part,x,fixed=TRUE)[1]
    if (i<0L) return(FALSE)
    x <- substring(x,i+nchar(part))
  }
  TRUE
}
found <- list()
for (i in seq_len(nrow(quotes))) {
  phrase <- quotes$words[i]
  z <- corpus[corpus$id==quotes$id[i],]
  exact <- grepl(phrase,z$words,fixed=TRUE)
  normalized <- grepl(normalize(phrase),normalize(z$words),fixed=TRUE)
  parts <- normalize(trimws(strsplit(phrase,"…",fixed=TRUE)[[1]]))
  ordered <- vapply(normalize(z$words),in_order,TRUE,parts=parts)
  method <- ifelse(exact,"exact",ifelse(normalized,"typography",ifelse(ordered,"ellipsis","absent")))
  keep <- method!="absent"
  quotes$displays[i] <- sum(keep)
  quotes$best[i] <- if (any(exact)) "exact" else if (any(normalized)) "typography" else
                    if (any(ordered)) "ellipsis" else "unlocated"
  if (any(keep)) found[[i]] <- data.frame(quote=i,z[keep,c("id","file","line")],method=method[keep])
}
quotes$quote <- seq_len(nrow(quotes))
quotes$sha256 <- sha(quotes$words)
quotes$words <- NULL
print(with(quotes,table(source,best)))
print(subset(quotes,best=="unlocated",select=c(source,line,ordinal,id)))
source_table(quotes,"quotation_checks.tsv")
source_table(do.call(rbind,found),"quotation_locations.tsv")

# 4. Two phrases need the stated source to be distinguished from
# a similar passage elsewhere. Keep these additional diagnostics
# separate from the direct phrase tests.
v <- load_lines("grep_preprints.log",followup)
reported <- quotes[quotes$source=="verify/README.md" & quotes$line==95,]
document <- c("Ambani_v1","Ambani_v2")
index <- c(99L,107L)
d <- data.frame(document,line=index,warning=grepl("very promiscuous binding",v[index],fixed=TRUE),
  specifies_absent_peaks=grepl("without detected peaks",v[index],fixed=TRUE),
  uses_parentheses=grepl("(without detected peaks)",v[index],fixed=TRUE))
vendor <- corpus$words[corpus$id=="EpiCypher_Ecoli_TDS"]
terms <- data.frame(document="EpiCypher_Ecoli_TDS",line=1L,
  describes_fragments=grepl("Fragmented DNA",vendor,fixed=TRUE),
  includes_quoted_words=grepl("digested and purified",vendor,fixed=TRUE))
print(d)
print(terms)
source_table(data.table::rbindlist(list(d,terms),fill=TRUE),"qualifiers.tsv")
cat("Saved the location of each matching passage in",evidence,"\n")
