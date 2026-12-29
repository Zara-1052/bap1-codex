# 94_scale_review/section_94n15_passage_record.R
# Which reported claims have retained passages, and which searches returned no matches?
# Unit    A stored source, passage heading, individual excerpt or search expression.
# Inputs  Primary and independent normalization literature logs and source ledger.
# Outputs 94_scale_review/sources/{article_receipts,passage_groups,passages,
#         expression_counts,expression_contexts,independent_access}.tsv.
# From research/R run
# Rscript 94_scale_review/section_94n15_passage_record.R

source("94_scale_review/evidence_files.R")
# 1. Two PMC retrievals stopped at front matter. The first Europe
# PMC full-text command left an empty log, so it contributes no
# article count. Retain the NCBI receipt for each attempted identity.
lines <- load_lines("fetch_fulltext_ncbi.log")
i <- grep("^PMC[0-9]+ OK ",lines)
receipt <- strsplit(lines[i]," ",fixed=TRUE)
articles <- data.frame(line=i,pmcid=vapply(receipt,"[","",1),
      characters=as.integer(vapply(receipt,"[","",3)),body=endsWith(lines[i]," BODY"))
j <- match(articles$pmcid,registry$pmcid)
articles$id <- registry$id[j]
articles$tier <- registry$access_tier[j]
stopifnot(!anyNA(j),!anyDuplicated(j))
print(with(articles,table(tier,body)))
print(subset(articles,!body))
source_table(articles,"article_receipts.tsv")

# 2. The primary search logs preserve headings and snippets but
# usually omit the exact search expressions and requested hit limit.
# This crosswalk follows the headings, including repeated sources.
# A query about context can be recorded without a prefixed sentence.
heading_ids <- list(
  ambani=rep("Ambani2026",3),ambani_v2="Ambani2026",
  basin_gnomes=c("Salzler2026","Roule2026"),
  cutrun=c("Meers2019","Skene2017","Meers2019","KayaOkur2019","Meers2019SEACR"),
  extra=c("Fursova2021","Colando2025","Lun2016"),
  lab_esc=rep(c("Parmar2025","Fursova2021"),2),
  meers_totaldna="Meers2019",minute="Kumar2019",
  misc=c("Kolovos2020","Sidoli2016","Cheung2018","HicksIrizarry2015","Nordin2023","Bressan2024"),
  norm1=c("Robinson2010","Lun2016","Lovén2012","Reske2020","Egan2016","Bonhoure2014"),
  norm2=c("Egan2016","Bonhoure2014","Guertin2018","Hu2015"),
  norm3=c("Hu2015","Kumar2019","Orlando2014","Chen2015"),
  norm4=c("Shao2012","Tu2021","Dickson2020","Dickson2023"),
  norm5=c("Dickson2020","Grzybowski2015","Shah2018"),
  norm6=c("Grzybowski2015","Colando2025","deMello2024"),
  norm7=c("Blanco2021","Tallan2025","LiangKeles2012","Diaz2012"),
  patel=c("Patel2024","Patel2026","TaylorPosch2014","Patel2024","Patel2026"),
  rossinnes="RossInnes2012",skene2017_fursova_context=c("Skene2017","Fursova2021"))
logs <- paste0("claims_",names(heading_ids),".log")
stopifnot(setequal(logs,list.files(primary,pattern="^claims_.*[.]log$")))
names(heading_ids) <- logs
heading_ids$web_sources_grep.log <- c("CST_blog","ChIPseqSpikeInFree_README","EpiCypher_support")
groups <- passages <- list()
for (file in names(heading_ids)) {
  text <- load_lines(file)
  indices <- which(startsWith(text,"### "))
  ids <- heading_ids[[file]]
  stopifnot(length(indices)==length(ids),all(ids %in% registry$id))
  end <- c(indices[-1L]-1L,length(text))
  for (i in seq_along(indices)) {
    id <- ids[i]
    title <- substring(text[indices[i]],5L)
    k <- match(id,registry$id)
    if (grepl("PMC[0-9]+",title) && !grepl(registry$pmcid[k],title,fixed=TRUE))
       stop("Check source mapping of ",title)
    selected <- which(seq_along(text)>indices[i] & seq_along(text)<=end[i] & nzchar(trimws(text)))
    key <- paste(file,indices[i])
    groups[[key]] <- data.frame(file,line=indices[i],id,title,shown=length(selected))
    if (!length(selected)) next
    prefix <- startsWith(text[selected],"  > ")
    sentence <- sub("^  > ","",text[selected])
    passages[[key]] <- data.frame(file,line=selected,id,heading=indices[i],
        order=seq_along(selected),prefixed=prefix,characters=nchar(sentence),
        at_600=nchar(sentence)==600,sha256=sha(sentence))
  }
}
claims <- do.call(rbind,groups)
snippets <- do.call(rbind,passages)
print(subset(claims,shown==0))
print(with(snippets,table(prefixed,at_600)))
source_table(claims,"passage_groups.tsv")
source_table(snippets,"passages.tsv")

# 3. The second reader printed the case-insensitive pattern and
# total count, but no more than six contexts. Store both quantities
# so absence of evidence and a truncated search remain distinguishable.
aliases <- c(GNOMES_v1="Roule2026",Ambani_v1="Ambani2026",Ambani_v2="Ambani2026",
          BASIN_v1="Salzler2026",SpikeInFree_README="ChIPseqSpikeInFree_README")
queries <- saved <- list()
for (file in c(paste0("grep_sources_",1:4,".log"),"grep_preprints.log")) {
  lines <- load_lines(file,followup)
  sources <- which(startsWith(lines,"## "))
  patterns <- which(startsWith(lines,"### /"))
  for (j in patterns) {
    head <- max(sources[sources<j])
    document <- sub(" [(][0-9]+ chars of text[)]$","",substring(lines[head],4L))
    name <- sub("[.](xml|html|md)$","",document)
    id <- if (name %in% names(aliases)) aliases[[name]] else name
    stopifnot(id %in% registry$id)
    chars <- as.integer(sub(".*[(]([0-9]+) chars of text[)]$","\\1",lines[head]))
    pattern <- sub("/ : [0-9]+ match[(]es[)]$","",substring(lines[j],6L))
    n <- as.integer(sub(".* : ([0-9]+) match[(]es[)]$","\\1",lines[j]))
    rows <- j+seq_len(min(6L,n))
    stopifnot(all(startsWith(lines[rows],"  ...")))
    key <- paste(file,j)
    queries[[key]] <- data.frame(file,line=j,document,id,characters=chars,pattern,
                      hits=n,displayed=length(rows),undisplayed=n-length(rows))
    if (length(rows)) saved[[key]] <- data.frame(file,line=rows,query=j,id,document,
                    rank=seq_along(rows),display_sha256=sha(lines[rows]))
  }
}
tests <- do.call(rbind,queries)
contexts <- do.call(rbind,saved)
print(subset(tests,hits==0,select=c(document,pattern)))
source_table(tests,"expression_counts.tsv")
source_table(contexts,"expression_contexts.tsv")

# 4. Independently inspected abstracts and package documentation
# were recorded outside the article expression headers. Keep this
# distinction visible when reviewing the claimed 24-source subset.
publisher <- read_scale("publisher_dates.tsv",evidence)
checked <- data.frame(id=registry$id,original_tier=registry$access_tier,
  metadata=registry$id %in% publisher$id,expression=registry$id %in% tests$id,
  supplementary=registry$id %in% c("Skene2018","DiffBind_vignette"))
checked$level <- ifelse(checked$expression | checked$supplementary,"text",
                 ifelse(checked$metadata,"metadata","primary only"))
# Front matter cannot support a judgement about the complete article.
checked$level[checked$id=="Jin2020"] <- "metadata"
print(table(checked$level))
source_table(checked,"independent_access.tsv")
cat(nrow(snippets),"passage entries,",nrow(tests),"expressions and",
    nrow(contexts),"saved contexts written to",evidence,"\n")
