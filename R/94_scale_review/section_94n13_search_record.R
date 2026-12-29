# 94_scale_review/section_94n13_search_record.R
# What did the retained literature searches actually display?
# Unit    One query, returned candidate, abstract receipt or search-log entry.
# Inputs  Seven original reference fields and retained Europe PMC and web logs.
# Outputs 94_scale_review/sources/{queries,screened,abstracts,web_queries,
#         search_support}.tsv.
# From research/R in mariner_env run
# Rscript 94_scale_review/section_94n13_search_record.R

source("94_scale_review/evidence_files.R")
searches <- paste0("epmc_search",1:5,".log")
abstracts <- c("epmc_abstracts_recent.log","epmc_abstracts_nonOA.log",
               "epmc_abstracts_patel.log","epmc_abstract_untargeted.log")

# 1. Every printed query is retained, including queries with no
# records. Title searches requested at most five records. The broader
# list queries also retained the server's total before the page limit.
read_queries <- function(file) {
  lines <- load_lines(file)
  positions <- which(startsWith(lines,"## Q: "))
  end <- c(positions[-1]-1L,length(lines))
  queries <- candidates <- list()
  for (i in seq_along(positions)) {
    j <- positions[i]
    text <- substring(lines[j],7L)
    broad <- grepl(" | hits: ",text,fixed=TRUE)
    hits <- if (broad) as.integer(sub(".*[|] hits: ","",text)) else NA_integer_
    query <- sub(" [|] hits: .*","",text)
    rows <- which(seq_along(lines)>j & seq_along(lines)<=end[i] & grepl("\t",lines,fixed=TRUE))
    # The final broad-search log omits its requested page length.
    # Keep the observed list length distinct from that unknown setting.
    page <- if (!broad) 5L else if (file=="epmc_search3.log") 25L else NA_integer_
    queries[[i]] <- data.frame(file,line=j,query,mode=if (broad) "list" else "title",
         requested=page,hits,shown=length(rows),unseen=hits-length(rows))
    if (!length(rows)) next
    fields <- c("pmid","pmcid","doi","year","journal")
    if (!broad) fields <- c(fields,"open","authors")
    fields <- c(fields,"title")
    record <- strsplit(lines[rows],"\t",fixed=TRUE)
    if (!all(lengths(record)==length(fields))) {print(record);stop("Incomplete search line")}
    d <- as.data.frame(do.call(rbind,record))
    names(d) <- fields
    # Hash the complete stored line, so a title shortened by the
    # original 300 or 400 character limit remains identifiable.
    d$ref <- resolve(d$doi,d$pmid,d$pmcid)
    d$at_cap <- nchar(lines[rows])==if (broad) 300L else 400L
    candidates[[i]] <- data.frame(file,line=rows,query_line=j,order=seq_along(rows),
          d[c("pmid","pmcid","doi","year","ref","at_cap")],line_sha256=sha(lines[rows]))
  }
  list(query=do.call(rbind,queries),records=do.call(rbind,candidates))
}
first <- read_queries(searches[1])
print(head(first$query))
print(head(first$records[c("file","line","query_line","order","pmid","ref")]))
all <- c(list(first),lapply(searches[-1],read_queries))
queries <- do.call(rbind,lapply(all,"[[","query"))
screened <- do.call(rbind,lapply(all,"[[","records"))
print(subset(queries,shown==0 | !is.na(hits),select=c(file,line,hits,shown,unseen)))
print(with(screened,table(file,is.na(ref))))
source_table(queries,"queries.tsv")
source_table(screened,"screened.tsv")

# 2. For a retained core-record summary preserve the OA field, the
# character caps and the DOI. Four abstracts belong to preprints in
# the final table. A search hit alone is not evidence of a full text.
read_abstract <- function(file) {
  lines <- load_lines(file)
  marks <- which(lines==strrep("=",80L))
  do.call(rbind,lapply(marks,function(i) {
    z <- strsplit(lines[i+1L]," ",fixed=TRUE)[[1]]
    stopifnot(startsWith(lines[i+3L],"TITLE: "),startsWith(lines[i+4L],"ABSTRACT: "))
    abstract <- sub("^ABSTRACT: ","",lines[i+4L])
    data.frame(file,line=i+1L,pmid=z[1],pmcid=z[2],doi=z[3],year=z[4],
      open=sub("OA=","",tail(z,1)),authors=nchar(lines[i+2L]),characters=nchar(abstract),
      capped=nchar(abstract)==3000L,title_sha256=sha(lines[i+3L]),abstract_sha256=sha(abstract))
  }))
}
records <- do.call(rbind,lapply(abstracts,read_abstract))
records$ref <- resolve(records$doi,records$pmid,records$pmcid)
print(records[c("ref","year","open","characters","capped")])
source_table(records,"abstracts.tsv")

# 3. Keep logged web searches as separate channels. Multiple
# references can be selected from a single query. A selected source
# can also be absent from the saved candidate pages.
web <- load_lines("websearch.md")
i <- grep("^[0-9]+[.] ",web)
web_queries <- data.frame(line=i,query=sub("^.*\x60([^\x60]+)\x60.*$","\\1",web[i]),
                   note_line=i+1L,summary_sha256=sha(web[i+1L]))
source_table(web_queries,"web_queries.tsv")
counts <- function(ids) as.integer(table(factor(ids,levels=registry$id)))
links <- data.frame(registry[c("id","access_tier")],screened=counts(screened$ref),
                    abstracts=counts(records$ref))
print(with(links,table(access_tier,screened>0,abstracts>0)))
source_table(links,"search_support.tsv")
cat(nrow(queries),"queries,",nrow(screened),"candidate rows and",nrow(records),
    "abstract receipts saved in",evidence,"\n")
