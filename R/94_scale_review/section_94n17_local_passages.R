# 94_scale_review/section_94n17_local_passages.R
# Which literature observations can be checked in another retained copy of the article?
# Unit    One PMCID and each original snippet or independently logged search.
# Inputs  94n15 receipts, local article XML and optionally another supplied XML directory.
# Outputs 94_scale_review/sources/{xml_check,logged_sentences,repeated_queries,
#         context_positions,expression_sentences}.tsv or files in an optional new comparison directory.
# From research/R on EC2 in mariner_env run
# Rscript 94_scale_review/section_94n17_local_passages.R

source("94_scale_review/evidence_files.R")
source("94_scale_review/document_text.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
locations <- file.path(work,c("downloads/literature","retained/polycomb/downloads/literature"))
extra <- Sys.getenv("BAP1_SCALE_XML","")
if (nzchar(extra)) locations <- c(locations,extra)
output <- Sys.getenv("BAP1_SCALE_XML_RESULT",evidence)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
requests <- read_scale("article_receipts.tsv",evidence)
passages <- read_scale("passages.tsv",evidence)
search <- read_scale("expression_counts.tsv",evidence)
contexts <- read_scale("expression_contexts.tsv",evidence)

# 1. Retain missing source identities. Match by PMCID and the article's
# own DOI, not by a phrase shared by two papers. Different XML wrappers
# can produce identical decoded text. Compare lengths separately.
locate <- function(pmcid) {
  files <- file.path(locations,paste0(pmcid,".xml"))
  q <- which(file.exists(files))
  if (length(q)) q[1] else NA_integer_
}
requests$location <- vapply(requests$pmcid,locate,integer(1))
requests$available <- !is.na(requests$location)
print(table(requests$tier,requests$available))
print(subset(requests,available))
text <- list()
checks <- list()
for (i in which(requests$available)) {
  d <- requests[i,]
  file <- file.path(locations[d$location],paste0(d$pmcid,".xml"))
  content <- article_text(file)
  doc <- xml2::read_xml(content$raw,options=c("NONET","RECOVER"))
  doi <- xml2::xml_text(xml2::xml_find_first(doc,"//article-meta/article-id[@pub-id-type='doi']"))
  stopifnot(!is.na(doi),tolower(doi)==tolower(registry$doi[match(d$id,registry$id)]))
  text[[d$id]] <- content
  checks[[d$id]] <- data.frame(id=d$id,doi,sha256=digest::digest(file,file=TRUE,algo="sha256"),
            observed_body=content$body,observed_chars=nchar(content$primary),
            text_sha256=sha(content$primary),secondary_sha256=sha(content$secondary))
}
status <- merge(requests,do.call(rbind,checks),by="id",all.x=TRUE)
print(subset(status,available,select=c(id,body,observed_body,characters,observed_chars)))
write_precise(status,file.path(output,"xml_check.tsv"))

# 2. A primary search prefix is not the full sentence. Count exact
# matches in the corresponding source, retaining repeats. Where the
# original search expression is unknown we can check the output but
# cannot infer all the sentences that were eligible.
check_sentence <- list()
for (id in names(text)) {
  p <- passages[passages$id==id,]
  x <- text[[id]]$primary
  full <- sentences(x)
  first <- substring(full,1L,600L)
  logged <- vapply(seq_len(nrow(p)),function(i)
      sub("^  > ","",load_lines(p$file[i])[p$line[i]]),"")
  p$in_text <- vapply(logged,grepl,TRUE,x=x,fixed=TRUE)
  p$matches <- vapply(logged,function(z) sum(first==z),integer(1))
  p$first_match <- match(logged,first)
  check_sentence[[id]] <- p
}
saved <- do.call(rbind,check_sentence)
print(with(saved,table(id,in_text)))
write_precise(saved,file.path(output,"logged_sentences.tsv"))

# 3. Use each logged regular expression unchanged. Store all hit
# positions. Recover the old context margin only when the retained
# first six contexts uniquely specify it. This tests rendering of
# stored passages separately from recomputing the match count.
selected <- subset(search,id %in% names(text))
new <- positions <- example_sentences <- list()
for (i in seq_len(nrow(selected))) {
  row <- selected[i,]
  # For comparison, apply the first reader's six-sentence default
  # to the second reader's *known* patterns. The primary query strings
  # themselves were not logged and are not inferred.
  sentences_found <- sentence_search(text[[row$id]]$primary,row$pattern)
  if (nrow(sentences_found)) example_sentences[[i]] <- data.frame(id=row$id,file=row$file,
           query=row$line,sentence=sentences_found$sentence,display_sha256=sha(sentences_found$display))
  x <- text[[row$id]]$secondary
  result <- context_search(x,row$pattern,margin=0L)
  expected <- contexts[contexts$file==row$file & contexts$query==row$line,]
  exact <- integer()
  if (nrow(expected) && result$n>=nrow(expected)) {
    # The recorded display length after removing "  ..." and "..."
    # bounds the historical context on either side, including clipping.
    displayed <- load_lines(row$file,followup)[expected$line]
    upper <- max(nchar(displayed)-8L)
    first <- result$start[1]
    last <- first+result$length[1]-1L
    candidate <- 0:upper
    lengths <- pmin(nchar(x),last+candidate)-pmax(1L,first-candidate)+1L
    candidates <- candidate[lengths==nchar(displayed[1])-8L]
    exact <- candidates[vapply(candidates,function(margin)
              identical(context_search(x,row$pattern,margin)$displays,displayed),TRUE)]
  }
  new[[i]] <- data.frame(row,observed_characters=nchar(x),observed=result$n,
                     margin=if(length(exact)==1L) exact else NA_integer_,
                     possible_margins=length(exact))
  if (result$n) positions[[i]] <- data.frame(id=row$id,file=row$file,query=row$line,
                  rank=seq_len(result$n),start=result$start,characters=result$length)
}
repeated <- do.call(rbind,new)
print(repeated[c("id","pattern","hits","observed","margin")],row.names=FALSE)
write_precise(repeated,file.path(output,"repeated_queries.tsv"))
write_precise(do.call(rbind,example_sentences),file.path(output,"expression_sentences.tsv"))
write_precise(do.call(rbind,positions),file.path(output,"context_positions.tsv"))
cat("Saved",length(text),"article checks and",nrow(repeated),"query recounts in",output,"\n")
