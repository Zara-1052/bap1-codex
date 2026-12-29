# Rscript verification/core/catalog/check_bundles.R
# Which copies contain the same scientific text? Work from unpacked
# notebook sources, after verify_snapshot.py. No service call or export.
# Unit: one document part, then a local v1 or v2 file and its byte span.
# Outputs: bundles.tsv, content_ranges.tsv, copied_markers.tsv, local_counts.tsv.
source("shared/precision.R")
folder <- "verification/core/catalog"
notebook <- "../notebook"
package <- file.path(notebook,"Catalog/Packaging")
manifest <- read.delim(file.path(package,"contents.tsv"))
parts <- read.delim(file.path(folder,"parts.tsv"))
failed <- "Review - Audit Contacts - Collection 02.md"
replacement <- "Hi-C Contacts - Loop Lineage, Panels and Verification.txt"
members <- parts[grepl("^Sources/0[1-6] ",parts$copy),]
detailed <- parts[startsWith(parts$copy,"Sources/07 - Detailed Opus Audit/"),]
read_bytes <- function(f) readBin(f,"raw",file.info(f)$size)
sha <- function(raw) digest::digest(raw,algo="sha256",serialize=FALSE)
bytes <- function(s) charToRaw(enc2utf8(s))
line_count <- function(raw) sum(raw==as.raw(10))
ascii_words <- function(raw) {
    spaces <- as.integer(raw) %in% c(9:13,32)
    sum(!spaces & c(TRUE,head(spaces,-1)))
}

# 1. Use the same grouping checked independently by the original local
# packer. Recreate headings and separators, keeping all coordinates in
# bytes. Markdown punctuation outside the content varies by edition.
stopifnot(nrow(manifest)==328L,!anyDuplicated(manifest$original),
    !anyDuplicated(basename(members$copy)),setequal(basename(members$copy),manifest$original))
members <- members[match(manifest$original,basename(members$copy)),]
input <- lapply(file.path(notebook,members$copy),read_bytes)
source_words <- vapply(seq_along(input),function(i)
    if (endsWith(members$copy[i],".md")) ascii_words(input[[i]]) else 0L,0L)
if(any(source_words!=manifest$original_markdown_words)) {
    i <- which(source_words!=manifest$original_markdown_words)[1]
    stop(manifest$original[i],": ",source_words[i]," versus ",manifest$original_markdown_words[i])
}
extent <- function(name,version,part,data,prefix,offset,first) {
    # Mark only the payload. Generated headings do not introduce
    # scientific statements. Source indices count from one.
    a <- offset+length(prefix)
    start_line <- if(endsWith(part$copy,".md")) first+line_count(prefix) else NA
    data.frame(bundle=file.path("notebookLM",version,name),source=part$source,
        part=part$copy,start_byte=a,end_exclusive=a+length(data),
        bundle_first=start_line,bundle_last=start_line+part$last_line-part$first_line,
        source_first=part$first_line,source_last=part$last_line)
}
profiles <- list()
ranges <- list()
for (name in unique(manifest$upload)) {
    i <- which(manifest$upload==name)
    buf <- raw()
    where <- list()
    for (j in i) {
        prefix <- if (length(buf)) bytes("\n\n---\n\n") else raw()
        data <- input[[j]]
        if (endsWith(members$copy[j],".md") &&
                (length(i)>1L || startsWith(rawToChar(data),"<!--"))) {
            caption <- tools::file_path_sans_ext(manifest$original[j])
            prefix <- c(prefix,bytes(paste0("# ",caption,"\n\n")))
        }
        row <- extent(name,"v2",members[j,],data,prefix,length(buf),1L+line_count(buf))
        if (row$start_byte!=manifest$start_byte[j] || row$end_exclusive!=manifest$end_exclusive[j])
            stop("Wrong offset at ",manifest$original[j])
        buf <- c(buf,prefix,data)
        where[[length(where)+1L]] <- row
    }
    profiles[[file.path("notebookLM/v2",name)]] <- buf
    ranges[[name]] <- do.call(rbind,where)
}
early <- do.call(rbind,ranges)
version2 <- profiles
shared <- early[basename(early$bundle)!=failed,]
shared$bundle <- sub("^notebookLM/v2/","notebookLM/v1/",shared$bundle)
for (path in unique(shared$bundle))
    profiles[[path]] <- version2[[sub("^notebookLM/v1/","notebookLM/v2/",path)]]

# 2. The final set kept the older 183 documents and replaced the
# three-note Contacts collection. The detailed audit contributes 83.
# Only a prefix and path-comment syntax change. Check the inverse.
stopifnot(nrow(detailed)==83L,!anyDuplicated(basename(detailed$copy)))
plain_paths <- function(data) {
    original <- rawToChar(data)
    stripped <- gsub("(?m)^<!-- ([^<>\\r\\n]+[.]md) -->$","Source file: \\1",original,perl=TRUE)
    reversed <- gsub("(?m)^Source file: ([^\\r\\n]+[.]md)$","<!-- \\1 -->",stripped,perl=TRUE)
    stopifnot(!grepl("<!--",stripped,fixed=TRUE),identical(bytes(reversed),data))
    bytes(stripped)
}
extra <- lapply(seq_len(nrow(detailed)),function(i) {
    p <- detailed[i,]
    name <- basename(p$copy)
    data <- plain_paths(read_bytes(file.path(notebook,p$copy)))
    prefix <- bytes(paste0("# ",tools::file_path_sans_ext(name),"\n\n"))
    list(path=file.path("notebookLM/v1",name),data=c(prefix,data),
         index=extent(name,"v1",p,data,prefix,0L,1L))
})
for (item in extra) profiles[[item$path]] <- item$data
source <- version2[[file.path("notebookLM/v2",failed)]]
prefix <- bytes("Hi-C contacts audit\nLoop lineage, overlap panels and independent verification\n\n")
path <- file.path("notebookLM/v1",replacement)
profiles[[path]] <- c(prefix,plain_paths(source))
contacts <- early[basename(early$bundle)==failed,]
# In the replacement the converted comment length can change each
# byte offset. Prefix lengths up to the two boundaries are recomputed.
converted_length <- function(i)
    length(prefix)+length(plain_paths(source[seq_len(i)]))
contacts$bundle <- path
contacts$start_byte <- vapply(contacts$start_byte,converted_length,0L)
contacts$end_exclusive <- vapply(contacts$end_exclusive,converted_length,0L)
contacts$bundle_first <- contacts$bundle_first+line_count(prefix)
contacts$bundle_last <- contacts$bundle_last+line_count(prefix)
stopifnot(nrow(contacts)==3L)
ranges <- rbind(early,shared,do.call(rbind,lapply(extra,`[[`,"index")),contacts)
write_precise(ranges,file.path(folder,"content_ranges.tsv"))

# 3. Determine which local folder holds each version from names and
# content, regardless of the folder named in the old instructions.
local <- unlist(lapply(c("v1","v2"),function(v) {
    sub("^[.][.]/","",list.files(file.path("../notebookLM",v),full.names=TRUE))
}))
stopifnot(setequal(local,names(profiles)),setequal(names(profiles),ranges$bundle))
bundles <- data.frame(bundle=names(profiles),
    version=basename(dirname(names(profiles))),
    expected=vapply(profiles,sha,""),
    observed=vapply(names(profiles),function(x) sha(read_bytes(file.path("..",x))),""),
    bytes=lengths(profiles))
bundles$identical <- bundles$observed==bundles$expected
print(table(bundles$version,bundles$identical))
print(bundles[!bundles$identical,])
stopifnot(all(bundles$identical),!anyDuplicated(bundles[c("version","expected")]))
write_precise(bundles,file.path(folder,"bundles.tsv"))
markdown <- version2[endsWith(names(version2),".md")]
counts <- vapply(markdown,ascii_words,0L)
totals <- data.frame(earlier=length(version2),later=length(profiles)-length(version2),
    common=length(unique(shared$bundle)),markdown_words=sum(counts),
    smallest=min(counts),median=median(counts),largest=max(counts),under_1000=sum(counts<1000),
    size_2000_5100=sum(counts>=2000 & counts<=5100))
print(totals)
write_precise(totals,file.path(folder,"local_counts.tsv"))

# 4. Return each detected code line in a copy to the underlying paper,
# note, report or command. Check exact original text at that line.
marked <- read.delim("verification/embedded_code.tsv",quote="",comment.char="")
marked <- marked[grepl("^notebook(LM)?/",marked$source),]
all_lines <- new.env(parent=emptyenv())
get_line <- function(x,i) {
    if(!exists(x,envir=all_lines,inherits=FALSE))
        assign(x,readLines(file.path("..",x),warn=FALSE,encoding="UTF-8"),envir=all_lines)
    get(x,envir=all_lines)[i]
}
one_line <- function(x,i) {
    if(startsWith(x,"notebook/")) {
        member <- parts[parts$copy==sub("^notebook/","",x),]
        target <- member$source
        line <- if(is.na(member$first_line)) i else i+member$first_line-1L
    } else {
        member <- ranges[which(ranges$bundle==x & ranges$bundle_first<=i & i<=ranges$bundle_last),]
        target <- member$source
        line <- i-member$bundle_first+member$source_first
    }
    if (nrow(member)!=1L) stop("Non-unique source for ",x," at ",i)
    same <- identical(get_line(x,i),get_line(target,line))
    if(!same || is.na(get_line(x,i))) stop("Changed line in ",x," at ",i)
    data.frame(source=x,line=i,original=target,original_line=line,same)
}
entries <- do.call(rbind,Map(one_line,marked$source,marked$line))
write_precise(entries,file.path(folder,"copied_markers.tsv"))
cat(nrow(entries),"markers in",length(unique(entries$source)),"copies map to",
    nrow(unique(entries[c("original","original_line")])),"original lines in",
    length(unique(entries$original)),"sources\n")
