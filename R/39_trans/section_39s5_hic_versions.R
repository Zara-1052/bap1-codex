# 39_trans/section_39s5_hic_versions.R
# Which normalization vectors are actually present in each Juicer file?
# Unit  a .hic header or an indexed normalization vector at one resolution
# Inputs  merged files from the review and individual 30c Juicer libraries
# Outputs  39_trans/tables/{hic_sources.tsv,hic_attributes.tsv,hic_vectors.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39s5_hic_versions.R

source("39_trans/maps.R")
root <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"hic")
merged <- CJ(folder=c("250402","250831"),library=c("ctrl_merged","mut_merged"))
merged[, `:=`(stage=ifelse(folder=="250402","adult","P13"),
             file=file.path(root,folder,paste0(library,".hic")))]
individual <- fread("30_loops/tables/juicer_libraries.tsv")
entries <- rbind(merged[,.(stage,library,file)],individual[,.(stage,library,file)])
entries[, id := paste(stage,library,sep="_")]

# 39s5.1  Decode the original header and index without fetching pixels ----
# Hi-C v9 stores unsigned offsets as eight little-endian bytes. Double
# precision is exact for every byte position in these retained files.
read_header <- function(path) {
    handle <- file(path,"rb")
    on.exit(close(handle))
    word <- function() {
        bytes <- raw()
        repeat {
            x <- readBin(handle,"raw",n=1L)
            if (!length(x)) stop("Unterminated .hic string in ",path)
            if (as.integer(x)==0L) return(rawToChar(bytes))
            bytes <- c(bytes,x)
        }
    }
    integer32 <- function() readBin(handle,"integer",n=1L,size=4L,endian="little")
    offset <- function() {
        raw <- readBin(handle,"raw",n=8L)
        stopifnot(length(raw)==8L)
        position <- sum(as.numeric(raw)*256^(0:7))
        if (position>=2^53) stop("Inexact index offset in ",path)
        position
    }
    magic <- word()
    version <- integer32()
    stopifnot(magic=="HIC",version %in% c(8L,9L))
    master <- offset()
    genome <- word()
    index <- length_index <- NA_real_
    if (version>=9L) {
        index <- offset()
        length_index <- offset()
    }
    n <- integer32()
    attributes <- rbindlist(lapply(seq_len(n),function(i) {
        key <- word()
        data.table(attribute=key,value=word())
    }))
    vectors <- data.table()
    if (version>=9L) {
        seek(handle,index,origin="start")
        n_vectors <- integer32()
        vectors <- rbindlist(lapply(seq_len(n_vectors),function(i) {
            name <- word()
            chrom <- integer32()
            unit <- word()
            resolution <- integer32()
            position <- offset()
            bytes <- offset()
            data.table(name,chrom,unit,resolution,position,bytes)
        }))
        stopifnot(all(vectors$position+vectors$bytes <= file.size(path)))
    }
    summary <- data.table(version,genome,master,index,length_index,attributes=n,
                  vectors=nrow(vectors),types=paste(sort(unique(vectors$name)),collapse=","),
                  has_statistics=any(attributes$attribute=="statistics"))
    list(attributes=attributes,vectors=vectors,summary=summary)
}

# 39s5.2  Keep the merged and per-library normalizations separate ----------
# The presence of an index is evidence for its availability in this copy.
# It cannot by itself identify the option chosen at loop detection.
headers <- setNames(lapply(entries$file,read_header),entries$id)
values <- rbindlist(lapply(headers,"[[","attributes"),idcol="id")
vectors <- rbindlist(lapply(headers,"[[","vectors"),idcol="id",fill=TRUE)
summary <- cbind(entries,rbindlist(lapply(headers,"[[","summary")))
print(summary[,.(id,version,attributes,vectors,types,has_statistics)])
write_precise(summary,file.path(out,"hic_sources.tsv"))
write_precise(values,file.path(out,"hic_attributes.tsv"))
write_precise(vectors,file.path(out,"hic_vectors.tsv.gz"))
cat("Saved all Juicer vector names and header fields in",out,"\n")
