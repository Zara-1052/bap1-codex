# From research/R on EC2 in mariner_env   Rscript verification/rna/check_65gs03_bedcov.R
# No original scratch matrices survive. Compare every alignment
# assignment directly against bedcov, and unions against the multi-
# region iterator. Save a digest and the first mismatch per vector.
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
tool <- Sys.getenv("SAMTOOLS","/data2/codex/work/environments/mariner_env/bin/samtools")
root <- file.path(gst_replay,"read_counts")
dir.create(root,recursive=TRUE,showWarnings=FALSE)
bed <- file.path(scale_tables,"bed")
library <- gst_libraries()
peaks <- read_scale("scale_windows.rds")
peaks <- peaks[peaks$chrom %in% autosomes,]
genes <- read_scale("scale_genes.tsv")
earlier <- readLines(file.path(old_scale,"verify/logs/v_wincov.log"))
print(system2(tool,"--version",stdout=TRUE)[1])
# Construct three independent query files. The raw input order
# differs from both release and measurement order.
files <- c(window=file.path(bed,"win_all_id.sorted.bed"),body=file.path(bed,"genes4.bed"),
           restored=file.path(root,"genes_restored.bed"))
write.table(genes[c("chrom","a","restored_end","gene")],files[["restored"]],
            sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
compare <- function(current,reference,id,kind) {
  stopifnot(length(reference)==length(current))
  j <- which(reference!=current)
  data.frame(track=id,kind,entries=length(current),total=sum(current),different=length(j),
     max_abs=max(abs(current-reference)),first=j[1],current=current[j[1]],reference=reference[j[1]],
     r_hash=integer_hash(current),ref_hash=integer_hash(reference),pass=length(j)==0L)
}
measure <- function(i) {
  name <- library$track[i]
  path <- library$bam[i]
  current <- readRDS(file.path(scale_tables,"reads",paste0(name,".rds")))
  results <- list()
  targets <- if(library$stage[i]=="adult") names(files) else "window"
  for (kind in targets) {
    args <- c("bedcov","-c","-Q","30",files[[kind]],path)
    ref <- data.table::fread(cmd=paste(shQuote(tool),paste(shQuote(args),collapse=" ")),header=FALSE,
                       nThread=1L,data.table=FALSE,sep="\t",na.strings=NULL)
    stopifnot(ncol(ref)==6L)
    if (kind=="window") {
      order <- match(peaks$row_id,ref$V4)
      stopifnot(!anyNA(order),!anyDuplicated(order),length(order)==nrow(ref),all(peaks$chrom==ref$V1[order]),
                all(peaks$a==ref$V2[order]),all(peaks$b==ref$V3[order]))
    } else {
      order <- match(genes$gene,ref$V4)
      end <- if(kind=="body") genes$b else genes$restored_end
      stopifnot(!anyNA(order),!anyDuplicated(order),length(order)==nrow(ref),all(genes$chrom==ref$V1[order]),
                all(genes$a==ref$V2[order]),all(end==ref$V3[order]))
    }
    results[[kind]] <- compare(current[[kind]],ref$V6[order],name,kind)
  }
  for (kind in c("up","down","all")) {
    args <- c("view","-c","-M","-q","30","-F","0x704","-L",file.path(bed,paste0("win_",kind,".merged.bed")),path)
    ref <- system2(tool,shQuote(args),stdout=TRUE)
    stopifnot(length(ref)==1L,is.null(attr(ref,"status")))
    results[[kind]] <- compare(sum(current$by_chrom[[kind]]),as.numeric(ref),name,kind)
  }
  row <- grep(paste0(" ",name," "),earlier,value=TRUE)
  stopifnot(length(row)==1)
  expected <- as.numeric(sub(".*total_q30_aut_reads=","",row))
  results$totals <- compare(sum(current$by_chrom$total),expected,name,"totals")
  records <- do.call(rbind,results)
  write_precise(records,file.path(root,paste0(name,".tsv")))
  cat(name,sum(records$entries),"checked,",sum(records$different),"different\n")
  records
}
results <- parallel::mclapply(seq_len(nrow(library)),measure,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.data.frame,TRUE))
if(length(failed)) {print(library[failed,]);print(results[[failed[1]]]);stop("Review failed BAM comparisons")}
evidence <- do.call(rbind,results)
write_precise(evidence,file.path(gst_checks,"65gs03_bedcov.tsv"))
print(aggregate(cbind(entries,different)~kind,evidence,sum))
stopifnot(all(evidence$pass))
