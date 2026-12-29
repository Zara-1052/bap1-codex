# 81_joint_sites/section_81a_same_cytosines.R
# Are CAC and the other CH changes measured on identical sites in both groups?
# Unit: an oriented non-CG cytosine in a genomic band around a control site.
# Inputs: 80b regions, adult combined control and mutant EM-seq BigWigs,
# major mm10 FASTA, 66l2 combined totals and 34t1 grouped observations.
# Outputs: 81_joint_sites/noncg/{chr}.rds, {chr}.h5 for CAC and CC,
# tables/CH_{files,support,examples}.tsv and CH_inputs.tsv
# Working directory: research/R
# Rscript 81_joint_sites/section_81a_same_cytosines.R

source("81_joint_sites/site_geometry.R")
source("shared/geo_records.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
files <- setNames(file.path(repos,"new/noncg-combined",c("nonCG_ctrl.bw","nonCG_mut.bw")),c("ctrl","mut"))
out <- Sys.getenv("BAP1_CH_OUT",file.path(joint_root,"noncg"))
for (d in c(joint_tables,out)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
regions <- region_key()
targets <- strsplit(Sys.getenv("BAP1_CH_CHROMS",paste(autosomes,collapse=",")),",",fixed=TRUE)[[1]]
summaries <- if (identical(targets,autosomes)) joint_tables else out
chunk <- 5000000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
earlier <- read.delim("66_noncg/tables/combined_qc.tsv")
sizes <- mm10_lengths()

# 1. Use only observations shared by the two combined tracks.
# Each profile combines multiple libraries, so the comparison
# gives no direct estimate of uncertainty between mice.
read_contexts <- function(chr) {
  raw <- read_mm10_bytes(fasta,chr)
  stopifnot(length(raw)==sizes[chr])
  ref <- c(charToRaw("NN"),raw,charToRaw("NN"))
  bw <- reticulate::import("pyBigWig",convert=FALSE)
  tracks <- lapply(files,bw$open)
  on.exit(invisible(lapply(tracks,function(z) z$close())))
  stopifnot(all(vapply(tracks,function(z) reticulate::py_to_r(z$chroms(chr)),0)==length(raw)))
  support <- c(n_ctrl=0,n_mut=0,n_common=0)
  pieces <- list()
  for (start in seq.int(0L,length(raw)-1L,by=chunk)) {
    end <- min(start+chunk,length(raw))
    x <- lapply(tracks,function(handle) array_from_file(handle$values(chr,as.integer(start),
                                                 as.integer(end),numpy=TRUE)))
    keep <- which(is.finite(x$ctrl) & is.finite(x$mut))
    support <- support+c(sum(is.finite(x$ctrl)),sum(is.finite(x$mut)),length(keep))
    if (!length(keep)) next
    pos <- keep+start-1L
    classes <- ch_classes(ref,pos)
    stopifnot(max(Reduce(`+`,classes))<=1L)
    pieces[[as.character(start)]] <- lapply(classes,function(selected) {
      i <- keep[selected]
      data.frame(p=pos[selected],ctrl=x$ctrl[i],mut=x$mut[i])
    })
  }
  cat(chr,"observed sites:",support,"\n")
  counts <- earlier[earlier$chr==chr,names(support)]
  stopifnot(nrow(counts)==1L,all(support==as.numeric(counts)))
  list(parts=pieces,coverage=support)
}

# 2. For each context, mean the unrounded fractions at the same
# positions. A site can belong to more than one region. Deep-track
# denominators are independent of the CpG support calculated in 81b.
profile_chr <- function(chr) {
  source <- read_contexts(chr)
  panel <- regions[regions$chrom==chr, ]
  query <- joint_boundaries(panel)
  result <- data.frame(row=query$row,zone=query$zone)
  baseline <- as.data.frame(readRDS(file.path("34_regional/tables/deep",paste0(chr,".rds"))))
  stopifnot(all(baseline$start==seq.int(0L,sizes[chr]-1L,25000L)))
  path <- file.path(out,paste0(chr,".h5"))
  handle <- reticulate::import("h5py",convert=FALSE)$File(path,"w")
  on.exit(handle$close())
  support <- files <- example <- list()
  for (key in contexts) {
    obs <- data.table::rbindlist(lapply(source$parts,"[[",key))
    stopifnot(!is.unsorted(obs$p,strictly=TRUE),all(obs$ctrl>=0 & obs$ctrl<=1),
              all(obs$mut>=0 & obs$mut<=1))
    index <- dyad_index(obs$p,query$arms)
    result[[paste0("n",key)]] <- index$n
    for (group in c("ctrl","mut")) {
      label <- paste(key,group,sep="_")
      result[[label]] <- measure_arms(100*obs[[group]],index$edges,index$n)
    }
    # Compare all 25 kb totals and freeze the exact field digests.
    # This avoids copying a second complete set of intermediate tracks.
    bin <- obs$p%/%25000L+1L
    combined <- rowsum(cbind(n=1,ctrl=obs$ctrl,mut=obs$mut),bin,reorder=FALSE)
    sums <- matrix(0,nrow(baseline),3L)
    sums[as.integer(rownames(combined)), ] <- combined
    expected <- as.matrix(baseline[paste("all",key,c("n","ctrl","mut"),sep="_")])
    stopifnot(all(abs(sums-expected)<=1e-10+1e-10*abs(expected)))
    support[[key]] <- data.frame(chrom=chr,context=key,n=nrow(obs),
          total_ctrl=sum(obs$ctrl),total_mut=sum(obs$mut),max_gap=max(abs(sums-expected)),bins=nrow(baseline))
    files[[key]] <- do.call(rbind,lapply(c("p","ctrl","mut"),function(field) {
       values <- if (field=="p") as.integer(obs$p) else as.numeric(obs[[field]])
       bytes <- writeBin(values,raw(),size=4L,endian="little")
       data.frame(chrom=chr,context=key,field,n=length(values),
                  sha256=digest::digest(bytes,algo="sha256",serialize=FALSE))
    }))
    # The pilot comparison needs only CAC and CC. Retain these
    # whole sequences and an example of each class at the first peak.
    if (key %in% c("CAC","CC")) save_deep_sites(handle,key,obs)
    first <- panel$center[1]
    selected <- which(obs$p>=first-500L & obs$p<first+500L)
    if (length(selected)) example[[key]] <- data.frame(chrom=chr,row=panel$row[1],context=key,obs[selected, ])
    cat(chr,key,nrow(obs),"common observations\n")
    rm(obs,combined,sums)
    invisible(gc())
  }
  saveRDS(result,file.path(out,paste0(chr,".rds")))
  list(support=data.table::rbindlist(support),files=data.table::rbindlist(files),
       example=data.table::rbindlist(example))
}

# 3. A partial recalculation can target one chromosome and a new
# destination. A full pass also records the source file identities.
stopifnot(all(targets %in% autosomes),!anyDuplicated(targets))
parts <- parallel::mclapply(targets,profile_chr,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(targets[bad[1]]," ",parts[[bad[1]]])
collect <- function(field) data.table::rbindlist(lapply(parts,"[[",field))
support <- collect("support")
print(support[,.(n=sum(n),max_gap=max(max_gap)),by=context])
write_precise(support,file.path(summaries,"CH_support.tsv"))
write_precise(collect("files"),file.path(summaries,"CH_files.tsv"))
write_precise(collect("example"),file.path(summaries,"CH_examples.tsv"))
if (identical(targets,autosomes)) {
  paths <- c(fasta,files)
  inputs <- data.frame(file=basename(paths),bytes=file.size(paths),sha256=vapply(paths,file_sha,""))
  write_precise(inputs,file.path(summaries,"CH_inputs.tsv"))
}
cat("Measured non-CG bands in",out,"and saved identifiers in",summaries,"\n")
