# 39_trans/section_39s3_library_counts.R
# Are pooled RING1B contact changes shared by the individual libraries?
# Unit  a library's autosomal cis and trans counts and its adult RING1B pixels
# Inputs  33g1 independently checked 100 kb files, 39r1 loci, 39s1 pooled counts
# Outputs  39_trans/tables/library_counts/{id}.rds with all coverage and scores
# Working directory  research/R. Rscript 39_trans/section_39s3_library_counts.R

source("39_trans/maps.R")
source("39_trans/trans_pixels.R")
files <- fread("33_compartments/tables/trans_sources.tsv")[grepl("_M[123]$",id)]
files[, `:=`(stage=sub("_.*","",id),sample=sub("^[^_]+_","",id))]
sites <- fread(file.path(out,"anchor_states.tsv.gz"))
selected <- fread(file.path(out,"pooled_pixels.tsv.gz"))[valid==TRUE]
folder <- file.path(out,"library_counts")
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39s3.1  Reconcile each library's raw contacts before normalizing --------
# The QC fractions use all autosomal pixels. The denominator for O/E
# uses autosomal pairs of finite weights, including absent sparse cells.
read_library <- function(name) {
    source <- files[id==name]
    h <- open_cooler(source$file)
    on.exit(h$close())
    index <- cooler_index(h,100000L)
    b <- map_bins(h)
    good <- b$autosome & is.finite(b$weight)
    n <- tabulate(b$chromosome[good],19L)
    possible <- (sum(n)^2-sum(n^2))/2
    blocks <- map_chunks(h)
    pieces <- vector("list",nrow(blocks))
    for (j in seq_len(nrow(blocks))) {
        p <- pixel_chunk(h,blocks[j])
        valid <- b$autosome[p$i] & b$autosome[p$j]
        trans <- valid & b$chromosome[p$i]!=b$chromosome[p$j]
        same <- which(valid & !trans)
        gap <- p$j[same]-p$i[same]
        contacts <- p$count[same]
        balanced <- p$count[trans]*b$weight[p$i[trans]]*b$weight[p$j[trans]]
        pieces[[j]] <- data.table(total=sum(p$count),cis=sum(contacts),trans=sum(p$count[trans]),
             far=sum(contacts[gap>=10L]),distant=sum(contacts[gap>=100L]),central=sum(contacts[gap==0L]),
             trans_balanced=sum(balanced,na.rm=TRUE))
    }
    counts <- rbindlist(pieces)[,lapply(.SD,sum)]
    stopifnot(counts$total==index$total)
    counts[, `:=`(possible=possible,expected=trans_balanced/possible)]
    estimate <- NULL

    # 39s3.2  Map the adult selections by chromosome and start ------------
    # The original merged map omits chrM and orders the remaining
    # chromosomes differently. Its row indices cannot index a replicate.
    if (source$stage=="adult") {
        map <- b[sites,on=.(chrom,start),which=TRUE]-1L
        a <- map[selected$i+1L]
        z <- map[selected$j+1L]
        stopifnot(!anyNA(a),!anyNA(z))
        n <- pixel_counts(h,pmin(a,z),pmax(a,z),index)
        ratio <- n*b$weight[a+1L]*b$weight[z+1L]/counts$expected
        estimate <- cbind(selected[,.(i,j,pooled)],bin1=a,bin2=z,count=n,oe=ratio)
    }
    result <- list(id=name,stage=source$stage,library=source$sample,depth=counts,
                   fragment_totals=rbindlist(pieces),pixels=estimate)
    saveRDS(result,file.path(folder,paste0(name,".rds")))
    cat("Saved",name,counts$trans,"autosomal trans contacts and",nrow(estimate),"RING1B pixels\n")
    TRUE
}
ids <- chosen_maps(files$id)
done <- parallel::mclapply(ids,read_library,mc.cores=workers,mc.preschedule=FALSE)
for (j in seq_along(done)) if (!isTRUE(done[[j]])) stop("Failed library ",ids[j]," ",done[[j]])
