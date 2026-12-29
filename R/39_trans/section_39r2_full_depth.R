# 39_trans/section_39r2_full_depth.R
# How do full-depth counts compare with chromosome-pair expectations?
# Unit  one trans pair measured at its central pixel and eight neighbors
# Inputs  39q4 selected positions, 39p2 merged maps and chromosome totals,
#         39r1 control peak and PC1 measurements
# Outputs  39_trans/tables/{observations.tsv.gz,neighbors.rds,example_pixels.tsv}
# Working directory  research/R. Rscript 39_trans/section_39r2_full_depth.R

source("39_trans/maps.R")
source("39_trans/trans_pixels.R")
states <- fread(file.path(out,"anchor_states.tsv.gz"))
calls <- fread(file.path(out,"network_calls.tsv.gz"))
totals <- fread(file.path(out,"chromosome_expected.tsv"))
maps <- readRDS(file.path(out,"source_bins.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39r2.1  Keep every selected pair in a common coordinate order -----------
# Both ages, both genotypes and all call versions use the same full-depth
# maps. For cross-age tests, each pair must be measured at both ages.
pairs <- unique(calls[,.(bin1,bin2)])
pairs <- cbind(pairs,canonical_positions(states,pairs$bin1,pairs$bin2))
setorder(pairs,c1,b1,c2,b2)
stopifnot(all(pairs$c1!=pairs$c2),!anyDuplicated(pairs,by=c("c1","b1","c2","b2")))
neighbors <- CJ(row=-1L:1L,column=-1L:1L)
points <- pairs[rep(seq_len(nrow(pairs)),each=9L)]
points[, `:=`(u=first+neighbors$row,v=second+neighbors$column)]
points[, valid := u>=0L & v>=0L & u<nrow(states) & v<nrow(states)]
points[valid==TRUE,valid := states$chrom[u+1L]==c1 & states$chrom[v+1L]==c2]
points[, `:=`(low=pmin(u,v),high=pmax(u,v))]
positions <- unique(points[valid==TRUE,.(low,high)])
points[, pixel := positions[points,on=.(low,high),which=TRUE]]
cat(nrow(pairs),"pairs and",nrow(positions),"distinct neighborhood pixels\n")
print(points[1:9,.(c1,b1,c2,b2,u,v,valid,pixel)])

# 39r2.2  A matched call uses full-depth contact measurements --------------
# Divide the balanced pixel by the mean for its two chromosomes, with
# every valid pair in that mean's denominator. A bin without an ICE
# weight is omitted. An incomplete 3 by 3 footprint at an edge is lost.
measure <- function(name) {
    b <- maps[[name]]
    file <- open_cooler(samples[id==name,path])
    on.exit(file$close())
    count <- pixel_counts(file,positions$low,positions$high,cooler_index(file,100000L))
    a <- positions$low+1L
    z <- positions$high+1L
    x <- pmin(b$chromosome[a],b$chromosome[z])
    y <- pmax(b$chromosome[a],b$chromosome[z])
    expected <- totals[id==name][data.table(x,y),on=.(a=x,c=y),expected]
    stopifnot(all(is.finite(expected)),all(expected>0))
    balanced <- count*b$weight[a]*b$weight[z]
    ratio <- balanced/expected
    rows <- matrix(ratio[points$pixel],ncol=9L,byrow=TRUE)
    cn <- matrix(count[points$pixel],ncol=9L,byrow=TRUE)
    interior <- rowSums(matrix(points$valid,ncol=9L,byrow=TRUE))==9L
    average <- mean_neighborhood(rows)
    average[!interior] <- NA_real_
    key <- points$pixel[seq(5L,nrow(points),by=9L)]
    score <- data.table(count=cn[,5L],oe=rows[,5L],mean_oe=average,observed=rowSums(is.finite(rows)),
                  full_window=interior,balanced=balanced[key],expected=expected[key])
    # Verify the integration point shared with the direct 39p3 path.
    prior <- readRDS(file.path(out,"prepared",paste0(name,".rds")))$pixels
    current <- cbind(pairs[,.(bin1,bin2)],score)
    test <- current[prior,on=.(bin1,bin2),nomatch=NULL,.(count,i.count)]
    stopifnot(nrow(test)>0L,all(test$count==test$i.count))
    cat(name,nrow(test),"independently recounted central pixels and",sum(is.finite(average)),"full scores\n")
    list(central=score,values=data.table(count,expected,balanced,ratio))
}
measured <- setNames(parallel::mclapply(samples$id,measure,mc.cores=workers),samples$id)
bad <- which(!vapply(measured,is.list,TRUE))
if (length(bad)) stop("Could not measure ",names(measured)[bad[1L]]," ",measured[[bad[1L]]])

# 39r2.3  Take the mean of available endpoints within a map ----------------
# A single available endpoint can therefore supply PC1 even when the
# other has no HOMER observation in that age.
signals <- list()
for (name in names(measured)) {
    pc1 <- states[[paste0(name,"_pc1")]]
    values <- cbind(pc1[pairs$first+1L],pc1[pairs$second+1L])
    signals[[name]] <- cbind(pairs,measured[[name]]$central,
                      pc1=rowMeans(values,na.rm=TRUE),n_pc1=rowSums(is.finite(values)))
}
table <- rbindlist(signals,idcol="id")
measurements <- lapply(measured,"[[","values")
example <- cbind(points[1:9],measurements$adult_ctrl[points$pixel[1:9]])
print(example[,.(c1,b1,c2,b2,count,balanced,expected,ratio)])
write_precise(example,file.path(out,"example_pixels.tsv"))
write_precise(table,file.path(out,"observations.tsv.gz"))
saveRDS(list(positions=positions,measured=measurements,pairs=pairs,
             lookup=matrix(points$pixel,ncol=9L,byrow=TRUE)),file.path(out,"neighbors.rds"))
cat("Saved all observed counts and normalized contacts in",out,"\n")
