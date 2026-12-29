# 31_panels/section_31b3_trans_affinity.R
# Does a PC1 shift in cis accompany contact with more active partner chromosomes?
# Unit  one visible 25 kb bin and its trans contacts with eligible partners
# Inputs  31b2 bin tests, 39t1 weights, 39t2 trans expectations and four merged 25 kb Coolers
# Outputs  31_panels/tables/homer/{id}_affinity.rds and {id}_contact_support.tsv
# Working directory  research/R. Rscript 31_panels/section_31b3_trans_affinity.R
# For independent EC2 maps set BAP1_WORKERS and optionally HIC_TRANS_MAPS.

source("39_trans/maps.R")
out <- "31_panels/tables/homer"
saddle <- "39_trans/tables/saddle"
weights <- readRDS(file.path(saddle,"bins.rds"))$maps
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
versions <- c("recorded","bed_width")
samples[,path := sub("_100kb.cool$","_25kb.cool",path)]

# 31b3.1  The partner PC1 stays at the control value in both contact maps
# Store a second adult reference using the BED-width sensitivity from 31a2.
# Missing PC1 at the focal position does not enter any reported mean.
partner_pc1 <- function(stage) {
    tests <- readRDS(file.path(out,paste0(stage,"_bin_tests.rds")))
    partner <- tests$pc1_ctrl
    partner[!tests$valid] <- NA_real_
    if (stage=="P13") return(data.table(recorded=partner))
    alternative <- readRDS(file.path(out,"bed_adult_PC1.rds"))
    alt <- alternative[tests,on=.(chrom,start),(ctrl_M1+ctrl_M2+ctrl_M3)/3]
    alt[!tests$valid] <- NA_real_
    stopifnot(identical(is.na(alt),is.na(partner)))
    data.table(recorded=partner,bed_width=alt)
}
reference <- list(P13=partner_pc1("P13"),adult=partner_pc1("adult"))
print(reference$adult[which.max(abs(recorded-bed_width))])

# 31b3.2  Accumulate both ends of the upper triangle
# For each trans pixel divide the balanced contact count by its own
# chromosome-pair mean. Sum w × control PC1 and w separately at each end.
# Expected counts include visible zero pixels. A zero contributes no
# weight here. Both endpoints must have a control PC1 to enter a result.
affinity <- function(name) {
    record <- samples[id==name]
    pc <- as.matrix(reference[[record$age]])
    bins <- weights[[name]]
    expectation <- readRDS(file.path(saddle,paste0(name,"_expected.rds")))$trans
    use <- bins$valid & is.finite(pc[,1L])
    map <- open_cooler(record$path)
    on.exit(map$close())
    stopifnot(identical(cooler_values(map[["bins/weight"]]),bins$weight),
              nrow(pc)==nrow(bins),all(bins$bin_id==seq_len(nrow(bins))-1L))
    blocks <- map_chunks(map)
    totals <- matrix(0,nrow(bins),1L+ncol(pc))
    support <- vector("list",nrow(blocks))
    for (k in seq_len(nrow(blocks))) {
        pixels <- pixel_chunk(map,blocks[k])
        a <- pixels$i
        b <- pixels$j
        eligible <- use[a] & use[b] & bins$chromosome[a]!=bins$chromosome[b]
        left <- a[eligible]
        right <- b[eligible]
        pair_mean <- expectation[cbind(bins$chromosome[left],bins$chromosome[right])]
        stopifnot(all(is.finite(pair_mean)),all(pair_mean>0))
        contact <- pixels$count[eligible]*bins$weight[left]*bins$weight[right]/pair_mean
        for (side in c("left","right")) {
            focal <- if (side=="left") left else right
            partner <- if (side=="left") right else left
            amounts <- cbind(contact,contact*pc[partner,,drop=FALSE])
            sums <- rowsum(amounts,focal,reorder=FALSE)
            rows <- as.integer(rownames(sums))
            totals[rows,] <- totals[rows,,drop=FALSE]+sums
        }
        support[[k]] <- data.table(first_pixel=blocks$start[k],after_pixel=blocks$end[k],
                       usable=length(left),raw=sum(pixels$count[eligible]),observed_expected=sum(contact))
        if (k%%40L==0L) cat(name,k,"of",nrow(blocks),"contact blocks\n")
    }
    support <- rbindlist(support)
    stopifnot(abs(sum(totals[,1])/(2*sum(support$observed_expected))-1)<1e-11)
    z <- bins[,.(bin_id,chrom,start,end)]
    z[,weight := totals[,1L]]
    for (i in seq_len(ncol(pc))) {
        column <- colnames(pc)[i]
        z[,(paste0(column,"_numerator")) := totals[,i+1L]]
        z[,(column) := fifelse(weight>0,totals[,i+1L]/weight,NA_real_)]
    }
    print(z[weight>0][1])
    write_precise(support,file.path(out,paste0(name,"_contact_support.tsv")))
    saveRDS(z,file.path(out,paste0(name,"_affinity.rds")))
    cat("Saved",name,"partner PC1 means at",sum(z$weight>0),"bins\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,affinity,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed map ",ids[i]," ",done[[i]])
