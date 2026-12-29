# A separate numerical solver checks the known-rate and Poisson examples.
# Use the original absolute convergence requirement 1e-6 on each maximal
# count discrepancy. Require exact iteration counts and genomic pair IDs.
source("verification/contacts/architecture.R")
source("shared/formats.R")
out <- fread(file.path(tables36, "ipf_test.tsv"))
reference <- fread(file.path(original36, "ipf_test.tsv"))
stopifnot(all(out$max_count_error < 1e-6), all(reference$max_count_error < 1e-6))
checks <- list(unit = check_columns(out,reference,"Newton versus least squares", tolerance = 1e-12,
                    exact = c("bins","pairs","steps")))
first <- fread(file.path(tables36,"ipf_first.tsv"))
expected <- fread(file.path(original36,"edge_qc.tsv"))[sample == "P13_ctrl_M1" & version == "raw"]
checks$first <- check_columns(first, expected, "first library", fields = names(first),
                       relative = 5.1e-11, tolerance = 1e-12, exact = c("n","total","iter"))
regions <- fread(file.path(original36,"reference.tsv.gz"))[valid == TRUE]
for (channel in c("near","ultra","trans")) {
    edge <- readRDS(file.path(tables36,paste0("edges_",channel,".rds")))
    x <- which(upper.tri(matrix(FALSE,nrow(regions),nrow(regions))), arr.ind = TRUE)
    x <- x[order(x[,1],x[,2]), ]
    distance <- (regions$center[x[,2]] - regions$center[x[,1]]) / 1e6
    chrom <- as.integer(sub("chr","", regions$chrom))
    same <- chrom[x[,1]] == chrom[x[,2]]
    use <- switch(channel, near = same & distance >= 2 & distance < 10,
                  ultra = same & distance >= 10, trans = !same)
    group <- (chrom[x[,1]]-1)*200 + if (channel == "trans") chrom[x[,2]] - 1 else distance
    count <- table(group[use])
    sufficient <- use & group %in% as.integer(names(count)[count >= 12L])
    i <- x[sufficient,1]
    j <- x[sufficient,2]
    a <- regions$idx[i]
    b <- regions$idx[j]
    native <- list(i = i,j = j,group = as.integer(factor(group[sufficient])),
                   packed = b * (b + 1) / 2 + a + 1L)
    checks[[channel]] <- check_columns(edge[names(native)], native, channel)
}
write_comparisons(checks, "36m1.tsv")
