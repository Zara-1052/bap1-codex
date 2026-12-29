# 66_noncg/section_66m3_element_contrasts.R
# Are the pilot CH changes specific to the center of an element?
# Unit  a mouse comparison within one assay, response direction and subset
# Inputs  66m1 intervals, 66m2 individual and paired position sums
# Outputs  tables/spatial_CH_{libraries,contrasts}.tsv, plus both corrected
#          versions under 66_noncg/spatial/{packed,exact}/
# Working directory  research/R. Rscript 66_noncg/section_66m3_element_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/spatial_assays.R")
setDTthreads(1L)
targets <- spatial_sites("historical")
subsets <- lapply(spatial_versions,spatial_groups)
names(subsets) <- spatial_versions
selection <- lapply(subsets,group_membership,n = nrow(targets))
names_code <- c(paste0("s",0:3),paste0("p",pair_names[c(between_groups,1L,6L)]))
labels <- setNames(c(pilot_mice,paste(pilot_mice[comparison[,2]],"minus",pilot_mice[comparison[,1]])),
                   c(paste0("s",0:3),paste0("p",pair_names[1:6])))

# 66m3.1  Rejoin the chromosome-specific site counts by zero-based ID
# Preserve every position, even if the only measured library is a
# control. No per-position observation is silently replaced with zero.
measurements <- lapply(paste0("chr",1:19),function(ch) readRDS(file.path(spatial_root,paste0(ch,".rds"))))
ids <- unlist(lapply(measurements,"[[","id"),use.names = FALSE)
index <- order(ids)
stopifnot(all(ids[index] == targets$id),!anyDuplicated(ids))
combine_context <- function(field,columns) {
    values <- lapply(measurements,function(d) {
        z <- d[[field]]
        a <- z[,,columns[1]]
        for (j in columns[-1L]) a <- a + z[,,j]
        a
    })
    do.call(rbind,values)[index,,drop = FALSE]
}

# 66m3.2  Divide site sums by site counts within a zone after pooling
# across loci. Retain the number of loci with observations in the core
# and flank independently of eligibility based on common CG coverage.
summaries <- function(n,m,members) {
    aggregate <- function(x) as.matrix(members %*% x)
    sites <- aggregate(n)
    loci <- aggregate(n > 0)
    modified <- aggregate(m)
    rate <- protected_percent(sites,modified)
    paired <- aggregate(as.numeric(n[,"core"] > 0 & n[,"flank"] > 0))
    colnames(sites) <- paste0(spatial_zones,"_n")
    colnames(loci) <- paste0(spatial_zones,"_loci")
    data.table(observed_both = as.vector(paired),as.data.table(sites),as.data.table(loci),as.data.table(rate))
}
rows <- list()
for (method in pilot_methods) for (code in names_code) {
    id <- paste(method,code,sep = "_")
    for (context in names(pilot_subsets)) {
        columns <- pilot_subsets[[context]]
        n <- combine_context(paste0(id,"_n"),columns)
        m <- combine_context(paste0(id,"_m"),columns)
        stopifnot(all(n >= 0),all(abs(m) <= n+1e-6))
        for (version in spatial_versions) {
            info <- rbindlist(lapply(subsets[[version]],"[[","info"))
            label <- data.table(version,method,context,code,contrast = unname(labels[code]))
            rows[[paste(id,context,version)]] <- cbind(label,info,summaries(n,m,selection[[version]]))
        }
    }
    cat(id,"complete\n")
}
data <- rbindlist(rows)

# 66m3.3  Average the four cross-genotype pair contrasts with equal weight
# For the available-site estimate average mice within genotype first.
# A missing paired arm propagates to the matched result.
keys <- c("version","assay","group","subset","method","context","n")
tests <- data[,{
    x <- as.matrix(.SD[,..spatial_zones])
    rownames(x) <- code
    available <- colMeans(x[c("s2","s3"),],na.rm = TRUE) - colMeans(x[c("s0","s1"),],na.rm = TRUE)
    paired <- colMeans(x[c("p02","p03","p12","p13"),])
    z <- as.data.table(rbind(available,paired))
    z[, `:=`(design = c("available","identical"),flank_minus_core = flank-core)]
},by = keys,.SDcols = c("code",spatial_zones)]
print(tests[assay == "atac" & group == "loss" & subset == "all" & context == "CAC" &
            version == "historical",.(method,design,n,core,flank,flank_minus_core)])
for (name in spatial_versions) {
    folder <- spatial_output(name)
    write_precise(data[version == name,!"version"],file.path(folder,"spatial_CH_libraries.tsv"))
    write_precise(tests[version == name,!"version"],file.path(folder,"spatial_CH_contrasts.tsv"))
}
cat("Saved",nrow(data),"single-mouse and pair measurements and",nrow(tests),"estimates across the three releases\n")
