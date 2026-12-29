# Exact comparison to all eight independently produced first-pass tables.
# The archive stored integer distance and three significant digits for
# probability. Full numerical agreement is checked at the pixel stage.
source("verification/contacts/trans_checks.R")
d <- fread(file.path(out,"cis_groups.tsv"))
m <- fread(file.path(out,"possible_pairs.tsv"))
tests <- list()
for (name in samples$id) {
    for (policy in c("raw","matched")) {
        files <- run_files(name,policy)
        tag <- paste(name,policy)
        ref <- fread(files$pass1)
        fit <- d[id==name & version==policy,
                 .(avgGenomicDist = printed_center,contactProbability = printed_probability,
                   standardError = 0,noOfLocusPairs = possible,totalOfContactCounts = reads)]
        tests[[tag]] <- check_columns(fit,ref,tag)
        counts <- read_record(files$log)
        means <- m[id == name & version == policy, .(possible = reported,unordered,
                                     inter_pairs = inter,interChrProb = 1 / inter)]
        tests[[paste(tag,"log")]] <- check_columns(means,counts,paste(tag,"log"),fields = names(means))
    }
}
write_comparisons(tests,"39p4.tsv")
