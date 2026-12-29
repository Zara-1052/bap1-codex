# Recheck the historical lab snapshots and distinguish later changes
# to their live counterparts. No source file is updated by this check.
source("verification/contacts/synthesis_contact_checks.R")
libraries <- rbindlist(lapply(c("lab_sources.tsv","loop_sources.tsv"),function(name) {
    rows <- fread(file.path(review,"checks",name),na.strings = c("NA",""))
    rows[, catalog := name]
    rows
}),fill = TRUE)
digest_file <- function(path) {
    if (!file.exists(path)) return(NA_character_)
    digest::digest(file = path,algo = "sha256")
}
copy_digest <- function(path,name) {
    if (is.na(name)) return(NA_character_)
    file <- file.path(review,"data/lab",name)
    if (!endsWith(file,".gz") || endsWith(path,".gz")) return(digest_file(file))
    con <- gzfile(file,"rb")
    on.exit(close(con))
    bytes <- readBin(con,"raw",n = 40000000L)
    stopifnot(length(bytes)<40000000L)
    digest::digest(bytes,algo = "sha256",serialize = FALSE)
}
libraries[, archived_hash := mapply(copy_digest, path, copy)]
libraries[, current_hash := vapply(path,digest_file,"")]
libraries[, `:=`(live = current_hash == sha256, archived = archived_hash == sha256)]
print(libraries[, .N, by = .(catalog,live,archived)])
print(libraries[live == FALSE | is.na(live), .(copy,path)])
write_precise(libraries,"verification/contacts/39_revision_sources.tsv")
stopifnot(all(libraries[!is.na(copy),archived]))
# Recheck original file identities and local links from the saved release.
lines <- readLines(file.path(review,"SHA256SUMS"))
hash <- sub(" .*","",lines)
path <- sub("^[a-f0-9]+ +","",lines)
current <- vapply(file.path(review,path),digest_file,"")
record <- data.table(path, hash, current, matched = current == hash)
write_precise(record,"verification/contacts/39_review_files.tsv")
stopifnot(all(record$matched))
for (p in list.files(review, pattern = "[.]md$", full.names = TRUE)) {
    lines <- readLines(p,warn = FALSE)
    links <- unlist(regmatches(lines,gregexpr("(?<=\\]\\()[^)]+",lines,perl = TRUE)))
    local <- sub("#.*","",links)
    local <- local[nzchar(local) & !startsWith(local,"http")]
    stopifnot(all(file.exists(file.path(dirname(p),local))))
    cat(basename(p), length(local), "local links\n")
}
grid <- readRDS(file.path(output,"grid.rds"))
stopifnot(all(colSums(grid[, .(valid,hub,ordinary,hub_joint,hub_ring,hub_nohox)]) ==
             c(86094L,430L,8179L,224L,269L,403L)))
fit <- rbindlist(lapply(list.files(file.path(output,"panel_blocks"),"_fits.tsv$",full.names=TRUE),fread))
stopifnot(nrow(fit)==1368L,max(fit$worst)<2e-6,max(fit$total_error)<1e-7)
print(fit[,.(max_updates=max(iters), endpoint=max(worst), relative_L1=max(total_error))])
tests <- fread(file.path(output,"short_loops.tsv"))
check <- tests[comparison=="adult" & scheme=="balanced" & panel=="both_PC"]
support <- fread(file.path(output,"loop_membership.tsv"))[feature=="hub" & stage=="adult" & subset=="gain"]
stopifnot(nrow(check) == 6L, support$all == 247L, support$valid==231L, support$both==7L)
stopifnot(all(file.size(file.path(review,"figures", paste0("preference.",c("png","svg","pdf"))))>30000L))
cat("Saved",nrow(libraries),"source comparisons and",nrow(record),"review hashes\n")
