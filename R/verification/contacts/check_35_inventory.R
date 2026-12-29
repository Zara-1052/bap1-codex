# Rscript verification/contacts/check_35_inventory.R
# Reconstruct both older catalogs before evaluating paths against the
# later tree. Distinguish file relocation, changed versions and missing
# files from computational differences. This script never calls run.sh.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
archive <- "../investigations/contacts"
record <- "verification/contacts/rebuilt"
inputs <- sort(c(list.files(axis_prior,pattern = "_files[.]tsv$"),"rna_bin_sources.tsv"),method = "radix")
rows <- rbindlist(lapply(inputs,function(file) {
    x <- fread(file.path(axis_prior,file),integer64 = "double")
    data.table(x[, .(path,bytes,sha256)],manifest = file)
}))
stopifnot(max(rows[,uniqueN(sha256),by = path]$V1) == 1L)
index <- rows[, .(bytes = bytes[1],sha256 = sha256[1],manifest = paste(manifest,collapse = ",")),by = path]
retained <- fread(file.path(axis_prior,"input_index.tsv"),integer64 = "double")
checks <- list(catalog = check_columns(index,retained,"input catalog","path"))

# The paper paths have changed since the investigation. Reuse the
# reviewed mapping in 33, preserving both historical and current hashes.
versions <- fread("verification/contacts/33_file_versions.tsv")
current <- versions$actual_path[match(index$path,versions$original_path)]
current[is.na(current)] <- index$path[is.na(current)]
index[, current_path := current]
index[, exists := file.exists(current_path)]
index[, observed_bytes := file.size(current_path)]
index[, relocated := current_path != path]
index[, rehash := bytes < 10000000 & exists]
index[, actual_sha256 := NA_character_]
index[rehash == TRUE,actual_sha256 := vapply(current_path,digest::digest,"",file = TRUE,algo = "sha256")]
index[, comparison := fcase(!exists,"no live copy",observed_bytes != bytes,"length changed",
         rehash & actual_sha256 != sha256,"hash changed",rehash,"same SHA256",default = "same size only")]
write_precise(index,file.path(record,"35_inputs.tsv"))
print(index[, .N,by = .(comparison,relocated)])
# Do not silently accept new changes outside the previously checked set.
changed <- index[!comparison %in% c("same SHA256","same size only")]
reviewed <- versions[match(changed$path,original_path)]
if (anyNA(reviewed$original_path)) {
    print(changed[is.na(reviewed$original_path)]);stop("Input change outside the prior review")
}
stopifnot(all(changed$actual_sha256 == reviewed$current_sha256 | !changed$rehash,na.rm = TRUE))

# Assign regeneration from the file type and chapter. Keep the original
# and R stages together. The contact-data directory contains the curve
# and screening profiles while 32j regenerates the final model features.
# Check exactly the 589 archived paths. This avoids scanning any retired
# input directories. NPZ compression of the rebuilt 5 kb maps changes
# disk size, so check the NPY member lengths, hashes and notation.
archive_list <- fread(file.path(axis_prior,"retained.tsv"),integer64="double")
relative <- sort(archive_list$relative_path,method="radix")
short <- grepl("^maps/.+_chr[0-9]+[.]npy$",relative)
coarse <- startsWith(relative,"band25/") | startsWith(relative,"mirror_")
promoters <- grepl("^promoter_contacts/(P13|adult)_(ice|raw|vc)_[13][.]npy$",relative)
stopifnot(sum(short)==228L,sum(coarse)==81L,sum(promoters)==12L)
paths <- file.path(axis_retained,relative)
paths[coarse] <- file.path(restored,relative[coarse])
paths[short] <- file.path(reference_directory(32),sub("[.]npy$",".npz",relative[short]))
sizes <- rep(NA_real_,length(paths))
sizes[!promoters] <- file.size(paths[!promoters])
profiles <- fread(file.path(record,"32i_reference_files.tsv"))
sizes[promoters] <- profiles$bytes[match(basename(relative[promoters]),profiles$file)]
stored <- fread("verification/contacts/32b_reference_files.tsv")
i <- match(basename(relative[short]),stored$file)
stopifnot(!anyNA(i),all(sizes[short]==stored$stored_bytes[i]))
npz <- reticulate::import("zipfile",convert=FALSE)
for (j in which(short)) {
    stream <- npz$ZipFile(paths[j])
    payload <- stream$read("band.npy")
    bytes <- reticulate::py_to_r(reticulate::import_builtins(convert=FALSE)$len(payload))
    hash <- reticulate::py_to_r(reticulate::import("hashlib",convert=FALSE)$sha256(payload)$hexdigest())
    stream$close()
    k <- match(basename(relative[j]),stored$file)
    stopifnot(bytes==stored$bytes[k],hash==stored$sha256[k])
    sizes[j] <- bytes
}
products <- data.table(relative_path=relative,bytes=sizes)
locations <- data.table(relative_path=relative,source=fcase(short,"32b",promoters,"32i",coarse,"35",default="surviving"))
write_precise(locations,file.path(record,"35_origins.tsv"))
if(anyNA(products$bytes)) {print(products[is.na(bytes)]); stop("Missing product")}
stopifnot(all(products$bytes > 0))
named <- c(annotated_genes = "annotations", atac_mask = "atac_mask", axis25 = "axis_table", bins = "annotations",
     context25 = "k36_context",elements = "prepare",genes = "prepare",k36_balance = "k36_balance",
     multi25 = "multi25",multi25_effects = "multi25",pc1_bins = "development",pc_predictors = "pc_predict",
     pilot25 = "orthogonal",pilot_tests = "pilot_tests",rna25 = "rna_map",rna_adult = "prepare",
     rna_P13 = "prepare",rna_weights = "balance_rna",transcript_windows = "prepare",weights = "balance")
branch <- sub("/.*","",relative)
file <- basename(relative)
stage <- fcase(branch == "maps" & endsWith(file,"_ice.npy"),"ice",branch == "maps","raw_maps",
    branch == "promoter_contacts" & startsWith(file,"features_"),"features",branch == "promoter_contacts","contact_data",
    branch == "trans" & grepl("^(early|pure)",file),"trans_early",branch == "trans","trans_contacts",
    branch == "deep","deep_em",branch == "tree","tree_cv",branch == "band25","band25",
    startsWith(file,"loops_"),"loops.R",startsWith(file,"mirror_"),"mirror",
    startsWith(file,"peaks_"),"annotations",startsWith(file,"rna_bins."),"count_rna",default = NA_character_)
stage[is.na(stage)] <- named[tools::file_path_sans_ext(file[is.na(stage)])]
stopifnot(!anyNA(stage))
products[, regenerate_with := stage]
original <- fread(file.path(axis_prior,"retained.tsv"),integer64 = "double")
checks$products <- check_columns(products,original,"retained inputs","relative_path")
chapters <- c(ice = "32a",raw_maps = "32b",features = "32j",contact_data = "32h–i",
       trans_early = "33g1–3",trans_contacts = "33g1–3",deep_em = "34t1",tree_cv = "34r2a",
       band25 = "35a",loops.R = "30c–e",mirror = "35b",annotations = "32e,g",count_rna = "34a",
       atac_mask = "34p1",axis_table = "34f",k36_context = "34v1",prepare = "32f",k36_balance = "34x1",
       multi25 = "34d–e",development = "33a",pc_predict = "33i1",orthogonal = "34n1",pilot_tests = "34n2",
       rna_map = "34q",balance_rna = "34s4a",balance = "34o1")
products[, sections := chapters[regenerate_with]]
stopifnot(!anyNA(products$sections))
write_precise(products,file.path(record,"35_retained.tsv"))
cat(nrow(products),"products,",sum(products$bytes),"bytes\n")

# Read only the preview branch of a private shell copy. The stage
# execution line is replaced by an unconditional failure and there is
# no environment import or invocation of the historical launcher.
path <- file.path(archive,"reproduce.sh")
program <- readLines(path)
program[startsWith(program,"source ")] <- 'WORK="$TMPDIR" REPOS="/data2/codex/repos"'
program[startsWith(program,'    bash run.sh ')] <- "    exit 98"
preview <- file.path(tempdir(),"preview.sh")
writeLines(program,preview)
for (file in c(path,file.path(archive,"run.sh"),file.path(archive,"code/history/run-initial.sh"))) {
    stopifnot(system2("bash",c("-n",file)) == 0)
}
command <- system2("bash",c(shQuote(preview),"preview"),env = "SHOW_ONLY=1",stdout = TRUE)
tokens <- strsplit(sub("^USE_DIFFHIC=1 ","",command)," ",fixed = TRUE)
stages <- data.table(program = vapply(tokens,"[[","",3L),tag = vapply(tokens,"[[","",4L),
                    alternate_environment = startsWith(command,"USE_DIFFHIC=1 "))
paths <- ifelse(endsWith(stages$program,".R"),stages$program,paste0(stages$program,".py"))
stopifnot(nrow(stages) == 110L,!anyDuplicated(stages,by = c("program","tag")),
          all(file.exists(file.path(archive,"code",paths))))
fwrite(stages,file.path(record,"35_stages.tsv"),sep = "\t")
cat(nrow(stages),"source stage specifications\n")

# The remainder is integrity evidence, not a scientific fit.
ast <- reticulate::import("ast",convert = FALSE)
sources <- list.files(file.path(archive,"code"),pattern = "[.]py$",full.names = TRUE,recursive = TRUE)
for (file in sources) invisible(ast$parse(paste(readLines(file),collapse = "\n")))
images <- list.files(file.path(archive,"figures"),pattern = "[.]png$",full.names = TRUE)
pil <- reticulate::import("PIL.Image",convert = FALSE)
for (file in images) {
    pic <- pil$open(file)
    size <- unlist(reticulate::py_to_r(pic$size))
    stopifnot(min(size) > 500,file.exists(sub("png$","svg",file)),file.exists(sub("png$","pdf",file)))
    pic$verify()
    pic$close()
}
tables <- list.files(axis_prior,pattern = "[.]tsv([.]gz)?$",full.names = TRUE)
for (file in tables) {
    con <- if (endsWith(file,".gz")) gzfile(file,"rt") else file(file,"rt")
    lines <- readLines(con,n = 2L)
    close(con)
    stopifnot(length(lines) == 2L,all(nzchar(lines)))
}
notes <- list.files(archive,pattern = "[.]md$",full.names = TRUE)
for (file in notes) {
    text <- readLines(file)
    links <- unlist(regmatches(text,gregexpr("(?<=\\]\\()[^)]+",text,perl = TRUE)))
    local <- sub("#.*","",links[!grepl("://|^#",links)])
    missing <- local[!file.exists(file.path(archive,local))]
    if (length(missing)) {print(missing);stop(file)}
}
cat(length(sources),"source scripts,",length(images),"figure families,",length(tables),"table headers and",
    length(notes),"sets of internal links checked\n")
write_comparisons(checks,"rebuilt/35_inventory.tsv")
