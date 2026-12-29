# 64_atac/historical/section_64e6_input_count.R
# Why did the first ATAC consensus attempt stop before comparing intervals?
# Unit    A candidate file in the old directory, then an interval in the full peak report
# Inputs  EC2 laboratory directory, 64e library key and 64e3 interval memberships
# Outputs 64_atac/historical/{matching_names,containment_by_input}.tsv
# Historical check only. From research/R in mariner_env run
# Rscript 64_atac/historical/section_64e6_input_count.R

lab <- Sys.getenv("LAB_2","/data2/rs_256")
folder <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles")
out <- "64_atac/historical"
known <- read.delim("64_atac/tables/peak_files.tsv")
constraints <- c(control = 5L,mutant = 6L)
recovered <- "64_atac/tables/rebuilt_ctrl2.tsv.gz"

# 64e6.1  Include hidden names in the two original filename patterns
# The earlier log records three simultaneous requirements. Here test
# the counts with the recovered control 2 BED available. Inspect the
# four-byte AppleDouble signature independently from the filename.
names_in_folder <- list.files(folder,all.files = TRUE)
matches <- function(pattern) grep(pattern,names_in_folder,value = TRUE)
control <- matches("ATAC.*Ctr.*subtracted[.]bed$")
mutant <- matches("ATAC.*[mM]ut.*subtracted[.]bed$")
files <- data.frame(group = rep(names(constraints),c(length(control),length(mutant))),
                    name = c(control,mutant))
files$bytes <- file.size(file.path(folder,files$name))
header <- function(x) {
  bytes <- readBin(file.path(folder,x),"raw",4L)
  paste(format(bytes),collapse = "")
}
files$first_four_bytes <- vapply(files$name,header,character(1))
files$appledouble <- files$first_four_bytes == "00051607"
files$sidecar <- startsWith(files$name,"._")
files$library <- known$SampleID[match(sub("^[.]_","",files$name),known$peaks_file)]
print(files[c("group","library","bytes","first_four_bytes","sidecar")])
stopifnot(!anyNA(files$library),all(files$appledouble == files$sidecar))
counts <- function(groups) table(factor(groups,levels = names(constraints)))
initial <- counts(files$group)
usable <- counts(files$group[!files$sidecar])
initial_check <- file.exists(recovered) && all(initial == constraints)
repaired_check <- file.exists(recovered) && all(usable == constraints)
print(data.frame(group = names(constraints),expected = as.vector(constraints),
                 before = as.vector(initial),after = as.vector(usable)))
cat("Historical condition",initial_check,"after removing sidecars",repaired_check,"\n")
stopifnot(repaired_check,setequal(known$SampleID[known$subtracted_present],
                                 files$library[!files$sidecar]))
write.table(files,file.path(out,"matching_names.tsv"),sep = "\t",row.names = FALSE,quote = FALSE)

# 64e6.2  Adding one missing library changes support, not the number
# of tested regions. Compare 64e3's whole-interval coverage by at
# least two input files at every base. Exact boundaries are separate.
rows <- read.delim("64_atac/consensus/containment_rows.tsv.gz")
full <- subset(rows,type == "full")
full$rid <- seq_len(nrow(full))-1L
restored <- subset(full,!eleven & shared)
print(head(restored[c("rid","chr","start","end")]))
support <- data.frame(inputs = c(11L,12L),has_ctrl2 = c(FALSE,TRUE),
    contained = c(sum(full$eleven),sum(full$shared)),tested = nrow(full))
print(support)
stopifnot(!any(full$eleven & !full$shared),nrow(restored) == diff(support$contained))
readr::write_tsv(support,file.path(out,"containment_by_input.tsv"))
cat(nrow(restored),"additional full intervals covered after restoring control 2. Saved results in",out,"\n")
