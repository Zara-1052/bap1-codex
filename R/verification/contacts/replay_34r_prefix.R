# Rscript verification/contacts/replay_34r_prefix.R
# Execute the failed, inspected selector in memory. Restrict the copy
# to the function prefix, which has no outputs or file operations.
source("verification/contacts/axis_comparison.R")
source("34_regional/rna_inputs.R")
d <- rna_inputs()
path <- "../investigations/contacts/code/history/rna_adjust-prefix.py"
cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
lines <- readLines(path)
start <- grep("^def sets[(]",lines)
end <- grep("^    assert not d\\[rna\\]",lines)
selected <- lines[start:end]
stopifnot(length(start) == 1L,length(end) == 1L,!any(grepl("read_|write|print|tsv[(]|open[(]",selected)))
reticulate::py_run_string(paste(selected,collapse = "\n"))
py <- reticulate::import_main(convert = FALSE)
result <- tryCatch({
    py$sets(reticulate::r_to_py(as.data.frame(d)))
    "success"
},error = function(e) {
    cat(conditionMessage(e),"\n")
    if (!grepl("AssertionError",conditionMessage(e))) stop(e)
    "AssertionError"
})
stopifnot(result == "AssertionError")
cat("The broad prefix reproduced the failure. 34r1 verifies the replacement terms separately.\n")
