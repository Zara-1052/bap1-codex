# Verify the retained fly mirror and portable mapper with the original
# endpoint receipts. Shared library load addresses vary by invocation.
library(data.table)
setDTthreads(1L)
src <- "27_esc/tables/sources"
logs <- "../investigations/polycomb/logs"
archive <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "retained/polycomb/conway")
read_result <- function(name) fread(file.path(src, paste0(name, ".tsv")), na.strings = "NA")
probe <- readLines(file.path(logs, "fly_probe.log"))
fetched <- readLines(file.path(logs, "conway_sources.log"))
setup <- readLines(file.path(logs, "bowtie_setup.log"))
choices <- read_result("fly_mirrors")
files <- read_result("fly_file_selection")
calls <- grep("^https://", probe, value = TRUE)
stopifnot(identical(choices$url, calls), identical(choices$status, c(rep("absent or unsupported", 4), "available")),
          identical(choices$matched, c(0L,0L,0L,0L,3L)), all(grepl("SSL certificate", choices$curl_error[1:2])),
          grepl("403 Forbidden", choices$curl_error[4]), file.exists(file.path(archive, files[genome == TRUE, file])))
sent <- grep("^[0-9a-f]{32} +[.]/", probe, value = TRUE)
expected <- files[, paste0(md5, "  ./", file)]
stopifnot(identical(sent, expected), identical(files$genome, c(FALSE,TRUE,FALSE)))
target <- files[genome == TRUE, file]
digest <- digest::digest(file = file.path(archive, target), algo = "sha256")
stopifnot(paste(digest, target, sep = "  ") %in% fetched, paste0("./", target, ": OK") %in% fetched)
cat(length(calls), "historical attempts. Exact RefSeq input", target, digest, "\n")

package <- read_result("portable_package")
members <- read_result("portable_members")
inventory <- read_result("portable_inventory")
runtime <- read_result("portable_runtime")
stopifnot(package[, paste("Package", url, bytes, sha256)] %in% setup,
          package[, paste(url, "200")] %in% setup,
          all(members[, paste(name, sha256)] %in% setup), all(members$same),
          setequal(members$member, inventory[selected == TRUE, member]))
programs <- inventory[startsWith(member, "bin/"), member]
reported <- paste0("Available executables ['", paste(programs, collapse = "', '"), "']")
stopifnot(reported %in% setup)
versions <- grep("^/.*bowtie-.*-s version [0-9]", setup, value = TRUE)
expected <- unique(runtime[, paste(file.path(archive, "tools", program), "version", version)])
stopifnot(identical(versions, expected))
libs <- trimws(grep("[(]0x[[:xdigit:]]+[)]$", setup, value = TRUE))
ids <- sub(" *[(]0x.*", "", libs)
stopifnot(identical(ids, runtime$dependency))
cat(nrow(members), "selected package members, all", length(programs), "bin/ entries in order,",
    length(versions), "versions and", length(libs), "library lines verified\n")
