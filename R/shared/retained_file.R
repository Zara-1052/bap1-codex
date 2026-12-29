# If a large file in the original research archive is represented
# by a Git LFS pointer, open and verify its existing local object.
# Do not check out, restore, or fetch any file.
local_object <- function(path,reference="..") {
  if (!file.exists(path)) stop("Missing file ",path)
  if (file.size(path)>256L) return(path)
  lines <- readLines(path,warn=FALSE)
  if (!length(lines) || lines[1]!="version https://git-lfs.github.com/spec/v1") return(path)
  id <- sub("^oid sha256:","",lines[2])
  size <- as.numeric(sub("^size ","",lines[3]))
  stopifnot(grepl("^[a-f0-9]{64}$",id),is.finite(size))
  actual <- file.path(reference,".git/lfs/objects",substr(id,1,2),substr(id,3,4),id)
  if (!file.exists(actual) || file.size(actual)!=size ||
        digest::digest(file=actual,algo="sha256",serialize=FALSE)!=id)
       stop("No verified object for ",path)
  actual
}
