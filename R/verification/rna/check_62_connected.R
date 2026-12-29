# After connected 62a–r from chapters 56, 68 and both chapter 55 orders.
# From research/R   Rscript verification/rna/check_62_connected.R
source("verification/rna/mixture_tables.R")
first <- "62_mixture_critique/tables"
second <- "verification/rna/iterations/62_68"
fields <- c("dyad_inputs.tsv","nuclei.tsv","mapped_files.tsv")
files <- setdiff(list.files(first,recursive=TRUE),fields)
stopifnot(setequal(c(fields,files),list.files(second,recursive=TRUE,pattern="[.]tsv$|[.]tsv[.]gz$|[.]rds$")))
compare_files <- function(a,b,files,version) {
  before <- file.path(a,files)
  after <- file.path(b,files)
  stopifnot(all(file.exists(before)),all(file.exists(after)))
  data.frame(version=version,file=files,bytes=file.size(before),
    baseline=vapply(before,sha,"",USE.NAMES=FALSE),linked=vapply(after,sha,"",USE.NAMES=FALSE))
}
checks <- list(compare_files(first,second,files,"56 and 68"),
               compare_files("verification/rna/62q_order","verification/rna/iterations/62_68_order",
                              list.files("verification/rna/62q_order"),"alternate 55"),
               compare_files("62_mixture_critique/figures",file.path(second,"figures"),"profiles.png","figure"))
# The PDF includes creation dates. Compare the rendered page at 144 dpi.
render <- function(directory,tag,file="profiles.pdf") {
  stem <- file.path(tempdir(),tag)
  stopifnot(system2("pdftoppm",c("-r","144","-singlefile","-png",file.path(directory,file),stem))==0)
  paste0(stem,".png")
}
before <- render("62_mixture_critique/figures","reference")
after <- render(file.path(second,"figures"),"linked")
checks[[4L]] <- data.frame(version="render",file="profiles.pdf",bytes=file.size(before),
                           baseline=sha(before),linked=sha(after))
before <- render("62_mixture_critique/figures","integrated_original","pool_omissions.pdf")
after <- render(file.path(second,"figures"),"integrated_connected","pool_omissions.pdf")
checks[[5L]] <- data.frame(version="render",file="pool_omissions.pdf",bytes=file.size(before),
                           baseline=sha(before),linked=sha(after))
compared <- do.call(rbind,checks)
compared$equal <- compared$baseline==compared$linked
write_precise(compared,"verification/rna/62_connected_products.tsv")
print(with(compared,table(version,equal)))
links <- list()
for (name in fields) {
  baseline <- read62(name,first)
  linked <- read62(name,second)
  location <- if ("source" %in% names(linked)) "source" else "file"
  stopifnot(all(linked$bytes==file.size(linked[[location]])),
            all(linked$sha256==vapply(linked[[location]],sha,"")))
  common <- setdiff(names(linked),c(location,"sha256","bytes"))
  if (name=="mapped_files.tsv") common <- c(common,"bytes","sha256")
  links[[name]] <- check62(name,linked[common],baseline[common])
}
write_checks(do.call(rbind,links),"verification/rna/62_connected_manifests.tsv")
stopifnot(all(compared$equal))
