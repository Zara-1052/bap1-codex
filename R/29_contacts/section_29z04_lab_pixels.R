# 29_contacts/section_29z04_lab_pixels.R
# Do the lab maps preserve the original chromosome 9 counts and distance dependence?
# Unit    a focal 5 kb pair and an eligible pair count per lag, library and normalization
# Inputs  29z03 regions, original Cooler files, 32b maps and 32h–i2 normalization and distance curves
# Outputs 29_contacts/tables/ zic_cooler_counts.tsv and zic_distances.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z04_lab_pixels.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_grid.R")
source("32_promoters/cooler.R")
chromosome <- "chr9"
index_file <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa.fai")
length_bp <- fread(index_file,header=FALSE)[V1==chromosome,V2]
files <- fread(file.path(lab_maps,"cooler_sources.tsv"))
sets <- readRDS(file.path(p7_tables,"zic_bins.rds"))$sets
targets <- c("Zic_TSS","PIF_91548","summits","Gm31409_TSS")
offset_bins <- c(7L,9L,27L,107L,134L,135L)

# 29z04.1  Read the same upper-triangular cells directly from Cooler ----
# Only listed pixels have positive counts. An absent pair in a
# retrieved row contributes a measured zero to the contact map.
all_bins <- sort(unique(unlist(sets,use.names=FALSE)))
right <- data.table(target=rep(targets,lengths(sets[targets])),bin2=unlist(sets[targets],use.names=FALSE))
raw_pixels <- function(path) {
  map <- open_cooler(path)
  on.exit(map$close())
  index <- cooler_index(map,map_res)
  id <- match(chromosome,index$chromosomes)
  first <- as.integer(index$offsets[id])
  stopifnot(index$lengths[id]==length_bp)
  observed <- lapply(all_bins,function(bin) {
    partners <- right[bin2>bin]
    if (!nrow(partners)) return(NULL)
    location <- first+bin
    left_start <- cooler_values(map[["bins/start"]],location,location+1L)
    stopifnot(left_start==bin*map_res)
    values <- read_pixels(map,index,location,location+1L)
    found <- match(first+partners$bin2,values$b)
    data.table(bin1=bin,partners,reported=!is.na(found),
               raw=ifelse(is.na(found),0L,values$n[found]))
  })
  rbindlist(observed)
}
curves <- lab_expected()
pixels <- lags <- list()
for (stage in age_levels) {
  weights <- setNames(lapply(map_schemes,function(method)
    lab_weights(stage,method)[chrom==chromosome]),map_schemes)
  for (library_id in contact_samples) {
    path <- files[age==stage & sample==library_id,path]
    stopifnot(length(path)==1L)
    direct <- raw_pixels(path)
    band <- lab_band(stage,library_id,chromosome)
    direct[,stored:=band[cbind(bin1+1L,bin2-bin1+1L)]]
    if (any(direct$stored!=direct$raw)) {
      print(direct[stored!=raw][1])
      stop("Map and source file disagree in ",path)
    }
    name <- paste(stage,library_id)
    pixels[[name]] <- cbind(age=stage,sample=library_id,direct)
    cat(name,nrow(direct),"checked pixels including",sum(!direct$reported),"zeros\n")

    # 29z04.2  Recount the valid pairs and their observed signal ----
    # Include eligible pairs with no reads in the denominator. Raw uses
    # unit weights. VC and ICE use their own per-bin correction factors.
    for (scheme in map_schemes) {
      mask <- weights[[scheme]]$valid
      w <- weights[[scheme]][[paste0(library_id,"_weight")]]
      curve <- distance_profile(curves,stage,library_id,chromosome,scheme)
      sums <- lapply(offset_bins,function(lag) {
        left <- which(head(mask,-lag) & tail(mask,-lag))
        value <- band[left,lag+1L]*w[left]*w[left+lag]
        data.table(lag,n=length(left),eligible=curve$n_valid[lag+1L],
                   mean_direct=mean(value),expected=curve$expected[lag+1L])
      })
      distances <- rbindlist(sums)
      stopifnot(all(distances$n==distances$eligible),all(abs(distances$mean_direct-distances$expected)
                 <=1e-8+1e-8*abs(distances$mean_direct)))
      lags[[paste(name,scheme)]] <- cbind(age=stage,sample=library_id,scheme=scheme,distances)
    }
  }
}
fwrite(rbindlist(pixels),file.path(p7_tables,"zic_cooler_counts.tsv"),sep="\t")
write_precise(rbindlist(lags),file.path(p7_tables,"zic_distances.tsv"))
cat("Saved focal lab pixels and distance checks in",p7_tables,"\n")
