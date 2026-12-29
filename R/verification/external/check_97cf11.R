# Rscript verification/external/check_97cf11.R
# The embedded Syt1 screenshot has no underlying values. Compare its
# six displayed profile shapes using a fixed viewport. This is a
# descriptive diagnostic only. The numerical check is in check_97cf07.R.
source("shared/precision.R")
source("shared/formats.R")
files <- "verification/external/iterations/97/conference1"
panel <- file.path(files,"p9_114.jpeg")
im <- reticulate::import("PIL.Image",convert=FALSE)$open(panel)
rgb <- reticulate::py_to_r(reticulate::import("numpy",convert=FALSE)$array(im))
im$close()
stopifnot(identical(dim(rgb),c(876L,1856L,3L)))
storage.mode(rgb) <- "double"
review <- data.frame(mark=rep(c("H2AK119ub","5mC","5hmC"),each=2),
    genotype=rep(c("ctrl","mut"),3),channel=rep(c(3,1,2),each=2),
    top=c(140,198,327,390,550,614),bottom=c(187,253,371,437,595,662),
    conference_limit=rep(c(30,2,1),each=2))
data <- read.delim("97_conference/tables/browser_tracks.tsv.gz")
# Pixel coordinates refer to the original 1,856 × 876 JPEG. Count
# colored pixels over a constant span. The first control annotation
# intrudes into the first 200 columns, so also report a trimmed result.
edges <- 186:1790
profiles <- list()
for (i in seq_len(nrow(review))) {
    q <- review[i,]
    d <- data[data$mark==q$mark,]
    measured <- d[[paste0("average_",q$genotype)]]
    intensity <- approx(seq(.5,999.5),measured,xout=(seq_along(edges)-.5)*1000/length(edges),rule=2)$y
    matrix <- rgb[(q$top+1):q$bottom,edges+1,]
    other <- setdiff(1:3,q$channel)
    filled <- matrix[,,q$channel] - pmax(matrix[,,other[1]],matrix[,,other[2]]) > 50
    profiles[[i]] <- data.frame(mark=q$mark,genotype=q$genotype,x=edges,
                  image_height=colSums(filled),intensity=intensity,
                  conference_limit=q$conference_limit,retained_limit=unique(d$upper))
}
profile <- do.call(rbind,profiles)
stats <- do.call(rbind,lapply(profiles,function(x) with(x,data.frame(mark=mark[1],genotype=genotype[1],
        r=cor(image_height,intensity),interior_r=cor(image_height[x>385],intensity[x>385]),
        printed_limit=conference_limit[1],retained_limit=retained_limit[1]))))
write_precise(stats,"verification/external/97cf11.tsv")
write_precise(profile,"verification/external/97cf11_pixels.tsv.gz")
print(stats)
# The presentation labels the sample size as four mice per group.
# Check counts against the named adult releases without assuming that
# every conference panel unambiguously identifies a dated release.
adult <- read.delim("01_measurements/tables/adult_evoC.tsv")
sums <- do.call(rbind,lapply(split(adult,adult$condition),function(d) data.frame(
    condition=d$condition[1],libraries=length(unique(d$sample)),mice=length(unique(d$tag)),
    min_per_pool=min(table(d$sample)),max_per_pool=max(table(d$sample)))))
write_precise(sums,"verification/external/97cf11_mice.tsv")
print(sums)
stopifnot(all(sums$libraries==4),all(sums$mice==12))
