# Rscript verification/external/check_85g.R
# Require all flag vectors, ordered intervals and both versions of
# the opportunity table exactly. An input interval may have many hits.
source("verification/core/compare.R")
source("85_window_prediction/window_inputs.R")
data.table::setDTthreads(1L)
archive <- "../investigations/discordance"
proof <- "verification/external/iterations/85/review"
tests <- list()
capture <- function(n) read_parquet(file.path(proof,paste0(n,".parquet")))
get <- function(n) read_tsv(file.path(window_tables,paste0(n,".tsv")))
q <- get("landmarks")
landmarks <- read_tsv("../investigations/polycomb/results/joint_sites_all.tsv.gz")
principal <- read_tsv("../investigations/polycomb/results/raw_adult_site_map30.tsv.gz")
selected <- principal[as.logical(principal$primary), ]
y <- landmarks[c("landmark","chrom","center","relative_new","old_gains")]
y$gain <- as.logical(selected$gain[match(y$landmark,selected$landmark)])
y$relative_new <- as.logical(y$relative_new)
y$old_gains <- as.logical(y$old_gains)
tests$sites <- compare_tables(q,y,"ordered landmarks")
stopifnot(sum(q$old_gains)==1056L,sum(q$gain)==1897L,sum(q$relative_new)==54L)
for (k in c("H3K27me3","H2AK119ub")) {
  x <- data.table::fread(file.path("../paper/fullpeaks",paste0("adult_",k,".bed.gz")),
              col.names=c("chrom","start","end","label"),header=FALSE,data.table=FALSE)
  x <- x[x$label=="up",c("chrom","start","end")]
  name <- if (k=="H3K27me3") "me3" else "ub"
  assign(name,x)
}
tests$overlap <- compare_tables(get("context_overlap"),capture("context_overlap"),"new peaks",
                               c("arm","type","distance"))
tests$old <- compare_tables(get("context_overlap"),file.path(archive,"results/context_overlap.tsv"),
                            "published new peaks",c("arm","type","distance"))
x <- read_tsv(file.path(window_tables,"overlap_windows.tsv.gz"))
links <- readRDS(file.path(window_tables,"overlap_sites.rds"))
sha <- function(bytes) digest::digest(bytes,algo="sha256",serialize=FALSE)
locations <- function(x) sha(charToRaw(paste0(paste0(x$chrom,":",x$start,"-",x$end),"\n",collapse="")))
fingerprint <- function(a,b,hit) data.frame(query=locations(a),reference=locations(b),
                                         n=nrow(a),positive=sum(hit),flags=sha(as.raw(hit)))
for (version in c("first","final")) {
  early <- version=="first"
  tab <- get(if (early) "old_peak_opportunities" else "peak_opportunities")
  source <- file.path(archive,if (early) "logs/initial_opportunities.tsv" else "results/peak_opportunities.tsv")
  tests[[version]] <- compare_tables(tab,capture(paste0(version,"_peak_opportunities")),paste(version,"opportunities"))
  tests[[paste0(version,"_text")]] <- compare_tables(tab,source,paste(version,"archived"))
  calls <- list()
  for (i in seq_len(nrow(tab))) {
    d <- tab[i, ]
    w <- x[x$arm==d$arm & x$source==d$source & x$margin==d$margin, ]
    l <- links[[paste(d$arm,d$source,d$margin)]]
    points <- data.frame(chrom=q$chrom,start=q$center-d$margin,end=q$center+d$margin+1L)
    extended <- transform(w,start=start-d$margin,end=end+d$margin)
    selected <- if (early) q$old_gains else q$gain
    gains <- if (early) w$earlier else w$near_increase
    stopifnot(all((w$site %in% l$pairs$site)==w$qualify),all((q$landmark %in% l$pairs$landmark)==l$near))
    calls[[i]] <- rbind(fingerprint(points,w,l$near),fingerprint(w,points,w$qualify),
              fingerprint(w,points[q$relative_new, ],w$near_new),
              fingerprint(w,points[selected, ],gains),
              fingerprint(extended,me3,w$full_me3_gains),fingerprint(extended,ub,w$full_ub_gains))
  }
  tests[[paste0(version,"_flags")]] <- compare_tables(do.call(rbind,calls),
                   file.path(proof,paste0(version,"_overlap.tsv")),paste(version,"all overlap flags"))
}
print(table(old=q$old_gains,principal=q$gain))
print(get("change_in_opportunities"))
save_comparison(do.call(rbind,tests),"verification/external/85g.tsv")
