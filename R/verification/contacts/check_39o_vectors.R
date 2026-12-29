# Rscript verification/contacts/check_39o_vectors.R
# Compare the R plot tables with the actual PDF path coordinates.
# PyMuPDF gives the bounds of markers, lines and bars in page points
# measured from the top left. Allow 0.0001 point for conversion through
# single precision on pages up to 900 pt wide. Check the colors exactly.
source("verification/contacts/compare.R")
d <- fread("verification/contacts/39o_vectors.tsv")
d[,x:=(left+right)/2]
d[,y:=(top+bottom)/2]
d[,w:=round(right-left,3)]
d[,h:=round(bottom-top,3)]
gene <- function(stem) fread(file.path("38_gene_contacts/tables/synthesis",paste0(stem,".tsv")))
contact <- function(stem) fread(file.path("39_contact_reviews/tables/synthesis",paste0(stem,".tsv")))
checks <- list()

# Recreate the published axes. Their rectangle is measured in fractions
# from the lower left, unlike the PDF reader's upper-left origin.
axis <- function(xy, origin, length, limits) origin + length*(xy-limits[1])/diff(limits)
projection <- function(frame,xlim,ylim,height) {
    list(x=function(x) 900 * axis(x,frame[1],frame[3],xlim),
         y=function(y) height * (1-axis(y,frame[2],frame[4],ylim)))
}
compare_paths <- function(measured,rendered,name) {
    # The color distinguishes coincident x values in a group.
    by <- intersect(c("color","x","y","left","top"), names(measured))
    a <- copy(measured)
    b <- copy(rendered)
    setorderv(a,by)
    setorderv(b,by)
    check_columns(a,b,name,tolerance=1e-4)
}
# 38s age changes, 38t local changes, both 38u comparisons and both 39o
# partner analyses all use separate x and y scales in the source.
styles <- list(
  age = list(file="gene_chemistry",rect=c(.10,.313,.343,.342),x=c(-.57,1.57),y=c(-2.05,1.03),height=518.4,
             colors=c(inside="70469d",rest="087962"),panel="all"),
  local = list(file="gene_scale",rect=c(.575,.303,.374,.352),x=c(-.54,3.54),y=c(-2.95,2.97),height=518.4,
               colors=c(low="556d80",high="087962"),panel="all"),
  level = list(file="scale_contrast",rect=c(.098,.538,.334,.219),x=c(-.34,1.34),y=c(0,20),height=626.4,
               colors=c(between="132f46",within_top="087962"),panel="left"),
  fifth = list(file="scale_contrast",rect=c(.582,.538,.366,.219),x=c(.46,5.54),y=c(-.5,2.55),height=626.4,
               colors=c(other="556d80",top="087962"),panel="right"),
  range = list(file="contact_choice",rect=c(.103,.265,.496,.272),x=c(-.48,5.48),y=c(-.21,.60),height=561.6,
               colors=c(F="903f73",T="155c95"),panel="left"),
  matched = list(file="contact_choice",rect=c(.707,.265,.245,.272),x=c(-.55,1.55),y=c(-.21,.60),height=561.6,
                 colors=c(F="903f73",T="155c95"),panel="right"))
estimates <- list(
    age=gene("gene_age")[,.(x,y=effect,lo,hi,group=where)],
    local=gene("activity_extremes")[,.(x=x-1,y=estimate,lo,hi,group=side)],
    level=gene("scale_figure_means")[,.(x,y=gap,group)],
    fifth=gene("scale_figure_fifths")[,.(x=fifth,y=mean,lo=pool_lo,hi=pool_hi,group=ifelse(fifth==5,"top","other"))],
    range=contact("contact_ranges")[,.(x,y=value,lo,hi,group=target)],
    matched=contact("contact_matched")[,.(x,y=estimate,lo=lower,hi=upper,group=target)])
pools <- list(
    age=gene("gene_age_points")[,.(x,y=change,group=where)],
    local=gene("activity_pools")[,.(x=x-1,y=change,group=side)],
    level=gene("scale_figure_pools")[,.(x,y=gap,group)],
    fifth=gene("scale_figure_pairs")[,.(x,y=change,group=ifelse(fifth==5,"top","other"))])
for (key in names(styles)) {
    s <- styles[[key]]
    fn <- projection(s$rect,s$x,s$y,s$height)
    screen <- d[file==s$file]
    if (s$panel=="left") screen <- screen[x<if (s$file=="contact_choice") 600 else 450]
    if (s$panel=="right") screen <- screen[x>if (s$file=="contact_choice") 600 else 450]
    data <- estimates[[key]]
    expected <- data[,.(color=unname(s$colors[group]),x=fn$x(x),y=fn$y(y))]
    actual <- screen[type=="fs" & line=="ffffff" & w %in% c(7,7.6) & h==w,.(color=fill,x,y)]
    checks[[key]] <- compare_paths(expected,actual,paste(key,"estimates"))
    if ("lo" %in% names(data)) {
        expected <- data[,.(color=unname(s$colors[group]),x=fn$x(x),top=fn$y(hi),bottom=fn$y(lo))]
        actual <- screen[type=="s" & line %in% s$colors & w==0,.(color=line,x,top,bottom)]
        checks[[paste0(key,"bars")]] <- compare_paths(expected,actual,paste(key,"intervals"))
    }
    if (key %in% names(pools)) {
        expected <- pools[[key]][,.(color=unname(s$colors[group]),x=fn$x(x),y=fn$y(y))]
        actual <- screen[type=="fs" & fill=="ffffff",.(color=line,x,y)]
        checks[[paste0(key,"pools")]] <- compare_paths(expected,actual,paste(key,"pool points"))
    }
}

# Check the original product terms and the partition including bar width.
parts <- gene("gene_bars")
fn <- projection(c(.572,.313,.365,.342),c(-.56,1.56),c(-2.05,1.34),518.4)
expected <- parts[,.(color=ifelse(metric=="H_amount","155c95","903f73"),
                     left=fn$x(x-.126),right=fn$x(x+.126),top=fn$y(pmax(0,mean)),bottom=fn$y(pmin(0,mean)))]
actual <- d[file=="gene_chemistry"&type=="f"&fill!="ffffff",.(color=fill,left,right,top,bottom)]
checks$bars <- compare_paths(expected,actual,"components of H")
fn <- projection(c(.147,.303,.308,.352),c(0,100),c(-.5,3.5),518.4)
shares <- gene("between_genes")
expected <- rbind(
    shares[,.(color="132f46",left=fn$x(0),right=fn$x(between),top=fn$y(order-1+.2675),bottom=fn$y(order-1-.2675))],
    shares[,.(color="c9dfe8",left=fn$x(between),right=fn$x(100),top=fn$y(order-1+.2675),bottom=fn$y(order-1-.2675))])
actual <- d[file=="gene_scale"&type=="f"&fill!="ffffff"&h>20,.(color=fill,left,right,top,bottom)]
checks$shares <- compare_paths(expected,actual,"proportional shares")
expected <- shares[,.(left=fn$x(lower),right=fn$x(upper),top=fn$y(order-1+.313))]
actual <- d[file=="gene_scale"&type=="s"&line=="556d80"&h==0,.(left,right,top)]
checks$whiskers <- compare_paths(expected,actual,"between-gene intervals")

# Check the actual brief from before and after adding the EM comparison.
for (edition in c("first","brief")) {
    before <- d[file==edition & type=="fs" & page==1L & w %in% c(7.4,3.2),.(color=line,x,y)]
    after <- d[file==edition & type=="fs" & page==3L & w==4.3,.(color=line,x,y)]
    colors <- c(ctrl="11588c",mut="8c2e5e")
    a <- gene("brief_means")
    b <- gene("brief_pools")
    expected <- rbind(a[,.(color=unname(colors[genotype]),x=199+14*gap,y=332-52*y)],
                      b[,.(color=unname(colors[genotype]),x=199+14*gap,y=332-52*y)])
    checks[[paste0(edition,"p1")]] <- compare_paths(expected,before,paste(edition,"page one"))
    expected <- contact("brief_dots")[,.(color=unname(colors[genotype]),x=194+51*ratio,
         y=520+26*(line-1)+6*(as.integer(sub(".*_M","",sample))-2L))]
    checks[[paste0(edition,"p3")]] <- compare_paths(expected,after,paste(edition,"page three"))
}
write_comparisons(checks,"39o_vectors_check.tsv")
