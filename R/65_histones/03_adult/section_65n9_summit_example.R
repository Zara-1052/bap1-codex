# 65_histones/03_adult/section_65n9_summit_example.R
# Where does the midpoint fall between two equally high H2AK119ub blocks?
# Unit    One base in the first tied peak of the early control in 65n7
# Inputs  65n7 changed peaks and the corresponding original integer bedGraph
# Outputs 65_histones/03_adult/figures/{summit_positions.tsv,summit_heights.tsv,summit_positions.pdf}
# From research/R on EC2 in cleave run
# Rscript 65_histones/03_adult/section_65n9_summit_example.R

suppressPackageStartupMessages(library(ggplot2))
source_dir <- file.path(Sys.getenv("LAB_1","/data/rs_256"),"workdir/seacr.aug12.all.frag")
out <- "65_histones/03_adult/figures"
regions <- read.delim("65_histones/03_adult/tables/developmental/tied_summits.tsv")
example <- regions[regions$library == "sorted_H2AK119ub_ctrl_1_early", ][1L, ]
print(example)

# 1. Trace every base in this half-open peak, including uncovered gaps.
path <- file.path(source_dir,paste0(example$library,"_aligned_reads_treat_integer.bdg"))
runs <- data.table::fread(path,header = FALSE,col.names = c("chrom","start","end","depth"),
                          data.table = FALSE,nThread = 1L)
overlap <- subset(runs,chrom == example$chrom & start < example$end & end > example$start)
bases <- seq.int(example$start,example$end-1L)
index <- findInterval(bases,overlap$start)
stopifnot(all(index > 0L))
height <- ifelse(bases < overlap$end[index],overlap$depth[index],0L)
plot_data <- data.frame(library = example$library,chrom = example$chrom,position0 = bases,
           offset = bases-example$start,fragments = height,at_max = height == max(height))
sites <- data.frame(point = c("First maximum","Midpoint","Last maximum"),
    position0 = c(example$before,example$after,example$re-1L))
sites$offset <- sites$position0-example$start
sites$fragments <- height[match(sites$position0,bases)]
print(sites)
stopifnot(all(sites$fragments == c(example$original_height,example$restored_height,example$last_height)))
readr::write_tsv(plot_data,file.path(out,"summit_heights.tsv"))
readr::write_tsv(sites,file.path(out,"summit_positions.tsv"))

# 2. Redraw from these two saved tables on either platform.
plot_data <- read.delim(file.path(out,"summit_heights.tsv"))
sites <- read.delim(file.path(out,"summit_positions.tsv"))
sites$label <- sprintf("%s\n%d fragments",sites$point,sites$fragments)
sites$label_y <- max(plot_data$fragments)*1.33
positions <- range(plot_data$position0)
subtitle <- sprintf("H2AK119ub, early control 1     mm10 %s [%s, %s)",plot_data$chrom[1],
                    format(positions[1],big.mark = ","),format(positions[2]+1L,big.mark = ","))
p <- ggplot(plot_data,aes(offset,fragments))+
  geom_area(fill = "#D8E5EB",stat = "identity")+
  geom_step(colour = "#244D65",linewidth = .4)+
  geom_segment(data = sites,aes(xend = offset,y = fragments,yend = label_y-.9),
               colour = "#6D7881",linewidth = .35,linetype = 2)+
  geom_point(data = sites,aes(colour = point),size = 3)+
  geom_text(data = sites,aes(label = label,y = label_y,colour = point),
            fontface = "bold",lineheight = 1,size = 3.5)+
  scale_colour_manual(values = c("Midpoint" = "#AE461C","First maximum" = "#146250",
                                 "Last maximum" = "#146250"),guide = "none")+
  scale_y_continuous(breaks = seq(0,max(plot_data$fragments),2),expand = expansion(mult = c(0,.11)))+
  labs(title = "The midpoint between tied maxima can miss both peaks",subtitle = subtitle,
       x = "Distance from the start of the peak (bp)",y = "Fragments covering the base",
       caption = sprintf("The archived label retained only the first coordinate. Restoring the last coordinate moves the midpoint by %d bp.",
                         sites$position0[2]-sites$position0[1]))+
  theme_minimal(base_size = 11)+
  theme(panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(size = 15,face = "bold"),
        plot.subtitle = element_text(colour = "#485766",margin = margin(b = 9)),
        plot.caption = element_text(hjust = 0,colour = "#485766",margin = margin(t = 10)),
        plot.margin = margin(15,17,12,13))
ggsave(file.path(out,"summit_positions.pdf"),p,width = 9.6,height = 5.1,device = cairo_pdf)
cat("Saved the peak profile and both plot tables in",out,"\n")
