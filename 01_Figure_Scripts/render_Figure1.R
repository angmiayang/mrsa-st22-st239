# TIFF output: direct R drawing, lossless LZW. A temporary parallel proof retains the PNG-native checks.
# Figure 1, Option C. Draw from existing tables, without resampling.
# Rscript --vanilla render_Figure1.R ../Review NEW_OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
pkg <- normalizePath(args[1], mustWork = TRUE)
inputs <- file.path(pkg, "Reproducibility", "02_Figure_Source_Data", "Figure_1")
out <- args[2]
stopifnot(!file.exists(out))
ref_png <- file.path(pkg, "Fig1_Core_SNP_Diversity_and_Sampling.png")
paths <- c(file.path(inputs, c("render_figure_1_preview.R","Fig2_display_distances.tsv",
  "PH02_fixed10_summary.tsv","bioproject_diversity_sensitivity.tsv",
  "cluster_aware_diversity_sensitivity_recomputed.tsv")),ref_png)
hash <- unname(tools::md5sum(paths))
stopifnot(identical(hash,c("be49ae63c96136d4c3631ed2fbd261a5","999a5b4a7be9144e99cb9b183aa861a3",
  "1089814f06582f6157527c4b37a0f053","99315687cf2864581a40326e21643f78",
  "007b29c9e85dca09f1782cbcf1644088","1f9f8d10ad1a344ec74d947d4e3f7902")))
for (p in c("ragg", "png", "systemfonts")) stopifnot(requireNamespace(p, quietly = TRUE))
stopifnot(tolower(basename(systemfonts::match_fonts("Arial")$path)) == "arial.ttf")
library(grid)

table_input <- function(file) read.delim(file.path(inputs, basename(file)), check.names = FALSE,
                                        fileEncoding = "UTF-8")

# ponytail: reuse the verified a/b data and drawing block, not the preview wrapper.
# The companion R file is the original renderer; its other blocks are not executed.
ref_code <- readLines(file.path(inputs, "render_figure_1_preview.R"), warn = FALSE, encoding = "UTF-8")
first <- which(startsWith(ref_code, "source_path <-"))
after <- which(startsWith(ref_code, "qc <- file.path("))
stopifnot(length(first) == 1L, length(after) == 1L, first < after)
ab <- list2env(list(active = ".", read_tsv = table_input), parent = globalenv())
eval(parse(text = ref_code[first:(after - 1L)], encoding = "UTF-8"), envir = ab)
stopifnot(ab$width == 170, ab$height == 85, is.function(ab$draw))

r <- table_input("PH02_fixed10_summary.tsv")
stopifnot(identical(r$scenario, c("full_cohort", "exclude_PRJNA722830")),
          identical(r$available_st22, c(71L, 10L)), identical(r$available_st239, c(28L, 26L)),
          all(r$n_per_lineage == 10L), all(r$pairs_per_lineage == 45L), all(r$draws == 10000L),
          all(r$finite_ratios == r$draws & r$st239_higher == r$draws),
          identical(round(r$median_ratio, 2), c(3.71, 2.15)),
          identical(round(r$q025_ratio, 2), c(2.46, 1.53)), identical(round(r$q975_ratio, 2), c(5.20, 2.66)),
          all(r$q025_ratio <= r$median_ratio & r$median_ratio <= r$q975_ratio))


caps <- table_input(basename(paths[4]))
cc <- table_input(basename(paths[5]))
cap_ids <- paste0("bioproject_cap_",c(1,2,5),"_equalized")
stopifnot(!anyDuplicated(caps$analysis),all(cap_ids %in% caps$analysis))
# Only caps here. The matching full/exclusion pair is from the same PH02 run.
caps <- caps[match(cap_ids,caps$analysis),]
stopifnot(all(caps$iterations==10000),all(cc$iterations==10000),
          identical(caps$equalized_n,c(10L,12L,15L)),
          identical(cc$single_linkage_threshold_snp,c(0L,5L,10L,25L)),
          identical(cc$st22_clusters,c(66L,43L,34L,6L)),
          identical(cc$st239_clusters,c(25L,24L,24L,23L)),
          all(cc$equalized_representatives_per_lineage==pmin(cc$st22_clusters,cc$st239_clusters)))
bounds <- function(x,n) data.frame(n=n,lo=x$ratio_q025,
        mid=x$median_st239_to_st22_ratio,hi=x$ratio_q975)
fixed <- data.frame(n=r$n_per_lineage,lo=r$q025_ratio,mid=r$median_ratio,hi=r$q975_ratio)
pc <- rbind(fixed[1,],bounds(caps,caps$equalized_n),fixed[2,])
pd <- bounds(cc,cc$equalized_representatives_per_lineage)
allrows <- rbind(pc,pd)
stopifnot(all(is.finite(as.matrix(allrows))),all(with(allrows, .5<lo & lo<=mid & mid<=hi & hi<5.5)),
          identical(round(pc$mid,2),c(3.71,2.80,2.67,2.90,2.15)),
          all(pd$mid==c(3.647,3.528,3.256,2.220)))
ink <- ab$ink
muted <- ab$muted
mm <- ab$mm
text <- ab$label
line <- ab$segment
guide <- "#DCE4E9"
teal <- "#106961"
slate <- "#375670"

# Both sensitivity panels use the same ratio mapping and medians of draw ratios.
X <- function(x,offset) 40.25 + offset + (x-.5)*6.65
Y <- function(k) seq(53.6,19.4,length.out=k)
forest <- function(z,offset,cols,shapes) {
  x <- function(value) X(value,offset)
  y <- Y(nrow(z))
  line(x(2:5),14.1,x(2:5),58.3,"#E5EBEE",.62)
  line(x(1),14.1,x(1),58.3,"#6D808D",.9,"dashed")
  line(x(.5),14.1,x(5.5),14.1,muted,.73)
  line(x(1:5),14.1,x(1:5),13.05,muted,.7)
  text(x(1:5),10.2,as.character(1:5),8.5,just="centre",col=muted)
  text(x(3),63.1,"95% draw range",8.45,"bold","centre",muted)
  text(83.7+offset,63.1,"Median",8.35,"bold","right",muted)
  line(x(z$lo),y,x(z$hi),y,cols,1.55)
  for(b in list(z$lo,z$hi)) line(x(b),y-1.2,x(b),y+1.2,cols,1.1)
  grid.points(mm(x(z$mid)),mm(y),pch=shapes,size=mm(3),
              gp=gpar(fill=cols,col="white",lwd=.78))
  text(83.4+offset,y,sprintf("%.2f",z$mid),9.55,"bold","right",cols)
}

draw_C <- function() {
  text(c(4.7,87.9),71.4,c("c","d"),11.2,"bold")
  text(c(11.1,94.3),71.4,c("BioProject sampling","One genome per component"),11.1,"bold")
  # Open a 10 mm gutter by moving only the n and interval/median columns of c.
  shift <- 5.8
  line(c(4.7,87.9),59.2,c(83.7-shift,166.9),59.2,guide,.75)
  text(4.7,63.1,"Sampling rule",8.5,"bold",col=muted)
  text(c(34.8-shift,119),63.1,"n",9.45,"bold.italic","centre",muted)
  yc <- Y(nrow(pc))
  text(4.7,yc,c("Full archive","≤1 per project","≤2 per project","≤5 per project",
            "Exclude\nPRJNA722830"),8.75)
  text(34.8-shift,yc,pc$n,8.65,just="centre")
  forest(pc,-shift,c(teal,rep(slate,3),teal),c(23,21,21,21,23))
  yd <- Y(nrow(pd))
  text(91.4,63.35,"SNP\ncut-off",8.15,"bold","centre",muted)
  text(105.8,65.2,"Components",8.15,"bold","centre",muted)
  text(c(101,110.6),61.6,c("ST22","ST239"),8.1,"bold","centre",ab$series)
  text(91.4,yd,cc$single_linkage_threshold_snp,8.85,"bold","centre")
  text(101,yd,cc$st22_clusters,8.7,just="centre",col=ab$series[1])
  text(110.6,yd,cc$st239_clusters,8.7,just="centre",col=ab$series[2])
  text(119,yd,pd$n,8.65,just="centre")
  forest(pd,83.2,rep(teal,4),rep(21,4))
  text(90.8,4.25,"ST239/ST22 ratio of median pairwise core-SNP distances",9.5,just="centre")
}
width <- ab$width
lower_h <- 77
height <- ab$height + 3 + lower_h
panels <- function(draw_cd) {
  pushViewport(viewport(x = 0, y = 1, just = c("left", "top"), width = mm(width), height = mm(ab$height)))
  ab$draw()
  popViewport()
  pushViewport(viewport(x = 0, y = 0, just = c("left", "bottom"), width = mm(width), height = mm(lower_h)))
  draw_cd()
  popViewport()
}

draw <- function(path, dpi, draw_cd, device) {
  device(path, width=width, height=height, units="mm", res=dpi, background="white")
  on.exit(dev.off())
  panels(draw_cd)
}

stopifnot(dir.create(out))
path <- file.path(out,"Fig1_Sampling_Sensitivity.tiff")
draw(path,600,draw_C,function(...) ragg::agg_tiff(...,compression="lzw"))
proof <- tempfile(fileext=".png")
draw(proof,600,draw_C,ragg::agg_png)
ref <- png::readPNG(ref_png,native=TRUE)
img <- png::readPNG(proof,native=TRUE,info=TRUE)
top_pixels <- floor(ab$height/25.4*600)*ncol(ref)
stopifnot(identical(dim(img),dim(ref)), all(abs(attr(img,"info")$dpi-600)<1),
          identical(img[seq_len(top_pixels)],ref[seq_len(top_pixels)]),
          identical(hash,unname(tools::md5sum(paths))))
writeLines(c("Figure 1 Option C, 10 mm gutter; display checks only.",paste(basename(paths),"MD5",hash),
             sprintf("%d x %d at 600 dpi. %d pixels identical, panels a-b.",ncol(img),nrow(img),top_pixels),
             "Panel c: PH02 full and exclusion, with 3 earlier caps between.",
             "Panel d: one representative per selected component.",
             capture.output(print(allrows)),capture.output(sessionInfo())),file.path(out,"R_session.txt"))
message("Matched original top row: ",top_pixels," pixels.")
