# TIFF output: direct R drawing, lossless LZW. A temporary parallel proof retains the PNG-native checks.
# Figure 4 | combined layout preview from two frozen Part 9 display files.
# Rscript --vanilla render_Figure4.R ../Review/Evidence NEW_OUTPUT_DIRECTORY [dpi]
# Uses the graphics helpers from render_tree_panels.R and render_figure3.R.
# No inferences or changes to support, branch coordinates or module selection.
library(grid)
library(ragg)
library(png)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
src <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
dpi <- if (length(args) == 3L) as.integer(args[3]) else 600L
stopifnot(dpi >= 120L, dpi <= 600L, !dir.exists(out), !file.exists(out),
          basename(systemfonts::match_fonts("Arial")$path) == "Arial.ttf")
inputs <- file.path(src, c("FigureS1_tree_nodes.tsv", "Figure3_heatmap_columns.tsv"))
hash <- unname(tools::md5sum(inputs))
stopifnot(identical(hash, c("ca3a79f23a527192322663253b7b32f5","8b5666e82ff7744940e0d48892179700")))
d0 <- read.delim(inputs[1], quote = "", stringsAsFactors = FALSE)
tip <- read.delim(inputs[2], check.names = FALSE)
mods <- c("ST22_M003", "ST22_M017", "ST239_M004", "ST239_M011", "ST239_M012")
mod_names <- c("BlaZ-associated", "erm(C)–repL", "dfrG–tet(M)", "mec-regulatory / cadmium", "PC1-like BlaZ-associated")

stopifnot(identical(tip$column_order,1:99), !anyDuplicated(tip$sample_id),
          identical(tip$lineage,rep(c("ST22","ST239"),c(71L,28L))),
          identical(tip$figure1_tip_index,c(1:71,1:28)))
fractions <- as.matrix(tip[,mods])
dominant <- tip$bioproject=="PRJNA722830"
stopifnot(length(fractions)==495L, all(is.finite(fractions)),all(fractions>=0 & fractions<=1),
          sum(dominant[1:71])==61, sum(dominant[72:99])==2,
          all((tip$project_strip=="PRJNA722830")==dominant))

sources <- c("Other Malaysian genomes" = "#737373", "Terengganu study" = "#6A3D9A",
             "UKM-associated" = "#D73027")

panels <- split(d0, d0$panel)
stopifnot(identical(names(panels),c("a","b")), all(nzchar(tip$sample_id)),
          identical(sort(d0$tip_id[nzchar(d0$tip_id)]),sort(tip$sample_id)))
for (i in seq_along(panels)) {
  d <- panels[[i]]
  d$tip <- nzchar(d$tip_id)
  d$parent <- match(d$parent_id, d$node_id)
  n <- sum(d$tip)
  root <- is.na(d$parent_id)
  kids <- !root
  x <- d$x_relative_branch_length
  stopifnot(all(d$lineage == c("ST22","ST239")[(i-1) %% 2 + 1]),
            nrow(d) == 2*n-1, !anyNA(d$node_id), !anyDuplicated(d$node_id),
            !anyDuplicated(d$tip_id[d$tip]), all(sort(d$y[d$tip]) == seq_len(n)),
            sum(root) == 1, identical(root, is.na(d$parent)), x[root] == 0,
            all(is.finite(x)), all(is.finite(d$y)), all(d$y >= 1 & d$y <= n),
            all(x[kids] >= x[d$parent[kids]]),
            all(tabulate(d$parent, nrow(d)) == 2 * !d$tip))

  j <- match(d$tip_id[d$tip], tip$sample_id)
  group <- factor(d$source_group[d$tip], names(sources))
  b <- d$ultrafast_bootstrap
  stopifnot(n == c(71,28)[i], !anyNA(j), all(tip$lineage[j] == d$lineage[d$tip]),
            all(tip$figure1_tip_index[j] == d$y[d$tip]), !anyNA(group),
            all(table(group) == list(c(2,61,8),c(13,2,13))[[i]]),
            all(is.na(b[d$tip])), all(b >= 0 & b <= 100, na.rm = TRUE),
            sum(b >= 95, na.rm = TRUE) == c(31,15)[i],
            sum(b >= 80 & b < 95, na.rm = TRUE) == c(21,5)[i])
  panels[[i]] <- d
}
levels_z <- c(0, 1/2, 5/7, 31/34, 1)
stopifnot(isTRUE(all.equal(sort(unique(as.vector(fractions))), levels_z, tolerance=1e-12)))
ink <- "#172635"
muted <- "#4B5D69"
mm <- function(x) unit(x, "mm")
label <- function(x, y, text, size = 9, face = "plain", just = "left", col = ink, rot = 0)
  grid.text(text, mm(x), mm(y), just = just, rot = rot,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col))
rect <- function(x, y, w, h, fill)
  grid.rect(mm(x), mm(y), mm(w), mm(h), gp = gpar(fill = fill, col = NA))
segment <- function(x0, y0, x1, y1, col, lwd = .55, lty = 1)
  grid.segments(mm(x0), mm(y0), mm(x1), mm(y1),
                gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
draw_edges <- function(d, x, y, guide_end, width, colour) {
  k <- which(!is.na(d$parent))
  p <- d$parent[k]
  t <- d$tip
  stopifnot(max(x[t]) < guide_end, length(k) == nrow(d)-1)
  # Start every dashed guide at the same x, avoiding striping in dense panels.
  segment(guide_end, y[t], x[t], y[t], "#D1D9DF", .34, "53")
  segment(x[p], y[p], x[p], y[k], colour, width)
  segment(x[p], y[k], x[k], y[k], colour, width)
}


# Source shapes are drawn at a single x beyond the branch-length axis.
source_marks <- function(x, y, group, scale = 1) {
  x <- rep_len(x, length(y))
  j <- which(group == names(sources)[1])
  rect(x[j], y[j], 1.12*scale, 1.12*scale, sources[1])
  j <- which(group == names(sources)[2])
  grid.circle(mm(x[j]), mm(y[j]), r = mm(.63*scale), gp = gpar(col = NA, fill = sources[2]))
  j <- which(group == names(sources)[3])
  grid.polygon(mm(rep(x[j], each = 3) + scale * c(-.77,0,.77)),
               mm(rep(y[j], each = 3) + scale * c(-.55,.79,-.55)),
               id.lengths = rep(3L, length(j)), gp = gpar(col = NA, fill = sources[3]))
}
support <- function(x, y, strong, radius = .49)
  grid.circle(mm(x), mm(y), r = mm(radius), gp = gpar(col = "#111827", lwd = .62,
                                                      fill = ifelse(strong, "#111827", "white")))


blue_ramp <- grDevices::colorRamp(c("#EDF2F5", "#A4C2D4", "#5487AC", "#173D60"), space = "Lab")
fill_for <- function(z) grDevices::rgb(blue_ramp(z), maxColorValue = 255)
project_colours <- c("#D3DCE2", "#AD6D4E")

W <- 170
H <- 237
pitch <- 1.75
left <- 4
right <- 73
sx <- 80
px <- 95.5
mx <- 111 + 12 * (0:4)
tops <- H - c(42, 42 + 71*pitch + 15)
rule <- "#CAD6DF"
project <- function(x,y,flag,h) {
  rect(x, y, ifelse(flag, 7.2, 3.6), h, project_colours[1L + flag])
}
tile <- function(x,y,z,w,h) {
  rect(x, y, w, h, fill_for(z))
  j <- which(z > 0 & z < 1)
  if (length(j)) grid.circle(mm(rep_len(x,length(z))[j] - .31*w),
    mm(rep_len(y,length(z))[j]), r=mm(.36), gp=gpar(fill="white",col=NA))
}

key <- function() {
  label(c(3,48,98),H-4.3,c("Source group","BioProject","Selected modules"),9.6,"bold")
  yl <- H - (9.5 + 4.65 * (0:4))
  source_marks(4.2,yl[1:3],names(sources),1.5)
  label(7.1,yl[1:3],names(sources),8.5)
  project(52,yl[1:2],c(TRUE,FALSE),2.5)
  label(58,yl[1:2],c("PRJNA722830","Other BioProjects"),8.5)
  label(47.8,yl[3],"UFBoot",8.45,"bold")
  support(c(61,73),yl[3],c(TRUE,FALSE),.78)
  label(c(63,75),yl[3],c("≥95%","80% to <95%"),8.1)
  label(98,yl,mods,8.35,"bold")
  label(120,yl,mod_names,8.5)
  label(3,H-26,"Fraction of module\nclusters detected",8.6,"bold")
  k <- 39 + 11.6 * (0:4)
  tile(k,H-24.3,levels_z,10.9,3.0)
  label(k,H-28.6,c("0","1/2","5/7","31/34","1"),8.25,just="centre")
  segment(95.2,H-3,95.2,H-30,rule,.7)
  segment(3,H-32.5,166,H-32.5,rule,.8)
}

draw_panel <- function(i) {
  d <- panels[[i]]
  t <- d$tip
  n <- sum(t)
  ids <- match(d$tip_id[t], tip$sample_id)
  bottom <- tops[i] - n*pitch
  x <- left + d$x_relative_branch_length * (right-left) / .003
  y <- bottom + (d$y - .5) * pitch
  yy <- y[t]
  header <- tops[i]+4.25
  label(3,header,d$panel[1],12,"bold")
  label(10,header,d$lineage[1],11,"bold")
  label(26,header,sprintf("%d assemblies",n),9.3,col=muted)
  label(c(sx,px,mx),header,c("Source","BioProject",sub("^.*_","",mods)),8.35,"bold","centre")
  rect(sx,(tops[i]+bottom)/2,4.7,n*pitch,"#F3F6F8")
  draw_edges(d,x,y,sx-2.65,.77,"#374151")
  b <- d$ultrafast_bootstrap
  j <- which(b >= 80)
  stopifnot(max(x) < right, min(dist(cbind(x[j],y[j]))) > 1.15)
  support(x[j],y[j], b[j] >= 95)
  source_marks(sx,yy,d$source_group[t])
  segment(sx+2.6,yy,px-4,yy,"#D1D9DF",.34,"53")
  segment(px+4,yy,mx[1]-6.1,yy,"#D1D9DF",.34,"53")
  project(px,yy,dominant[ids],pitch-.14)
  for (k in seq_along(mx)) tile(mx[k],yy,fractions[ids,k],11.4,pitch-.14)
  axis <- bottom - 1.45
  ticks <- seq(left,right,length.out=4)
  segment(left,axis,right,axis,ink,.7)
  segment(ticks,axis,ticks,axis-.9,ink,.7)
  label(ticks,axis-3.1,c("0","0.001","0.002","0.003"),8.35,just="centre")
  label(right+6,axis-3.1,"Relative branch length",8.65,col=muted)
}
stopifnot(dir.create(out,recursive=TRUE))
dst <- file.path(out,"Fig4_Malaysian_Trees_and_Modules.tiff")
draw_tiff_or_proof <- function(path, device) {
  device(path,width=W,height=H,units="mm",res=dpi,background="white",snap_rect=FALSE)
  on.exit(dev.off())
  grid.newpage()
  key()
  draw_panel(1)
  draw_panel(2)
}
draw_tiff_or_proof(dst, function(...) agg_tiff(...,compression="lzw"))
proof <- tempfile(fileext=".png")
draw_tiff_or_proof(proof,agg_png)
im <- readPNG(proof,native=TRUE,info=TRUE)
edges <- seq(1L,length(im),by=ncol(im))
top <- seq_len(ncol(im))
stopifnot(all(abs(attr(im,"info")$dpi-dpi)<1),
          all(abs(dim(im)-c(H,W)*dpi/25.4)<1),
          all(im[c(edges,edges+ncol(im)-1,top,length(im)+1-top)]==-1L),
          identical(hash,unname(tools::md5sum(inputs))))
# Sample actual rendered colours, in nativeRaster's row-major order.
verify <- function(x,y,hex) {
  xx <- floor(x*dpi/25.4) + 1
  yy <- nrow(im) - floor(y*dpi/25.4)
  pixels <- im[(yy-1)*ncol(im)+xx]
  expected <- col2rgb(hex)
  for (j in 1:3)
    stopifnot(bitwAnd(bitwShiftR(pixels,8L*(j-1)),255L)==expected[j,])
}
if (dpi == 600L) {
  for (i in 1:2) {
    d <- panels[[i]]
    y <- tops[i] - (sum(d$tip)+.5-d$y)*pitch
    j <- which(d$ultrafast_bootstrap >= 80)
    verify(left+d$x_relative_branch_length[j]*(right-left)/.003,y[j],
           ifelse(d$ultrafast_bootstrap[j]>=95,"#111827","white"))
    verify(sx,y[d$tip],sources[d$source_group[d$tip]])
    k <- which(tip$lineage==d$lineage[1])
    yy <- tops[i]-(length(k)+.5-tip$figure1_tip_index[k])*pitch
    verify(px,yy,project_colours[1L+dominant[k]])
    for (m in seq_along(mx)) {
      z <- fractions[k,m]
      verify(mx[m],yy,fill_for(z))
      verify(mx[m]-.31*11.4,yy,ifelse(z>0 & z<1,"white",fill_for(z)))
    }
  }
  message("Verified parallel proof centres for 495 fractions, 99 sources, 99 BioProjects, 72 support circles and 495 partial-marker positions.")
}
writeLines(c(paste(basename(inputs),"MD5",hash),
  sprintf("%d x %d pixels at %d dpi; %d matched tips, %d fractions.",ncol(im),nrow(im),dpi,
          nrow(tip),length(fractions)),capture.output(sessionInfo())),file.path(out,"R_session.txt"))
