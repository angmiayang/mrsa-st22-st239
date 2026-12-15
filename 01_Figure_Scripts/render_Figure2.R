# TIFF output: direct R drawing, lossless LZW. A temporary parallel proof retains the PNG-native checks.
# Four-figure preview: display frozen tree coordinates, no tree inference.
# Rscript --vanilla render_Figure2.R EVIDENCE ARCHIVED_METADATA NEW_DIRECTORY
library(grid)
library(ragg)
library(png)
a <- commandArgs(TRUE)
stopifnot(length(a)==3L, !file.exists(a[3]), basename(systemfonts::match_fonts("Arial")$path)=="Arial.ttf")
inputs <- c(file.path(a[1], c("Figure2_tree_nodes.tsv","Figure2_comparison_manifest.tsv")), a[2])
out <- a[3]
sha <- function(f) unname(vapply(f, function(x) digest::digest(file=x, algo="sha256"), ""))
hash <- sha(inputs)
stopifnot(identical(hash,c("ca3196cb163ed7c46ede73ee8086514e0a62bcf9cf353862aeee230b2c169f81",
 "70487cb37ef98f1927c552ec06b970d37b4ec7cae8c211a7db30b063e8b95df7",
 "df66b079c6dd0c7f616b5d7795d7bf4ca85cf0bdebda6550bd326705c06cecff")))
tab <- function(p) read.delim(p,quote="",check.names=FALSE,stringsAsFactors=FALSE)
m <- tab(inputs[2])[,c(1:5,8)]
names(m) <- c("panel","scope","lineage","accession","country","tip")
g <- tab(inputs[3])[,c("tree_label","assembly_accession","lineage","country","continent")]
j <- m$scope=="Global"
key <- function(x,y) paste(x,y,sep=":")
stopifnot(nrow(m)==446, sum(j)==238, nrow(g)==238, !anyNA(m), !anyNA(g),
          all(nzchar(m$country)), all(nzchar(m$tip)), all(nzchar(m$accession)),
          !anyDuplicated(key(m$scope,m$accession)), !anyDuplicated(key(m$panel,m$tip)),
          !anyDuplicated(g$tree_label), !anyDuplicated(g$assembly_accession),
          setequal(m$tip[j],g$tree_label))
g <- g[match(m$tip[j],g$tree_label),]
stopifnot(all(g$assembly_accession==m$accession[j]),all(g$lineage==m$lineage[j]),
          all(g$country==m$country[j]), sum(g$country=="Turkey")==6,
          all(g$continent[g$country=="Turkey"]=="Europe"),all(g$lineage[g$country=="Turkey"]=="ST239"))
shared <- m[!j & m$accession %in% m$accession[j],]
z <- g[match(shared$accession,g$assembly_accession),]
stopifnot(nrow(shared)==148,all(shared$lineage==z$lineage),all(shared$country==z$country),
          all(table(shared$lineage, shared$country=="Malaysia")==matrix(c(24,25,71,28),2)))
# Display labels only. Retain the project continent field; separate MY, group the Americas.
m$lane <- m$country
m$lane[j] <- g$continent
m$lane[j & m$country=="Malaysia"] <- "Malaysia"
m$lane[m$lane=="Asia"] <- "Other Asia"
m$lane[m$lane %in% c("South America","North America")] <- "Americas"
reg <- c("Malaysia","Singapore","Thailand")
glob <- c("Malaysia","Other Asia","Europe","Americas","Africa","Oceania")
palette <- c(Malaysia="#174D78",Singapore="#338780",Thailand="#BB8720",
             "Other Asia"="#338780", Europe="#755495",Americas="#C75D2B",Africa="#956A13",Oceania="#4A687B")
ncheck <- list(c(71,19,5),c(28,35,50),c(71,24,45,0,0,0),c(28,36,20,12,1,1))
nodes <- tab(inputs[1])
panels <- split(nodes,nodes$panel)
stopifnot(identical(names(panels),letters[1:4]))
for(i in 1:4) {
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
  meta <- m[m$panel==letters[i],]
  pos <- match(d$tip_id[d$tip],meta$tip)
  stopifnot(length(pos)==nrow(meta),!anyNA(pos),!anyDuplicated(pos),all(meta$lineage==d$lineage[1]),
            all(d$scale_bar_length==.0005),all(meta$scope==if(i<=2) "Regional" else "Global"))
  d$lane <- NA_character_
  d$lane[d$tip] <- meta$lane[pos]
  stopifnot(identical(d$origin_lane[d$tip],if(i<=2) d$lane[d$tip] else
            ifelse(d$lane[d$tip]=="Malaysia","Malaysia","Other global comparators")))
  lanes <- if(i<=2) reg else glob
  stopifnot(all(d$lane[d$tip] %in% lanes),all(table(factor(d$lane[d$tip],lanes))==ncheck[[i]]))
  panels[[i]] <- d
}

# Basic primitives and rectangular branch convention from Part 9 render_tree_panels.R.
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
  segment(guide_end, y[t], x[t], y[t], "#DFE6EB", .28, "63")
  segment(x[p], y[p], x[p], y[k], colour, width)
  segment(x[p], y[k], x[k], y[k], colour, width)
}


W <- 170
H <- 216
dpi <- 600
draw_panel <- function(i) {
  d <- panels[[i]]
  t <- d$tip
  n <- sum(t)
  regional <- i<=2
  groups <- if(regional) reg else glob
  left <- if(i %% 2) 4 else 90
  bot <- if(regional) 124 else 10
  h <- if(regional) 63 else 76
  top <- bot+h
  centre <- left + if(regional) c(58,65,72) else seq(49,73,by=4.8)
  lane_width <- if(regional) 5.4 else 3.85
  names(centre) <- groups
  label(left,top+12.7,letters[i],11.2,"bold")
  label(left+6.4,top+12.7,d$lineage[1],11.1,"bold")
  label(left+6.4,top+6.9,paste(n,"assemblies"),9.1,col=muted)
  label(centre-.6,top+7.05,groups,8.3,"bold","right",ink,-58)
  pitch <- h/n
  scale <- (centre[1]-left-lane_width/2-2.1)/max(d$x_relative_branch_length)
  x <- left+.35+d$x_relative_branch_length*scale
  y <- bot+(d$y-.5)*pitch
  actual <- table(factor(d$lane[t],groups))
  label(centre,top+3,as.character(actual),8.5,"bold","centre",ifelse(actual>0,ink,"#667887"))
  rect(centre,bot+h/2,lane_width,h,"#F3F6F8")
  draw_edges(d,x,y,centre[1]-lane_width/2-.35,.59,"#394D5B")
  rect(centre[d$lane[t]],y[t],lane_width,pitch*.84,palette[d$lane[t]])
  ends <- left+.35+c(0,unique(d$scale_bar_length)*scale)
  sy <- bot-4.25
  segment(ends[1],sy,ends[2],sy,ink,.85)
  segment(ends,sy-.75,ends,sy+.75,ink,.85)
  label(ends[2]+2,sy,"0.0005",8.5)
  data.frame(panel=letters[i],tip=d$tip_id[t],lane=d$lane[t],x_mm=centre[d$lane[t]],y_mm=y[t],
             fill=unname(palette[d$lane[t]]),row.names=NULL)
}
stopifnot(dir.create(out,recursive=TRUE))
dest <- file.path(out,"Fig2_Regional_Global_Phylogenies.tiff")
draw_tiff_or_proof <- function(path, device) {
  device(path,width=W,height=H,units="mm",res=dpi,background="white",snap_rect=FALSE)
  on.exit(dev.off())
  label(4,c(211,110),c("Southeast Asian comparison","Global comparison"),11.5,"bold")
  segment(c(62,45),c(211,110),166,c(211,110),"#C7D4DC",.72)
  do.call(rbind,lapply(1:4,draw_panel))
}
marks <- draw_tiff_or_proof(dest, function(...) agg_tiff(...,compression="lzw"))
proof <- tempfile(fileext=".png")
stopifnot(identical(marks,draw_tiff_or_proof(proof,agg_png)))
img <- readPNG(proof,native=TRUE,info=TRUE)
stopifnot(nrow(marks)==446,all(abs(attr(img,"info")$dpi-600)<1),
          identical(hash,sha(inputs)))
focus <- (nrow(img)-1L-floor(marks$y_mm*dpi/25.4))*ncol(img)+1L+floor(marks$x_mm*dpi/25.4)
colours <- col2rgb(marks$fill)
for(j in 1:3) stopifnot(all(bitwAnd(bitwShiftR(img[focus],8L*(j-1)),255L)==colours[j,]))
pos <- match(key(marks$panel,marks$tip),key(m$panel,m$tip))
stopifnot(!anyNA(pos),!anyDuplicated(pos),all(marks$lane==m$lane[pos]))
marks$country <- m$country[pos]
marks$accession <- m$accession[pos]
write.table(marks,file.path(out,"Tip_display_key.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(c(paste(basename(inputs),"SHA256",hash),
             sprintf("%d x %d pixels; 600 dpi; 446 origins matched; 148 shared accessions.",ncol(img),nrow(img)),
             capture.output(print(table(m$panel,m$lane))),capture.output(sessionInfo())),file.path(out,"R_session.txt"))
message("Verified 446/446 origin marks and 238/238 global metadata matches.")
