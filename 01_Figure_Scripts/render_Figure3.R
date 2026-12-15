# TIFF output: direct R drawing, lossless LZW. A temporary parallel proof retains the PNG-native checks.
# Rscript --vanilla render_Figure3.R SOURCE_DIRECTORY NEW_OUTPUT_DIRECTORY
# Display only: frozen summary rows, no assembly-level data or new estimates.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, !file.exists(args[2]))
library(grid)
files <- file.path(args[1],c("aggregate_counts.tsv","input_qc.json","evidence_ledger.tsv"))
sha <- function() vapply(files,function(f) digest::digest(file=f,algo="sha256"),"",USE.NAMES=FALSE)
hashes <- sha()
stopifnot(identical(hashes,c(
  "3f47a8e7615284202ad956c29de7d87eaec94f5fe6ab013beb2bbf1a0ff29438",
  "7b89259fa83e4d9871f477aa7550ba7766a3aeb8784a5113010883505d20bdfd",
  "b289c7f28cc645ac6b29c41ec000d4026ec2a9e807480f2edc60cfc71360e3ca")))
fonts <- systemfonts::match_fonts(c("Arial","Arial"),weight=c("normal","bold"))$path
stopifnot(identical(basename(fonts),c("Arial.ttf","Arial Bold.ttf")))
qc <- jsonlite::fromJSON(files[2])
ledger <- read.delim(files[3],row.names=1, fileEncoding="UTF-8")
tab <- read.delim(files[1])
total <- subset(tab,project_support=="all" & frequency_class=="all")
a <- do.call(rbind,lapply(qc$count_distributions,unlist))
b <- subset(tab,mode=="assembly" & project_support=="all" & frequency_class!="all")
focus <- "PRJNA722830"
scenarios <- subset(total,mode!="omit" | omitted_project==focus)
omit <- subset(total,mode=="omit")
omit <- omit[order(omit$ST239_minus_ST22,omit$omitted_project),]
cb <- b$ST239_minus_ST22
cc <- scenarios$ST239_minus_ST22
cd <- omit$ST239_minus_ST22
stopifnot(nrow(tab)==qc$effect_rows,all(a[, "n"]==c(71,28)),sum(a[,"n"])==qc$reconciled_assemblies,
          identical(rownames(a),c("ST22","ST239")),all(a[,"median"]==unlist(qc$count_medians)),
          all(a[,"q1"]<a[,"median"] & a[,"median"]<a[,"q3"]),
          identical(b$frequency_class,c("cloud","shell","soft-core")),
          identical(scenarios$mode,c("assembly","equal_project","omit")),
          all(scenarios$n_ST22==c(71,71,10)),all(scenarios$n_ST239==c(28,28,26)),
          length(cd)==29,!anyDuplicated(omit$omitted_project),omit$omitted_project[1]==focus,
          cd[1]==cc[3],abs(sum(cb)-cc[1])<2e-9,
          all(abs(with(tab,mean_ST239-mean_ST22-ST239_minus_ST22))<2e-9),
          all(cb> -20 & cb<220),all(c(cc,cd)>190 & c(cc,cd)<260),
          all(a[,"q1"]>450 & a[,"q3"]<850))
check <- function(id,values) stopifnot(all(vapply(values,function(z)
  grepl(z,ledger[id,"observation"],fixed=TRUE),TRUE)))
check("AD-A3",sprintf("Medians %g and %g; IQRs %g–%g and %g–%g",
  a[1,"median"],a[2,"median"],a[1,"q1"],a[1,"q3"],a[2,"q1"],a[2,"q3"]))
check("AD-A1",sprintf("%+.9f",cc[1]))
check("AD-A2",sprintf("%+.9f",cb))
check("AD-B2",sprintf("%+.9f",c(cc[2:3],range(cd))))

# Same Arial, lineage colours and geometry in millimetres as Figure 1.
ink <- "#172635"
muted <- "#4B5D69"
guide <- "#DCE4E9"
series <- c("#174D78","#AD6344")
teal <- "#106961"
slate <- "#375670"
mm <- function(x) unit(x,"mm")
label <- function(x,y,text,size=9,face="plain",just="left",col=ink)
  grid.text(text,mm(x),mm(y),just=just,gp=gpar(fontfamily="Arial",fontsize=size,fontface=face,col=col))
line <- function(x,y,x1,y1,col=muted,lwd=.73,lty="solid")
  grid.segments(mm(x),mm(y),mm(x1),mm(y1),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
mark <- function(x,y,shape,fill,size=3)
  grid.points(mm(x),mm(y),pch=shape,size=mm(size),gp=gpar(fill=fill,col="white",lwd=.55))
signed <- function(v) sub("^-","−",sprintf("%+.2f",v))
axis_x <- function(x,limits,ticks,y) {
  line(x(ticks),y,x(ticks),y+34,"#E5EBEE",.62)
  line(x(limits[1]),y,x(limits[2]),y)
  line(x(ticks),y,x(ticks),y-1.1)
  label(x(ticks),y-4,ticks,8.3,just="centre",col=muted)
}
headrow <- function(x,y,letter,title,left,middle,right,mid) {
  label(x,y,letter,11.2,"bold")
  label(x+6.4,y,title,11.1,"bold")
  label(x,y-8,left,8.4,"bold",col=muted)
  label(mid,y-8,middle,8.4,"bold","centre",muted)
  label(x+74,y-8,right,8.4,"bold","right",muted)
  line(x,y-12,x+74,y-12,guide,.75)
}
draw <- function(path,device) {
  device(path,width=170,height=136,units="mm",res=600,background="white")
  on.exit(dev.off())
  headrow(4,130,"a","Accessory counts by lineage","Lineage","Median and Q1–Q3","Median",42)
  x <- function(v) 20+(v-450)*.11
  axis_x(x,c(450,850),seq(500,800,100),82)
  y <- c(108,92)
  label(4,y+2,rownames(a),9.3,"bold",col=series)
  label(4,y-2.5,paste("n =",a[,"n"]),8.5)
  line(x(a[,"q1"]),y,x(a[,"q3"]),y,series,1.65)
  for (q in c("q1","q3")) line(x(a[,q]),y-1.3,x(a[,q]),y+1.3,series,1.1)
  mark(x(a[,"median"]),y,c(21,23),series)
  label(78,y,a[,"median"],9.6,"bold","right",series)
  label(42,72,"Accessory gene clusters per assembly",9.3,just="centre")

  headrow(88,130,"b","Contributions to the mean difference","Pooled frequency",
          "ST239 − ST22","Difference",132)
  x <- function(v) 117+v*.145
  axis_x(x,c(-20,220),seq(0,200,50),82)
  y <- c(110,99,88)
  label(88,y,c("<15%","15–<95%","95–<99%"),9)
  line(x(0),82,x(0),116,muted,.85)
  barcol <- c(teal,teal,series[2])
  line(x(0),y,x(cb),y,barcol,15)
  label(162,y,signed(cb),9.3,"bold","right",barcol)
  label(125,72,"Mean contribution (clusters per assembly)",9.3,just="centre")

  headrow(4,61,"c","Weighting and project exclusion","Sampling rule",
          "ST239 − ST22","Difference",44)
  x <- function(v) 27+(v-190)*.48
  axis_x(x,c(190,260),seq(200,260,20),14)
  y <- c(42,31,20)
  label(4,y,c("Assembly\nweighted","Equal project\nweights","Exclude\nPRJNA722830"),8.65)
  cols <- c(teal,slate,teal)
  mark(x(cc),y,c(23,21,23),cols,3.5)
  label(78,y,signed(cc),9.3,"bold","right",cols)

  headrow(88,61,"d","Single-project omissions","Rank","ST239 − ST22","29 projects",124)
  x <- function(v) 99+(v-190)*.88
  axis_x(x,c(190,260),seq(200,260,20),14)
  y <- seq(16,47,length.out=length(cd))
  ix <- c(1,10,20,29)
  label(94,y[ix],ix,8.3,just="right",col=muted)
  line(x(cc[1]),14,x(cc[1]),48,teal,.9,"dashed")
  label(x(cc[1])-2,43,paste("Full archive",signed(cc[1])),8.5,"bold","right",teal)
  stopifnot(min(diff(y))>1.25*.75+.55*25.4/96)
  mark(x(cd[-1]),y[-1],21,slate,1.25)
  mark(x(cd[1]),y[1],23,teal,3.1)
  line(x(cd[1]),y[1]+2,x(cd[1]),22,muted,.65)
  label(x(cd[1]),25,paste("Omit",focus),8.4,"bold",col=teal)
  label(x(cd[1])+1,20.5,signed(cd[1]),8.5,"bold",col=teal)
  for (i in c(42,125)) label(i,4,"Mean difference (clusters per assembly)",9.3,just="centre")
}
stopifnot(dir.create(args[2]))
path <- file.path(args[2],"Fig3_Accessory_Counts.tiff")
draw(path,function(...) ragg::agg_tiff(...,compression="lzw"))
proof <- tempfile(fileext=".png")
draw(proof,ragg::agg_png)
img <- png::readPNG(proof,native=TRUE,info=TRUE)
stopifnot(all(abs(attr(img,"info")$dpi-600)<1),identical(hashes,sha()),
          all(abs(c(ncol(img),nrow(img))-c(170,136)*600/25.4)<1))
writeLines(c("Figure 3: summary display only. No confidence intervals or inferential tests.",
             paste(basename(files),"SHA256",hashes),fonts,
             sprintf("%d x %d at 600 dpi",ncol(img),nrow(img)),
             capture.output(print(a)),capture.output(print(rbind(b,scenarios,omit),digits=12)),
             capture.output(sessionInfo())),file.path(args[2],"R_session.txt"))
