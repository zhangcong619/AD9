# AD9  |  R source only  |  F6
# Local input directory: AD9_Stage6_6/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_6.zip
# Archive SHA-256: c64d519b99c038d1698eb70f6d6adec85fae1d06f25ac51a7465031bd577a96c
# Original R SHA-256: fed8b75137e625abdd4dbe044428135fc837c04c32aa3909dca11be23f1b3339
# Input files are external. Retain the complete, unmodified Inputs directory.
# Final table numbers S1-S66 are assigned only at export, after table construction.
# AD9 Stage 6.6   |   Frozen tables T1 to T8 and Figure S6   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_6.R", encoding="UTF-8")
#
# Base R only. No new models, selection, clustering, bandwidths or resampling.
# SHA-256 provenance and panel-to-file mapping are included in the inputs.
local({
  suppressPackageStartupMessages(library(grid))
  library(grDevices)
  library(stats)
  library(utils)
  # A new run directory is created every time, even within the same second.
  root <- Sys.getenv("AD9_ROOT","E:/AD9/")
  if (!dir.exists(root)) stop("Create E:/AD9/ or set AD9_ROOT to an existing project root.")
  root <- normalizePath(root, winslash="/", mustWork=TRUE)
  project <- file.path(root,"AD9_Stage6_6")
  fontname <- Sys.getenv("AD9_FONT","Arial")
  if (!all(capabilities(c("cairo","png","tiff")))) stop("Cairo, PNG and TIFF devices are needed.")
  path_new <- function(d) {
    if (!dir.exists(d) && !dir.create(d,recursive=TRUE)) stop("Cannot create ",d)
    d
  }
  run_dir <- function() {
    pre <- file.path(path_new(file.path(project,"Rebuild")),format(Sys.time(),"%Y%m%d_%H%M%S"))
    for(i in 0:999) {
      a <- if(i==0) pre else paste0(pre,"_",i)
      if (dir.create(a,showWarnings=FALSE)) return(a)
    }
    stop("No writable run folder.")
  }
  out <- run_dir()
  figs <- path_new(file.path(out,"Figures"))
  audit <- path_new(file.path(out,"Audit"))
  word <- path_new(file.path(out,"Word"))
  checks <- data.frame(check=character(),status=character())
  verify <- function(label,x) {
    if(!length(x) || !isTRUE(all(x))) stop("Source verification failed: ",label,call.=FALSE)
    checks <<- rbind(checks,data.frame(check=label,status="PASS"))
    invisible(TRUE)
  }
  close_to <- function(x,y,tol=1e-8) length(x)==length(y) && all(is.finite(x)) &&
     all(abs(x-y)<=tol)
  use_data <- function() {
    inp <- file.path(project,"Inputs")
    if (!dir.exists(inp)) stop("Missing frozen input directory: ",inp,call.=FALSE)
    index <- file.path(inp,"Index.csv")
    verify("Frozen file index",file.exists(index) && unname(tools::md5sum(index))==index_hash)
    ix <- read.csv(index,stringsAsFactors=FALSE,check.names=FALSE)
    p <- file.path(inp,ix$file)
    verify("Input count and availability",!anyDuplicated(ix$file) && all(file.exists(p)))
    verify("Input hashes",unname(tools::md5sum(p))==ix$md5)
    cat("Verified",length(p),"frozen files in",inp,"\n")
    file.copy(index,file.path(audit,"Verified_files.csv"))
    inp
  }


  # 2. Shared artwork system. Point coordinates start at the upper left.
  # Final plates are 180 x 170 mm. Cairo embeds the fonts in PDF.
  W <- 180*72/25.4
  H <- 170*72/25.4
  ink <- "#142F47"; grey <- "#3C566C"; rule <- "#CEDAE0"; light <- "#F0F5F7"
  teal <- "#007769"; sea <- "#00695E"; blue <- "#305F9A"; rust <- "#B63F23"
  violet <- "#754E88"; white <- "#FFFFFF"; mute <- "#92A5B3"
  groupcol <- c(blue,teal,violet)
  shade <- function(col,t) adjustcolor(col,alpha.f=t)
  tint <- function(col,t) colorRampPalette(c(white,col))(101)[round(t*100)+1]
  ux <- function(x)unit(x/W,"npc")
  uy <- function(y)unit(1-y/H,"npc")
  hh <- function(h)unit(h/H,"npc")
  tr <- function(x,lim,vs)vs[1]+diff(vs)*(x-lim[1])/diff(lim)
  pm <- function(x,digits=3)sub("^-","\u2212",sprintf(paste0("%+.",digits,"f"),x))
  dx <- function(x) sub("^-","\u2212",as.character(x))
  Tt <- function(x,y,lab,sz=7,col=ink,b=FALSE,al="left",it=FALSE,rot=0) {
    grid.text(as.character(lab),x=ux(x),y=uy(y),hjust=match(al,c("left","mid","right"))/2-.5,
              vjust=.5,rot=rot,gp=gpar(fontfamily=fontname,fontsize=sz,
                  fontface=1L+as.integer(b)+2L*as.integer(it),col=col,lineheight=1.02))
  }
  C <- function(x,y,lab,sz=7,col=ink,b=FALSE,it=FALSE,rot=0)
       Tt(x,y,lab,sz,col,b,"mid",it,rot)
  R <- function(x,y,lab,sz=7,col=ink,b=FALSE,it=FALSE)
       Tt(x,y,lab,sz,col,b,"right",it)
  L <- function(x1,y1,x2,y2,co=rule,lw=.67,lt=1)
    grid.segments(ux(x1),uy(y1),ux(x2),uy(y2),
      gp=gpar(col=co,lwd=lw,lty=lt,lineend="butt"))
  bar <- function(x,y,w,h,fill,border=NA,lw=.55)
      grid.rect(ux(x),uy(y),width=ux(w),height=hh(h),just=c("left","top"),
                gp=gpar(fill=fill,col=border,lwd=lw))
  pt <- function(x,y,r=1.7,fill=teal,co=NA,lw=.65)
      grid.circle(ux(x),uy(y),r=ux(r),gp=gpar(col=co,fill=fill,lwd=lw))
  pl <- function(x,y,co=ink,lw=1,lt=1)
      grid.lines(ux(x),uy(y),gp=gpar(col=co,lwd=lw,lineend="round",lty=lt,linejoin="round"))
  poly <- function(x,y,fill,bor=NA,lw=.5)
      grid.polygon(ux(x),uy(y),gp=gpar(fill=fill,col=bor,lwd=lw,linejoin="round"))
  dia <- function(x,y,r,cl) poly(x+c(-1,0,1,0)*r,y+c(0,-1,0,1)*r,cl)
  titlep <- function(x,y,l,s,sz=8.85) {
    Tt(x,y-.6,l,11.7,sea,TRUE)
    Tt(x+11.2,y,s,sz,ink,TRUE)
  }
  preview <- function(fun,name,dpi=195){
    png(file.path(root,name),width=180,height=170,units="mm",res=dpi,type="cairo",bg=white)
    on.exit(dev.off())
    grid.newpage()
    fun()
  }

  colors <- c(blue,violet)

  # S6. Plot only recorded values. No random jitter, inferred pairs or refits.
  rd <- function(id){
    dd <- read.csv(file.path(inp,paste0(id,".csv")),stringsAsFactors=FALSE,
       fileEncoding="UTF-8",check.names=FALSE,na.strings=c("NA",""), 
       colClasses=if(startsWith(id,"M")) "character" else NA)
    dd
  }
  one <- function(d,...){
    args <- list(...)
    for (k in names(args)) d <- d[which(d[[k]]==args[[k]]),,drop=FALSE]
    stopifnot(nrow(d)==1L)
    d
  }
  gnames <- c("KYNU","HAAO","KMO","AFMID","QPRT")
  co <- c("Fresh","Frozen","DLPFC","MTG")
  pop <- c("FreshMG","PsychAD","DLPFC","MTG")
  study <- c("GSE205803","GSE165306")
  sorting <- function(){
    titlep(4,9,"a","Haao by age and sorting gate",9.1)
    pt(167,9,2.2,white,blue,1.05);Tt(172,9,"Negative",6.9,blue,TRUE)
    dia(211,9,2.6,rust);Tt(216,9,"Positive",6.9,rust,TRUE)
    d <- rd("A06_Sort");u <- rd("A06_15")
    for(i in 1:2){
      b <- (i-1)*123
      C(65+b,24,paste0(study[i],"   ·   ",c("Aβ42","XO4")[i]),7.24,ink,TRUE)
      C(65+b,35,c("2 h ex vivo   ·   TPM","5xFAD   ·   TMM CPM")[i],6.89,grey)
      k <- c(16,40)[i]
      yy <- function(v) 99-55*v/k
      yt <- (0:2)*k/2
      L(b+22,yy(yt),b+120,yy(yt),rule,.62)
      R(b+18,yy(yt),yt,6.55,grey)
      for(j in 1:2){
        z0 <- (i-1)*2+j
        ag <- c("Young","Old","M4","M6")[z0]
        mid <- b+c(45,97)[j]
        um <- one(u,study=study[i],level="stratum",label=ag)
        for(m in 1:2){
          x <- mid+c(-10.6,10.6)[m]
          h <- d$HAAO[d$study==study[i]&d$age==ag&d$group==c("neg","pos")[m]]
          x0 <- x-2.8+seq(-6.65,6.65,length.out=length(h))
          for(a in seq_along(h))if(m==1)pt(x0[a],yy(h[a]),1.67,white,blue,1)else dia(x0[a],yy(h[a]),2.12,rust)
          v <- c(um$negative,um$positive)[m]
          L(x+5.9,yy(v),x+11.3,yy(v),white,2.35)
          L(x+5.9,yy(v),x+11.3,yy(v),ink,1.55)
        }
        C(mid,107,paste(c(2,18,4,6)[z0],"mo"),6.85,ink,TRUE)
        C(mid,117,paste0(um$n0,"− / ",um$n1,"+"),6.82,grey)
      }
      bds <- one(rd("A06_16"),study=study[i])
      L(5+b,124,120+b,124)
      C(63+b,132,paste0(format(bds$assignments,big.mark=",")," possible pairings"),6.63,grey)
      C(63+b,143,paste0(bds$min_positive,"–",bds$max_positive," of ",bds$pairs," pairs higher in +"),7,if(i==1)blue else rust,TRUE)
    }
    L(126,19,126,148)
    L(43,155,55,155,ink,1.55);Tt(60,155,"Median",6.8,grey)
    C(160,155,"One symbol per library",6.78,grey)
  }
  exposure <- function(){
    titlep(259,9,"b","Acute exposure and plaque proximity",9.05)
    z <- rd("A06_01");u <- rd("A06_03")
    L(380,19,380,158)
    C(318,24,"GSE216999   ·   grafts",7.32,ink,TRUE)
    C(318,35,"6 h   ·   HAAO (TMM CPM)",6.85,grey)
    C(444,24,"GSE205048   ·   APP/PS1",7.16,ink,TRUE)
    C(444,35,"Paired sites   ·   Haao (FPKM)",6.85,grey)
    # Each line on the left spans a stratum of three different hosts.
    xx <- function(a) tr(a,c(3.5,14),c(291,374))
    vv <- c(4,8,12)
    L(xx(vv),43,xx(vv),114,rule,.6)
    C(xx(vv),120,vv,6.6,grey)
    a <- u[u$analysis=="Acute",]
    for(j in 1:6){
      y <- 48+(j-1)*12.25
      e <- z[z$block==a$block[j],]
      v <- e$HAAO[e$w==1];v0 <- e$HAAO[e$w==0]
      Tt(259,y,paste0(rep(c("A","C"),each=3)[j],"  ε",c(2,3,4)[(j-1)%%3+1],"/ε",c(2,3,4)[(j-1)%%3+1]),6.65,grey)
      L(xx(min(v)),y,xx(v0),y,mute,.92)
      pt(xx(v0),y,2.07,white,blue,1.1)
      for(i in 1:2)dia(xx(v[i]),y+c(-1.55,1.55)[i],2.05,rust)
    }
    pt(264,132,2.05,white,blue,1.2);Tt(269,132,"Scrambled",6.64,blue,TRUE)
    dia(319,132,2.22,rust);Tt(324,132,"Aβ oligomers",6.65,rust,TRUE)
    x2<-function(v)tr(v,c(0,32),c(413,503))
    vv<-c(0,10,20,30)
    L(x2(vv),43,x2(vv),114,rule,.6)
    C(x2(vv),120,vv,6.6,grey)
    a <- u[u$analysis=="Proximity",];a<-a[order(as.numeric(a$age),a$block),]
    for(j in 1:8){
      y <- 46+8.6*(j-1)+if(j>4)3 else 0
      l <- x2(a$mean0[j]);h <- x2(a$mean1[j])
      L(l,y,h,y,"#78B2A9",1.69);pt(l,y,2,white,blue,1)
      dia(h,y,2.28,teal)
    }
    L(386,77.7,505,77.7);Tt(385,59,"8 mo",6.62,grey,TRUE);Tt(385,96,"12 mo",6.62,grey,TRUE)
    pt(404,132,2.05,white,blue,1.2);Tt(409,132,"Distant",6.74,blue,TRUE)
    dia(455,132,2.39,teal);Tt(460,132,"Near",6.74,sea,TRUE)
    C(318,144,"Lower in 6 of 6 strata",7.14,ink,TRUE)
    C(444,144,"Higher in 8 of 8 mice",7.14,ink,TRUE)
    for(i in 1:2){
      w<-one(rd("A06_02"),analysis=c("Acute","Proximity")[i])
      C(c(318,444)[i],155,sprintf("BH q = %.4f",w$q),6.94,sea,TRUE)
    }
  }
  corr <- function(){
    titlep(4,177,"c","Gene–program correlations in AD",9)
    g <- rd("A12_18"); xs <- c(71,119,180,228)
    C(95,191,"FreshMG   ·   47 donors",7.04,blue,TRUE)
    C(204,191,"PsychAD   ·   141 donors",7.04,violet,TRUE)
    L(47,197,143,197,blue,1.28);L(156,197,252,197,violet,1.28)
    Tt(4,205,"Partial r",6.95,grey,TRUE)
    C(xs,205,rep(c("Recognition","Lysosome"),2),6.78,grey,TRUE)
    for(j in 1:5){
      y<-219+(j-1)*14
      Tt(4,y,gnames[j],7.15,ink,TRUE,"left",TRUE)
      for(k in 1:4){
        a<-one(g,gene=gnames[j],cohort=co[(k+1)%/%2],program=c("Recognition","Lysosome")[(k-1)%%2+1])
        v<-a$rho
        bg<-tint(if(v<0) blue else rust,min(1,abs(v)/.35))
        bar(xs[k]-23.5,y-6.6,47,13.1,bg)
        C(xs[k],y,pm(v),7.03,if(abs(v)>.21)white else ink,FALSE)
      }
    }
    for(i in 0:69)bar(5+i*1.25,291,1.4,5,tint(if(i<35)blue else rust,abs(i-34.5)/34.5))
    C(c(11,49,90),303,c("−0.35","0","+0.35"),6.36,grey)
    R(250,294,"20 tests   ·   min BH q = 0.358",7.02,sea,TRUE)
    R(250,304,"ADAM minus Homeo",6.62,grey)
  }
  reference <- function(){
    titlep(262,177,"d","Reference program and ΔB",9)
    s <- rd("A14_12");x<-function(v)tr(v,c(-.5,.5),c(324,438))
    Tt(262,192,"Sample",6.86,grey,TRUE)
    C(381,192,"Partial r  [95% CI]",6.9,grey,TRUE)
    C(457,192,"r",6.92,grey,TRUE,TRUE);R(505,192,"BH q",6.84,grey,TRUE)
    L(x(c(-.5,0,.5)),200,x(c(-.5,0,.5)),266,rule,.62)
    L(x(0),200,x(0),266,grey,.79,2)
    for(i in 1:4){
      a<-one(s,cohort=co[i]);y<-208+(i-1)*16.3
      if(i>2)y<-y+3.4
      col<-c(blue,violet,teal,teal)[i]
      Tt(262,y,pop[i],7.14,col,TRUE);R(319,y,a$n,6.67,grey)
      L(x(a$lo),y,x(a$hi),y,col,1.48)
      L(x(c(a$lo,a$hi)),y-2.5,x(c(a$lo,a$hi)),y+2.5,col,1)
      pt(x(a$beta),y,2.83,col,white,.85)
      C(457,y,pm(a$beta),6.88,ink,TRUE); R(505,y,sprintf("%.3f",a$q),6.83,grey)
    }
    R(319,192,"n",6.7,grey,TRUE,TRUE)
    L(262,234,505,234,rule,.62)
    C(x(c(-.5,0,.5)),274,c("−0.5","0","+0.5"),6.6,grey)
    Tt(262,288,"FreshMG and PsychAD",6.77,ink,TRUE)
    R(505,288,"ADAM − Homeo",6.74,grey)
    Tt(262,301,"SEA-AD   ·   high ADNC",6.77,ink,TRUE)
    R(505,301,"Micro-PVM_3-SEAAD − Micro-PVM_2",6.51,grey)
  }
  uptake <- function(){
    titlep(4,325,"e","Donor weighting in the uptake assay",9.07)
    Tt(4,339,"165 donors   ·   219 line–pool records",7.06,grey,TRUE)
    z<-rd("A14_49")
    fx<-function(v)tr(v,c(-1.1,1.1),c(34,238))
    fy<-function(v)tr(v,c(-2.4,4),c(440,352))
    tt<-c(-2,0,2,4)
    L(34,fy(tt),238,fy(tt),rule,.63)
    L(fx(-1:1),352,fx(-1:1),440,rule,.63)
    L(fx(0),352,fx(0),440,mute,.8,2);L(34,fy(0),238,fy(0),mute,.8,2)
    R(27,fy(tt),dx(tt),6.71,grey)
    C(8,396,"Uptake residual",7.14,grey,TRUE,rot=90)
    C(fx(-1:1),447,dx(-1:1),6.73,grey)
    C(136,457,"B residual",7.05,grey,TRUE)
    L(fx(z$x),346,fx(z$x),350,shade(blue,.38),.55)
    L(240,fy(z$y),244,fy(z$y),shade(blue,.38),.55)
    i<-order(-z$weight)
    pt(fx(z$x[i]),fy(z$y[i]),2.04*sqrt(z$weight[i]),shade(teal,.54),shade(ink,.58),.34)
    Tt(4,471,"Record weight",6.96,grey,TRUE)
    for(k in 1:4){
      x<-c(82,121,166,212)[k];w<-c(1,1/2,1/4,1/14)[k]
      pt(x,471,2.04*sqrt(w),teal,ink,.34)
      Tt(x+5,471,c("1","1/2","1/4","1/14")[k],6.77,grey)
    }
  }
  sens <- function(){
    titlep(261,325,"f","Sensitivity of neuronal material uptake",8.97)
    a<-rd("A14_47");a<-a[a$phenotype=="Phag",]
    Tt(261,339,"Model change",6.88,grey,TRUE)
    C(400,339,"Standardized β",6.88,grey,TRUE)
    R(469,339,"β",6.94,grey,TRUE);R(505,339,"BH q",6.86,grey,TRUE)
    x<-function(v) tr(v,c(-.25,1),c(351,446))
    L(x(c(0,.5,1)),347,x(c(0,.5,1)),442,rule,.6)
    L(x(0),347,x(0),442,grey,.96)
    lab<-c("Equal record weights","Omit line abundance","Depth and cell count","Rank both variables","Add three programs","Pseudocount 0.1","Pseudocount 5","Equal log weights")
    stopifnot(identical(a$predictor,c(rep("B",5),"B01","B5","Beq")),identical(a$model[1:5],c("equal_records","no_abundance","depth","rank","programs")))
    for(i in 1:8){
      yy<-351+(i-1)*12+if(i>5)3.5 else 0
      if(i==6)L(261,407,505,407)
      cl<-if(i>5)violet else blue
      Tt(261,yy,lab[i],6.79,if(i==8)violet else ink,i==8)
      bar(x(0),yy-2.85,x(a$beta[i])-x(0),5.7,tint(cl,.74))
      L(x(a$beta[i]),yy-3.5,x(a$beta[i]),yy+3.5,cl,1)
      R(469,yy,pm(a$beta[i]),6.72,ink,TRUE)
      R(505,yy,if(i==8)sprintf("%.5f",a$q[i])else sprintf("%.3f",a$q[i]),6.79,if(i==8)violet else grey,i==8)
    }
    C(x(c(0,.5,1)),448,c("0","0.5","1"),6.54,grey)
    Tt(261,460,"QPRT share of HAAO + QPRT",6.77,ink,TRUE)
    u <- one(rd("A14_57"),phenotype="Phag")
    R(505,460,sprintf("Median %.1f%%   ·   IQR %.1f–%.1f%%",100*u$median,100*u$lower,100*u$upper),6.69,grey)
    Tt(261,472,"Equal log weights after extended adjustment",6.75,grey)
    m <- one(rd("A14_53"),phenotype="Phag",predictor="Beq",model="joint")
    R(505,472,sprintf("BH q = %.3f",m$q),6.82,violet,TRUE)
  }
  facets<-list(S6a=sorting,S6b=exposure,S6c=corr,S6d=reference,S6e=uptake,S6f=sens)
  figS6<-function(){
    for(fun in facets)fun()
    L(4,c(164,312),506,c(164,312),rule,.85)
    L(c(253,256,253),c(4,170,318),c(253,256,253),c(159,307,477),rule,.84)
  }


  export_plate <- function(name,fun,ext) {
    fn <- file.path(figs,paste0(name,switch(ext,png="_300dpi.png",tiff="_600dpi.tiff",pdf=".pdf",svg=".svg")))
    cat("Drawing",basename(fn),"\n")
    switch(ext,
       pdf = cairo_pdf(fn,width=W/72,height=H/72,family=fontname,bg=white,fallback_resolution=600),
       svg = svg(fn,width=W/72,height=H/72,family=fontname,bg=white,onefile=TRUE),
       png = png(fn,width=round(W/72*300),height=round(H/72*300),res=300,type="cairo",bg=white),
       tiff = tiff(fn,width=round(W/72*600),height=round(H/72*600),res=600,
                         type="cairo",compression="lzw",bg=white))
    tryCatch({
       grid.newpage()
       fun()
    },finally=dev.off())
    verify(paste("Rendered",basename(fn)),file.exists(fn) && file.size(fn)>10000)
  }
  panel_exports <- function(){
    target <- path_new(file.path(out,"Panels"))
    ps <- facets
    origin <- data.frame(panel=names(ps),left=c(0,255,0,258,0,256),
             top=c(0,0,166,166,314,314),width=c(252,256,255,253,252,255),height=c(163,163,145,145,168,168))
    for(i in seq_len(nrow(origin))){
      a <- origin[i,]
      path <- file.path(target,paste0("Fig",a$panel,".pdf"))
      cairo_pdf(path,width=a$width/72,height=a$height/72,family=fontname,bg=white,fallback_resolution=600)
      tryCatch({
        grid.newpage()
        pushViewport(viewport(x=unit(-a$left/72,"inches"),y=unit(1,"npc")+unit(a$top/72,"inches"),
                      just=c("left","top"),width=unit(W/72,"inches"),height=unit(H/72,"inches")))
        ps[[i]]()
        popViewport()
      },finally=dev.off())
      verify(paste("Individual PDF",a$panel),file.exists(path)&&file.size(path)>3000)
    }
    write.csv(origin,file.path(audit,"Panel_boxes_pt.csv"),row.names=FALSE)
  }


  # Word and tidy CSV views. Each heading names its electronic source(s).
  split_pipe <- function(x) strsplit(x,"|",fixed=TRUE)[[1L]]
  supers <- function(s) chartr("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹",s)
  nice <- function(x){
    x <- as.character(x)
    x[is.na(x)] <- "—"
    x <- gsub("\u2009× 10"," × 10",x,fixed=TRUE)
    a <- regexpr("\\^-?[0-9]+",x)
    regmatches(x,a) <- supers(substring(regmatches(x,a),2L))
    x
  }
  prob <- function(x) vapply(x,function(z){
    if(is.na(z))return("—")
    if(z==0)return("0")
    if(z<.001){
      a <- strsplit(sprintf("%.2e",z),"e")[[1L]]
      return(paste0(a[1]," × 10",supers(as.character(as.integer(a[2])))))
    }
    sprintf("%.3g",z)
  },character(1L),USE.NAMES=FALSE)
  span <- function(m,lo,hi,d=3)paste0(pm(m,d)," [",pm(lo,d),", ",pm(hi,d),"]")
  interval <- function(d,k=3)span(d$beta,d$lo,d$hi,k)
  prep <- function(x){
    x[x=="Sun"] <- "ROSMAP"
    x[x=="Fresh"] <- "FreshMG"
    x[x=="Frozen"] <- "PsychAD"
    x[x=="SEA"] <- "SEA-AD"
    x
  }
  diagnosis_tag <- function(x)ifelse(x=="normal","Control","AD")
  build_tables <- function(){
    tbdir <- path_new(file.path(out,"Tables"))
    L <- data.frame(); pg <- ""; j <- 0; cells <- character()
    add <- function(type,code,title,source="",widths="",left=1L) {
      L<<-rbind(L,data.frame(type=type,page=pg,code=code,title=title,source=source,widths=widths,left=left))
    }
    page <- function(id,title,intro){
      j<<-0L; pg<<-id
      add("page",id,title,intro)
    }
    note <- function(x)add("note","",x)
    tab <- function(title,src,headers,values,weights,left=1L) {
      j<<-j+1L
      key <- paste0(pg,".",j)
      m <- as.matrix(values)
      stopifnot(nrow(m)>0L,length(weights)==ncol(m))
      labs <- if(length(headers)==1L)split_pipe(headers) else headers
      stopifnot(length(labs)==ncol(m))
      m <- matrix(nice(m),nrow=nrow(m),dimnames=list(NULL,nice(labs)))
      cells<<-c(cells,colnames(m),as.vector(t(m)))
      write.table(m,file.path(tbdir,paste0(key,".csv")),sep=",",na="—",row.names=FALSE,
                  fileEncoding="UTF-8",qmethod="double")
      add("table",key,title,src,paste(weights,collapse=" "),left)
    }
    manuscript <- function(title,id,widths,left=1L){
      z <- rd(id)
      tab(title,id,names(z),z,widths,left)
    }
    page("T1a","Donor eligibility and state assignment","ROSMAP prefrontal cortex  /  Figure 1 and Figure S1")
    v <- rd("R01_Figure1f_donors")
    verify("ROSMAP donor counts",v$total==c(423,378,113,18) & v$total==v$nonAD+v$earlyAD+v$lateAD)
    tab("Donors meeting each nucleus threshold","R01_Figure1f_donors","Donor set|nonAD|earlyAD|lateAD|Total",
        cbind(c("All donors","≥20 nuclei overall","≥20 per state","≥50 per state"),v[2:5]),c(41,15,15,15,14))
    note("Paired donors met the threshold in both MG0 and MG2. Each row describes a subset of the preceding row. Diagnosis groups follow the original ROSMAP classification.")
    v <- rd("R04_FigureS4b_pooled_performance")
    y <- rd("R01_FigureS1a_within_state_percent")
    y <- y[match(v$label,y$state),]
    verify("Reference nuclei and held-out assignments",sum(v$n)==66594 && sum(v$predicted)==66594 && !anyNA(y$state))
    tab("Reference states, leading clusters and held-out predictions","R01_FigureS1a_within_state_percent / R04_FigureS4b_pooled_performance",
        "State|Nuclei|Cluster|Share (%)|Predicted|Precision|Recall|F1",
        cbind(v$label,v$n,y$leading_cluster,sprintf("%.1f",y$leading_percent),v$predicted,sprintf("%.3f",v$precision),sprintf("%.3f",v$recall),sprintf("%.3f",v$F1)),c(11,12,11,13,15,14,12,12))
    note("The leading cluster contains the largest share of nuclei in a reference state at Leiden resolution 1.0. The adjusted Rand index was 0.289. Held-out predictions matched 47,390 of 66,594 reference labels (71.2%). Precision uses predicted counts as its denominator. Recall uses reference counts.")
    page("T1b","Transcript coverage and label crosswalk","Gene eligibility and marker-based state definitions  /  Figures 1 and 3")
    manuscript("ROSMAP libraries at the expression cutoff and with any detected transcript","M1_01",c(15,22,19,19,25))
    note("The first count meets the expression cutoff. The second has nonzero expression. Eligibility required at least 47 libraries overall or 16 in each state. Eighteen of 50 genes qualified in both states. No paired QPRT library met the cutoff.")
    a <- rd("A01_10")
    a <- subset(a,(scope=="SEA" & assay=="10Xv3.1" & region%in%c("DFC","MEC","MTG")) | scope=="MSSM_clean")
    a$site <- ifelse(a$scope=="SEA",a$region,"MSSM")
    sites <- c("MEC","DFC","MTG","MSSM")
    g <- c("KYNU","HAAO","KMO","AFMID","QPRT")
    z <- t(sapply(sites,function(s)vapply(g,function(h)one(a,site=s,gene=h)$both_above,numeric(1L))))
    ns <- vapply(sites,function(s)one(a,site=s,gene="KYNU")$n,numeric(1L))
    verify("Mapped paired library denominators",ns==c(36,34,30,104))
    tab("Donors meeting both mapped-state expression cutoffs","A01_10",c("Source","n",g),
        cbind(c(paste("SEA-AD",sites[1:3]),"MSSM"),ns,z),c(24,9,13,13,13,14,14))
    note("Each denominator requires ≥20 nuclei per mapped state. The same SEA-AD donor may contribute to multiple regions. The electronic table includes the other regions and assays.")
    manuscript("Counts by published label and marker assignment across diagnoses","M3_05",c(22,15,14,13,21,15),2)
    note("Reactive markers were GPNMB, LPL, APOE, ITGAX and SPP1. Homeostatic markers were P2RY12, TMEM119, GPR34, SALL1 and OLFML3. Ties remained unassigned. The marker lists exclude HAAO, QPRT and NAMPT.")
    page("T2a","All-state score contrasts in ROSMAP","Late AD compared with non-AD donors  /  Figure 1 and Figure S2")
    v <- rd("R02_Figure2b_PFC")
    tab("Primary scores and their components","R02_Figure2b_PFC","Score|n|Estimate [95% CI]|P|BH q",
      cbind(v$term,v$n,interval(v),prob(v$p),prob(v$q)),c(15,10,42,16,17))
    note("M3 combines KYNU and HAAO. M4 represents QPRT and M1 represents NAMPT. D34 = M3 − M4 and D14 = M1 − M4. Scores use the nonAD reference scale (194 donors). The primary four-test family includes the inestimable paired I34 and I14 contrasts. Components form a separate family.")
    v <- rd("R02_FigureS2a_specifications")
    tab("Sensitivity to eligibility criteria and model specification","R02_FigureS2a_specifications",
        "Specification|Score|n|Estimate [95% HC3 CI]|P",cbind(gsub("_"," ",v$analysis),v$term,v$n,interval(v),prob(v$p)),c(25,14,9,39,13),2)
    v <- rd("R02_FigureS2b_resampling")
    tab("Donor bootstrap and single-donor deletions","R02_FigureS2b_resampling","Score|Draws|Median [central 95%]|Deletion minimum|Deletion maximum",
        cbind(v$term,v$resamples,span(v$boot_median,v$boot_lo,v$boot_hi),pm(v$loo_min),pm(v$loo_max)),c(10,11,36,21,22))
    note("MIN20 and MIN50 denote the minimum total nucleus count. PMI denotes postmortem interval. The deletion limits give the range of point estimates after omitting one donor at a time.")
    page("T2b","Paired brain regions and diagnosis","Regional contrasts in GSE148822 and GSE160936  /  Figure S2")
    v <- rd("R02_FigureS2d_age")
    tab("Age and sex in donors with both regions","R02_FigureS2d_age","Series|Regions|Group|n|Female|Age, median [range]",
       cbind(v$accession,paste(v$region1,v$region2,sep=" / "),v$group,v$donors,v$female,sprintf("%s [%s, %s]",v$age_median,v$age_min,v$age_max)),c(19,17,16,8,12,28),3)
    manuscript("AD minus control estimates before and after adjustment for age and sex","M2_01",c(14,9,24,9,9,25,10),2)
    note("Regional differences compare the two regions within each donor before the group contrast. BH correction covers 12 primary tests. The groups’ age ranges overlapped only at age 73 in GSE148822 and from 73 to 87 years in GSE160936.")
    v <- rd("R02_FigureS2g_rank_statistics")
    tab("Exploratory pathology ranks in the 12-donor series","R02_FigureS2g_rank_statistics",
       "Score|Pathology|n|Pooled ρ|Within-group r|Within P|Within q",cbind(v$score,sub("Abeta","Aβ",v$pathology),v$n,pm(v$pooled_rho),pm(v$within_rank_r),prob(v$p_within),prob(v$q_within)),c(12,17,8,15,18,15,15),2)
    note("Pooled and within-group rank statistics address different questions. The last two columns refer to the within-group analysis only.")
    page("T3a","Paired expression in MG2 and MG0","ROSMAP  /  113 donors  /  Figures 1 and 3")
    v <- rd("R03_Figure3a_all18")
    verify("All 18 paired tests",nrow(v)==18 & v$positive+v$negative+v$ties==113)
    tab("MG2 minus MG0 differences across all eligible genes","R03_Figure3a_all18",
       "Gene|Higher|Lower|Ties|Median [IQR]|P|BH 18|BH 50",
       cbind(v$gene,v$positive,v$negative,v$ties,span(v$median,v$Q1,v$Q3),prob(v$p),prob(v$BH18),prob(v$BH50)),c(13,8,8,6,27,13,13,13))
    note("Differences are in log₂ counts per million (CPM). Higher and lower refer to MG2. Two-sided sign tests exclude ties. The last two columns report BH q values for the eligible genes and the original panel, respectively. The 32 untested genes entered the latter correction at P = 1.")
    v <- subset(rd("R03_27_equal_nuclei_summary"),metric=="median")
    tab("Equal-yield sampling of 20 nuclei per donor per state","R03_27_equal_nuclei_summary","Gene|Valid draws|Median Δ [central 95%]|Positive medians (%)",
        cbind(v$gene,v$valid,span(v$median,v$pct025,v$pct975),sprintf("%.1f",100*v$fraction_gt_zero)),c(16,16,41,27))
    note("Each draw yields one median across donors. The central 95% describes variation across draws at fixed nuclear yield. It does not quantify sampling uncertainty across donors.")
    page("T3b","Donor selection and reassignment","ROSMAP  /  Figure S3")
    v <- subset(rd("R03_FigureS3a_selection"),stratum=="All")
    tab("Characteristics of eligible and other donors","R03_FigureS3a_selection","Variable|Paired (113)|Other (265)|Standardized difference",
       cbind(c("Age","Male fraction","Postmortem interval","Nuclei","Effective depth","Batches")[match(v$variable,c("age","male","pmi","nuclei","eff","n_batches"))],sprintf("%.3f",v$mean_in),sprintf("%.3f",v$mean_out),pm(v$SMD,2)),c(28,19,19,34))
    v <- rd("R03_FigureS3b_eligibility")
    verify("Shared donors",sum(v$kept)==52 && sum(v$orig)==113 && sum(v$oof)==57)
    tab("Eligibility after fivefold state reassignment","R03_FigureS3b_eligibility","Group|Original|Reassigned|Shared|Lost|New",v,c(21,16,19,16,14,14))
    v <- rd("R03_FigureS3c_reassignment")
    tab("Direction of paired differences in the 52 shared donors","R03_FigureS3c_reassignment",
        "Gene|Original Δ|Reassigned Δ|+ to +|+ to −|− to +|− to −|Same sign",cbind(v$gene,pm(v$published_common_median),pm(v$remap_median),v$both_positive,v$original_positive_only,v$reassigned_positive_only,v$both_negative,v$same_sign),c(14,15,18,10,10,10,10,13))
    manuscript("Adjusted lateAD minus nonAD difference in mean Δ","M3_01",c(26,10,32,32))
    note("The shared-donor estimates are medians in log₂ CPM. The models below the sign counts use the indicated eligible sample and HC3 intervals. Each interval includes zero.")



    page("T4a","Paired metabolic contrasts in AD","Published ADAM and Homeo labels  /  Figure 2")
    manuscript("Mean ADAM minus Homeo differences with 95% intervals","M2_02",c(14,29,14,29,14))
    note("Gene expression and D use CPM. B uses log₂ units. The five kynurenine genes form a ten-test family across preparations. Their intervals use 5,000 donor bootstrap draws. The three follow-up measures retain their own correction family. FreshMG and PsychAD are preparations from the same atlas.")
    manuscript("Joint directions and the number of donors meeting each rule","M2_03",c(16,11,13,12,23,13,12),2)
    note("Both rules require higher NAMPT. The mean rule requires lower D and the strict rule requires lower HAAO and lower QPRT. Holm P tests the joint direction of group means. BH q refers to Fisher tests of donor-level co-occurrence given the observed margins. The strict pattern exceeded expectation in FreshMG and fell below expectation in PsychAD.")
    v <- rd("A13_16")
    tab("Association between ΔNAMPT and each indicated contrast","A13_16","Source|Target|n|Rank ρ|Partial r [95% CI]|P|BH q",
       cbind(prep(v$cohort),v$gene,v$n,pm(v$rho),interval(v),prob(v$p),prob(v$q)),c(16,12,8,11,30,12,11),2)
    note("Each association compares paired differences across donors. The signs of two group means alone do not establish a donor-level correlation.")
    page("T4b","Thresholds and transcript detection","Donors with AD  /  Figure S4")
    manuscript("Mean paired expression differences at three eligibility thresholds","M4_07",c(18,13,11,9,33,16),2)
    note("The cutoff is the minimum number of cells or nuclei in each state. Differences are ADAM minus Homeo in CPM. Intervals here use paired t statistics. Table T4a reports donor bootstrap intervals for these genes at the primary cutoff. Eligibility changes with the cutoff. At 50 nuclei per state, the PsychAD estimate for QPRT rests on 25 donors.")
    manuscript("Mean percentage of cells or nuclei with detectable transcript","M4_08",c(17,13,12,12,30,16),2)
    note("The difference is in percentage points at the primary cutoff of 20 per state. The unit of analysis is the donor (FreshMG, 47 donors and PsychAD, 141 donors). Detection frequency and pseudobulk expression measure different aspects of the data.")
    page("T4c","Sensitivity to state definitions and depth","Within-source contrasts  /  Figure 3 and Figure S4")
    manuscript("Change in mean ΔD among donors eligible under both definitions","M3_02",c(23,7,13,11,32,14))
    note("Change is the marker-defined contrast minus the published contrast in CPM, calculated before rounding. The BH family contains 60 tests. SEA-AD rows include donors with high AD neuropathologic change (ADNC).")
    manuscript("Reactive minus homeostatic estimates in all eligible marker-defined pairs","M3_03",c(14,29,14,29,14))
    v <- rd("A13_52")
    u <- subset(v,test=="D vs S"); w <- subset(v,test=="H and Q vs S")
    verify("Depth matching hypothesis keys",u$cohort==w$cohort & u$n==w$n)
    tab("Depth-matched differences under the published labels","A13_52","Source|n|HAAO|QPRT|D|NAMPT|Mean P|Strict P",
       cbind(prep(u$cohort),u$n,pm(u$HAAO,2),pm(u$QPRT,2),pm(u$D,2),pm(u$S,2),prob(u$Holm),prob(w$Holm)),c(15,7,12,12,10,13,15,16))
    note("Shared bins span 0.5 log₂ total counts. The smaller group size in each bin determines its weight. Total weight must reach 10. The two P columns use Holm correction over eight tests.")
    v <- rd("A13_50")
    h <- v[v$gene=="HAAO",]
    trip <- function(gene){
      u <- v[v$gene==gene,]
      stopifnot(all(h$cohort==u$cohort & h$diagnosis==u$diagnosis))
      paste(u$zero_T,u$zero_H,u$zero_both,sep=" / ")
    }
    tab("Zero counts in paired libraries by gene","A13_50","Source|Group|n|HAAO|QPRT|NAMPT",
       cbind(prep(h$cohort),diagnosis_tag(h$diagnosis),h$n,trip("HAAO"),trip("QPRT"),trip("NAMPT")),c(20,14,9,19,19,19),2)
    note("Each triplet gives the number of donors with zero counts in ADAM, in Homeo and in both. The first two counts include donors with two zero libraries.")
    page("T4d","External state comparisons","AD or high ADNC  /  Figures 3 and S4")
    manuscript("Mean paired differences in CPM under the available label definitions","M3_06",c(25,14,7,14,14,11,15),2)
    note("The final five rows have fewer than ten eligible donors and are descriptive. Regions, state definitions and repeated uses of the same study do not constitute independent replications.")
    manuscript("Raw and Holm-adjusted P values for the two joint rules","M3_04",c(23,13,7,13,13,16,15),2)
    note("The main family contains ten testable hypotheses. The DLPFC marker-based mean rule gave P = 0.00917 before correction. Holm P was 0.0367 for four SEA-AD marker tests, 0.0917 for ten testable hypotheses and 0.183 for all 20 candidates. No comparison met the 0.05 threshold in the ten-test family.")
    manuscript("Marker-defined differences in B in external samples","M4_01",c(25,18,8,32,17),2)
    note("ΔB is the within-donor difference in log₂ units. A higher B does not require both HAAO and QPRT to be lower.")
    page("T4e","Mapped states and the KYNU contrast","MG2 minus MG0 in log₂ CPM  /  Figure 3")
    fields <- c("set","gene","n","lower","higher","ties","median","med_lo","med_hi","p")
    v <- do.call(rbind,lapply(c("A02_06","A02_05","A02_07","A02_10"),function(id)rd(id)[,fields]))
    v <- subset(v,gene%in%c("KYNU","NAMPT"))
    tab("Paired differences using original or mapped labels","A02_05 / 06 / 07 / 10",
       "Source|Gene|n|Lower|Higher|Ties|Median [95% CI]|P",
       cbind(prep(v$set),v$gene,v$n,v$lower,v$higher,v$ties,span(v$median,v$med_lo,v$med_hi),prob(v$p)),c(14,13,6,8,9,6,29,15),2)
    note("ROSMAP uses the original labels. SEA-AD summarizes donors across regions. MEC is a regional subset. For the two primary mapped KYNU comparisons, Holm P was 4.50 × 10⁻⁵ in SEA-AD and 0.493 in MSSM. In MEC, KYNU gave q = 0.006 across five genes and q = 0.078 across 65 regional tests.")
    v <- rd("A02_19")
    tab("Joint directions in the order KYNU, NAMPT","A02_19","Source|n|−, +|+, +|−, −|+, −|Expected −, +|Fisher P",
        cbind(prep(v$set),v$n,v$KYNU_down_NAMPT_up,v$both_up,v$both_down,v$KYNU_up_NAMPT_down,sprintf("%.1f",v$expected),prob(v$fisher_p)),c(17,9,10,10,10,10,19,15))
    v <- rd("A02_13")
    tab("Correlations with NAMPT in paired and all-state profiles","A02_13","Source|Gene|n|ρ|Adjusted ρ|Adjusted P|Adjusted q|q, 110 tests",
       cbind(gsub("MSSM_Delta","MSSM Δ",gsub("MSSM_All","MSSM all",prep(v$set))),v$gene,v$n,pm(v$rho),pm(v$adj_rho),prob(v$adj_p),prob(v$adj_q),prob(v$q110)),c(13,12,7,10,14,15,15,14),2)
    note("MEC and MSSM Δ use paired state differences. MSSM all uses all-state expression in 596 donors. Adjusted q covers the ten adjusted correlations. The last column reports the broader 110-position sensitivity correction for the unadjusted correlations.")
    page("T5a","Diagnosis, recovery and paired contrasts","FreshMG cells and PsychAD nuclei  /  Figures 4 and S4")
    v <- rd("A13_54")
    tab("Eligibility for paired analysis by diagnosis","A13_54","Source|Diagnosis|Total|Paired|Paired (%)|Age in|Age out",
       cbind(prep(v$cohort),diagnosis_tag(v$diagnosis),v$total,v$eligible,sprintf("%.1f",v$pct),v$median_age_in,v$median_age_out),c(19,17,12,12,14,13,13),2)
    note("Age is the median in years among included and excluded donors. A paired sample requires ≥20 recovered microglia per state. The denominator for the recovered state fractions below requires ≥20 microglia overall.")
    manuscript("Recovered state fractions and adjusted AD minus control differences","M4_02",c(17,12,11,13,32,15),2)
    note("Fractions use 58 AD and 39 control donors in FreshMG and 402 AD and 306 control donors in PsychAD. Differences are percentage points. The four BH-adjusted tests concern recovered cell or nucleus fractions.")
    manuscript("Diagnosis-by-state interactions among donors with paired profiles","M4_03",c(17,12,11,13,32,15),2)
    note("AD and control columns give the mean within-donor difference. Adjusted estimates compare these differences between groups using 95% HC3 intervals. B uses log₂ units and other rows use CPM. Paired sample sizes were 47 and 22 for FreshMG, and 141 and 22 for PsychAD.")
    page("T5b","Group contrasts and cell-state composition","ROSMAP, FreshMG, PsychAD and SEA-AD  /  Figure 4")
    manuscript("ROSMAP group differences in the MG2 minus MG0 contrast","M4_04",c(15,26,33,12,14),2)
    note("Estimates use log₂ CPM and HC3 intervals. The planned 100-test family contained 36 estimable contrasts. The electronic data include model results and sensitivity analyses.")
    v <- rd("R03_FigureS3f_mixture")
    tab("ROSMAP lateAD minus nonAD coefficients at a fixed MG2 fraction","R03_FigureS3f_mixture","Gene|Observed|Fixed|Fixed − observed [95% CI]",
        cbind(v$gene,pm(v$Observed_share),pm(v$Fixed_nonAD),span(v$Fixed_minus_observed,v$lo,v$hi)),c(19,18,18,45))
    manuscript("AD minus control coefficients under observed and fixed state mixtures","M4_05",c(17,12,13,12,32,14),2)
    note("The ROSMAP analysis fixes the MG2 fraction at 43.7% and subtracts the observed coefficient. The ADAM–Homeo analysis uses the reverse subtraction order. These are model-based contrasts of two-state mixtures.")
    manuscript("Paired ΔB in relation to neuropathology scores","M4_06",c(25,14,7,39,15),2)
    note("These six estimates belong to a 30-test family. Donors with both regions can contribute to both region-specific analyses.")
    page("T5c","Additional interactions and alternative states","Five-gene diagnostic contrasts and Adapt sensitivity  /  Figure S4")
    v <- rd("A12_26")
    tab("AD minus control differences in paired ADAM minus Homeo contrasts","A12_26",
       "Source|Measure|n|Adjusted difference [95% CI]|P|BH q",
       cbind(prep(v$cohort),v$metric,v$n,interval(v),prob(v$p),prob(v$q)),c(16,18,7,34,12,13),2)
    note("Gene differences use CPM. The recognition and lysosome scores use the log transform of summed expression from the earlier program analysis. The gene-level overlap with T5a does not add an independent replication.")
    v <- subset(rd("A13_15"),target=="Adapt")
    tab("Adapt minus Homeo differences in donors with AD","A13_15","Source|Measure|n|Mean Δ [95% CI]|P|BH q",
         cbind(prep(v$cohort),v$metric,v$n,span(v$avg,v$lo,v$hi),prob(v$p),prob(v$q)),c(16,15,7,34,14,14),2)
    note("Each alternative state comparison uses its own eligible donors. B is on the log₂ scale. The electronic table also contains the other state comparisons used in the correction.")



    page("T6a","Plaque zones and spatial detection","Human AD tissue  /  Figures 5 and S5")
    manuscript("Paired plaque contact or core minus distant tissue differences in log₂ units","M5_06",c(16,21,7,33,12,11),2)
    note("GeoMx sampled hippocampal regions enriched for microglia (GSE306381). Laser capture microdissection (LCM) sampled superior temporal gyrus tissue (GSE226901). ¹ For observed KYNU, BH q was 0.043 across 22 tests and 0.141 across 72. The 21- and seven-test families gave 0.041 and 0.0137 for the same ten donors.")
    v <- subset(rd("A08_21"),model=="main" & omitted=="none" & zone=="P")
    verify("LCM core residual",nrow(v)==7 && abs(v$mean[v$gene=="KYNU"]-.236)<.001)
    tab("Plaque core contrast predicted from cell composition and its residual","A08_21",
        "Gene|Observed|Predicted|Residual [95% CI]|P|BH q",
        cbind(v$gene,pm(v$observed),pm(v$composition),span(v$mean,v$lo,v$hi),prob(v$p),prob(v$q)),c(14,14,14,34,12,12))
    note("Residuals subtract the reference-based prediction from the observed difference. The final two columns test the residuals. A residual cannot identify the cell type responsible for a tissue-level difference.")
    z <- subset(rd("A10_03"),positive>0)
    a <- one(rd("A10_02"),dx="AD")
    verify("Visium HD cell and UMI counts",sum(z$positive)==a$det && a$det==8 && a$n==29645 && a$Mic_det==1 && a$Mic==713 && all(z$UMI==z$positive))
    tab("Reconstructed Visium HD cells with at least one KYNU count","A10_02 / 03",
        "Cell population|Cells|Positive cells|KYNU UMIs",rbind(cbind(z$type,z$n,z$positive,z$UMI),c("All cell types",a$n,a$det,a$KYNU)),c(44,17,19,20))
    note("Only cell types with a detection are listed. The total includes all cell types in 13 AD tissue blocks. One of 713 microglia had a single KYNU unique molecular identifier (UMI). Linked plaque distances and a separate perivascular macrophage label were unavailable. Joint plaque and vessel effects were inestimable.")
    page("T6b","Cellular sources of recovered KYNU","Myeloid lineages and neuropathology  /  Figure S5")
    manuscript("Microglial share of KYNU counts in prefrontal samples from AD donors","M5_07",c(13,8,26,16,22,15))
    note("The denominator combines microglia and perivascular macrophages (PVMs). Equal RNA fixes the two RNA contributions at the same level. Both denotes higher PVM CPM together with more than half of recovered KYNU counts in microglia.")
    manuscript("KYNU abundance and intensity in marker-defined populations","M5_08",c(28,10,17,15,19,11))
    note("M and P indicate microglia-like and PVM-like nuclei. Counts refer to donors. Fifty-five donors contributed to both SEA-AD regions. A higher total count and a higher expression level per unit of RNA can occur in different populations.")
    v <- rd("A11_16")
    tab("Associations with CERAD score by SEA-AD region","A11_16","Region|Outcome|n|Slope [95% CI]|P|BH q",
       cbind(sub("SEA_","",v$key),c(cfrac="P fraction",M="M CPM",P="P CPM",delta="P − M",mix="Combined")[v$endpoint],v$n,interval(v),prob(v$p),prob(v$q)),c(15,18,7,34,13,13),2)
    note("The P fraction is the percentage of PVM-like nuclei within the two populations. P − M and the combined population use CPM. These region-specific models do not assign plaque-core expression to an individual lineage.")
    page("T7a","Human microglial programs","Transcriptional contrasts and donor-level correlations  /  Figures 5 and S6")
    manuscript("Mean program differences in AD and partial rank correlations with ΔB","M5_01",c(13,17,24,12,24,10),2)
    note("The analysis includes 47 FreshMG and 141 PsychAD donors. Δ denotes ADAM minus Homeo. The two q columns correspond to separate families of eight tests. The change in mean protease expression and its correlation with ΔB answer different questions.")
    manuscript("Genes in the expression programs","M5_02",c(23,77),2)
    note("Each program averages log₂(CPM + 1) across its genes. Gap = recognition − (proteases + acidification)/2. These scores describe RNA abundance. They do not quantify proteolysis, organelle pH or substrate clearance.")
    v <- rd("A14_12")
    tab("Reference program difference in relation to ΔB","A14_12","Source|n|Rank ρ|Partial r [95% HC3 CI]|P|BH q",
        cbind(prep(v$cohort),v$n,pm(v$rho),interval(v),prob(v$p),prob(v$q)),c(18,9,13,35,12,13))
    note("The SEA-AD rows use the published Micro-PVM_3-SEAAD minus Micro-PVM_2 contrast in donors with high ADNC. The electronic supplement also reports results for control donors and alternative specifications.")
    page("T7b","Amyloid sorting and exposure context","Within-study effects and sensitivity analyses  /  Figures 5 and S6")
    manuscript("Positive minus negative library contrasts in three mouse studies","M5_03",c(17,10,19,29,12,13),3)
    note("Sample sizes give positive and negative library counts. The adjusted column reports Holm P for three B tests and BH q for the 39 secondary tests. Protease scores use mean log₂(expression + 1). ¹ GSE229418 values assume a base-2 transformation of RPKM. Sorting gates measure cargo status at collection.")
    v <- subset(rd("A06_14"),term=="HAAO")
    tab("Adjusted Haao contrasts on a standardized rank scale","A06_14","Series|n|Estimate [95% CI]|P|BH q|Permutation P",
        cbind(v$study,v$n,interval(v),prob(v$p),prob(v$q),prob(v$p_perm)),c(20,7,31,12,13,17))
    note("BH q retains the 58-test family. Some libraries also appear in the preceding table. The rank coefficients and expression differences have different scales.")
    v <- rd("A06_02")
    tab("Blocked comparisons of HAAO or Haao expression","A06_02","Context|n₀ / n₁|Median 0|Median 1|Log₂ effect [95% CI]|BH q",
       cbind(c(Acute="Acute graft",Proximity="Proximity",Chronic="Host genotype")[v$analysis],paste(v$n0,v$n1,sep=" / "),sprintf("%.2f",v$median0),sprintf("%.2f",v$median1),span(v$effect,v$lo,v$hi),prob(v$q)),c(19,12,12,12,33,12))
    note("Groups 0 and 1 denote distant and near sites (FPKM), scrambled peptide and oligomers, or control and model hosts (both graft comparisons in TMM-normalized CPM). Effects use log₂(expression + 0.5) and three blocked tests. Sex and library matching retained six hosts per arm for acute exposure (P = 0.0313, q = 0.0563 across nine genes, A06_28). Library and host genotype were confounded.")
    page("T7c","Uptake of neuronal material","Human iPSC-derived microglia-like cells  /  Figures 5 and S6")
    v <- subset(rd("A14_43"),phenotype=="Phag")
    tab("Uptake records and biological units","A14_43","Stage|Records|Wells|Pools|Lines|Donors|Cells",v[,2:8],c(19,14,12,12,12,15,16))
    manuscript("Standardized uptake coefficients and donor-clustered intervals","M5_04",c(21,28,12,28,11))
    note("¹ The primary test of B uses Holm adjustment across uptake and migration. Other entries use BH correction within their original families. The primary model gives each donor equal total weight and adjusts for pool, sex and log line abundance. Extended models add cell composition, depth, cell count and the reference score.")
    manuscript("Changes to weighting and adjustment with B as the predictor","M5_05",c(37,33,15,15))
    v <- subset(rd("A14_47"),phenotype=="Phag" & predictor!="B")
    tab("Sensitivity to the definition of the expression ratio","A14_47","Alternative predictor|Standardized β [95% CI]|Raw P|BH q",
       cbind(c(B01="Pseudocount 0.1",B5="Pseudocount 5",Beq="Equal log weights")[v$predictor],interval(v),prob(v$p),prob(v$q)),c(37,33,15,15))
    note("The final two tables belong to one family of 16 sensitivity tests across uptake and migration. Equal log weights average log₂(HAAO + 1) and log₂(QPRT + 1) before subtraction from log₂(NAMPT + 1). The assay uses neuronal material and does not directly measure Aβ clearance.")
    page("T7d","Single genes and earlier program scores","Paired donor differences in AD  /  Figure S6c")
    v <- rd("A12_18")
    verify("20 gene and program comparisons",nrow(v)==20 && abs(min(v$q)-.358)<.001)
    tab("Partial rank correlations of gene and program differences","A12_18","Source|Gene|Program|n|Partial r [95% HC3 CI]|P|BH q",
        cbind(prep(v$cohort),v$gene,v$program,v$n,span(v$rho,v$pcor_lower,v$pcor_upper),prob(v$p),prob(v$q)),c(14,12,17,6,29,11,11),3)
    note("Each test compares ADAM minus Homeo differences after accounting for brain bank and the log₂ library totals of both states. BH correction covers all 20 tests.")
    v <- rd("A12_09")
    tab("Program differences using summed expression before log transformation","A12_09",
       "Source|Program|n|Mean Δ [95% CI]|BH q",cbind(prep(v$cohort),v$metric,v$n,span(v$avg,v$lo,v$hi),prob(v$q)),c(19,21,8,34,18),2)
    note("These earlier scores sum CPM across the genes in each program before taking logarithms. Table T7a uses the mean of gene-level logarithms and separates proteases from acidification.")
    page("T8a","Co-expression and state composition","Exploratory analyses across donors  /  All-state profiles")
    v <- rd("A03_01")
    tab("Associations with NAMPT in HBCC and ROSMAP","A03_01","Source|Gene|n|Raw r|Adjusted r [95% CI]|P|Holm P",
       cbind(prep(v$cohort),v$gene,v$n,pm(v$raw),span(v$r,v$lo,v$hi),prob(v$p),prob(v$Holm2)),c(14,13,8,11,30,12,12),2)
    note("The two candidate pairs are AFMID with NAMPT and HAAO with NAMPT. Donor-level co-expression can vary with the proportion of each microglial state.")
    v <- subset(rd("A04_04"),cohort!="MSSM_map")
    tab("Partial correlations before and after adjustment for state proportions","A04_04","Source|Gene|n|Base r|Adjusted r [95% CI]|P|BH q",
       cbind(prep(v$cohort),v$gene,v$n,pm(v$base),span(v$adjusted,v$adjusted_lo,v$adjusted_hi),prob(v$p),prob(v$q8)),c(14,13,8,11,30,12,12),2)
    note("The eight-test family uses each of four source cohorts once per gene pair. The supplementary electronic table includes the alternative MSSM mapping. Adjustment does not identify a cell-intrinsic mechanism.")
    v <- subset(rd("A04_20"),state%in%c("ADAM","MG4","MG0","MG2","Homeo"))
    tab("Selected state fractions in the original all-state samples","A04_20",
       "Source|State|n|Reference %|Case %|Difference [95% CI]|BH q",
       cbind(prep(v$cohort),v$state,v$n,sprintf("%.2f",v$mean_ref),sprintf("%.2f",v$mean_case),interval(v,2),prob(v$q)),c(14,12,8,14,12,27,13),2)
    note("The electronic table includes all 17 state rows. Donor eligibility differs from the paired ADAM and Homeo analysis in T5a.")
    page("T8b","Specificity of the five-gene rank score","Exploratory all-state associations and matched replacement sets")
    v <- rd("A05_04")
    tab("Association of B₅ with transcriptional programs","A05_04","Source|Program|n|Partial r|β [95% CI]|P|BH q",
       cbind(prep(v$cohort),v$target,v$n,pm(v$partial_r),interval(v),prob(v$p),prob(v$q)),c(14,17,8,11,28,11,11),2)
    note("K is the standardized mean of the standardized expression ranks of AFMID, KMO, KYNU, HAAO and QPRT. S is the standardized rank of NAMPT. B₅ and J are the standardized difference S − K and sum S + K, respectively. These models include B₅, J and state proportions.")
    v <- subset(rd("A05_18"),mode=="hold_NAMPT")
    tab("Matched replacements of the five genes with NAMPT held fixed","A05_18",
       "Source|Program|Observed β|Replacement median [central 95%]|Tail area",
       cbind(prep(v$cohort),v$target,pm(v$observed),span(v$median,v$lo,v$hi),prob(v$tail)),c(16,18,15,37,14),2)
    note("Each reference distribution contains 2,000 matched gene sets. Its central range describes replacement coefficients. It is neither an interval for the observed coefficient nor evidence for a pathway-specific effect. The electronic tables also report joint replacements and separate component models.")
    page("T8c","Diagnosis and all-state expression","Exploratory rank and count models in ROSMAP and MSSM")
    v <- subset(rd("A05_08"),mix)
    tab("Diagnosis coefficients after adjustment for state composition","A05_08",
        "Source|Score|n|Estimate [95% CI]|P|BH q",
        cbind(prep(v$cohort),ifelse(v$term=="B","B₅",v$term),v$n,interval(v),prob(v$p),prob(v$q)),c(17,12,10,34,13,14),2)
    note("ROSMAP compares lateAD with nonAD. MSSM compares AD with controls. In the A05 files B denotes the five-gene rank score B₅ defined in T8b. Elsewhere B denotes the three-gene log ratio.")
    v <- rd("A05_30"); u <- rd("A05_32")
    verify("Rank and count models share source and gene identifiers",v$cohort==u$cohort & v$gene==u$gene)
    tab("Single-gene estimates from rank and count models","A05_30 / 32","Source|Gene|n|Rank β [95% CI]|BH q|Count ratio [95% CI]|BH q",
       cbind(prep(v$cohort),v$gene,v$n,interval(v),prob(v$q),sprintf("%.3f [%.3f, %.3f]",u$rate_ratio,u$lo,u$hi),prob(u$q)),c(14,12,7,26,10,21,10),2)
    note("Each model family contains 12 tests. In MSSM, KMO reached the count threshold in 123 donors, below the 180-donor requirement. Estimates from two models fitted to overlapping donors do not constitute independent replications.")
    verify("All manuscript source tables included",sum(grepl("^M[1-5]_",L$source))==26)
    write.csv(L,file.path(tbdir,"Layout.csv"),row.names=FALSE,fileEncoding="UTF-8",na="")
    list(cells=cells,layout=L)
  }


  readbytes <- function(fn) readBin(fn,"raw",n=file.size(fn))
  # Write a standard ZIP32 file using the native gzip stream's compressed
  # data and integrity trailer. This is only for the small Office package.
  make_docx <- function(base,target) {
    files <- list.files(base,recursive=TRUE,all.files=TRUE,include.dirs=FALSE)
    stopifnot(length(files)<1000,all(c("[Content_Types].xml","_rels/.rels",
                 "word/document.xml","word/media/image1.png")%in%files))
    u16 <- function(n) as.raw(c(n%%256,n%/%256))
    u32 <- function(n) c(u16(n%%65536),u16(n%/%65536))
    tmp <- tempfile()
    on.exit(unlink(tmp),add=TRUE)
    output <- file(target,open="wb")
    on.exit(close(output),add=TRUE)
    cent <- raw()
    off <- 0L
    for(n in files){
      v <- readbytes(file.path(base,n))
      gf <- gzfile(tmp,"wb",compression=6)
      writeBin(v,gf)
      close(gf)
      gg <- readbytes(tmp)
      stopifnot(gg[4L]==as.raw(0L),gg[3L]==as.raw(8L))
      checksum <- gg[(length(gg)-7):(length(gg)-4)]
      stream <- gg[11L:(length(gg)-8L)]
      key <- charToRaw(enc2utf8(n))
      header <- c(u16(20),u16(2048),u16(8),u16(0),u16(23960),
                checksum,u32(length(stream)),u32(length(v)),u16(length(key)),u16(0))
      part <- c(as.raw(c(80,75,3,4)),header,key,stream)
      writeBin(part,output)
      cent <- c(cent,as.raw(c(80,75,1,2)),u16(20),header,u16(0),u16(0),
                  u16(0),u32(0),u32(off),key)
      off <- off+length(part)
    }
    writeBin(cent,output)
    writeBin(c(as.raw(c(80,75,5,6)),u16(0),u16(0),u16(length(files)),u16(length(files)),
       u32(length(cent)),u32(off),u16(0)),output)
    invisible(target)
  }


  xmlsafe <- function(x) {
    x <- gsub("&","&amp;",enc2utf8(x),fixed=TRUE)
    x <- gsub("<","&lt;",x,fixed=TRUE)
    gsub(">","&gt;",x,fixed=TRUE)
  }
  export_csv <- function(x,p)write.csv(x,p,row.names=FALSE,na="",fileEncoding="UTF-8")
  # New native Word cells in the supplied layout. No installed Office needed.
  write_doc <- function(values){
    temp <- tempfile("doc_")
    dir.create(temp)
    on.exit(unlink(temp,recursive=TRUE),add=TRUE)
    unzip(file.path(inp,"Word_layout.zip"),exdir=temp)
    v <- file.path(temp,"word","document.xml")
    s <- paste(readLines(v,encoding="UTF-8",warn=FALSE),collapse="\n")
    lines <- strsplit(s,"</w:tc>",fixed=TRUE)[[1L]]
    idx <- gregexpr("##[0-9]+##",lines,perl=TRUE)
    verify("Ordered editable Word fields",identical(unlist(regmatches(lines,idx),use.names=FALSE),paste0("##",seq_along(values),"##")))
    regmatches(lines,idx) <- c(as.list(xmlsafe(values)),list(character()))
    s <- paste0(lines,collapse="</w:tc>")
    verify("No unresolved fields",!grepl("##[0-9]+##",s))
    writeLines(enc2utf8(s),v,useBytes=TRUE)
    media <- path_new(file.path(temp,"word","media"))
    verify("Figure insert",file.copy(file.path(figs,"FigureS6_300dpi.png"),file.path(media,"image1.png")))
    target <- file.path(word,"AD9_Stage6_6_Supplement.docx")
    make_docx(temp,target)
    verify("Word archive",all(c("word/document.xml","word/media/image1.png") %in% unzip(target,list=TRUE)$Name))
    verify("Standalone caption",file.copy(file.path(inp,"Legend.txt"),file.path(word,"FigureS6_Legend.txt")))
  }
  # The CSVs are byte copies, preserving all archived columns and corrections.
  # Sources.csv flags each archived selection or redaction.
  electronic <- function(L){
    base <- path_new(file.path(out,"Electronic"))
    q <- rd("Sources")
    verify("Unique electronic sources",nrow(q)==380 && !anyDuplicated(q$code) && length(unique(q$family))==8)
    verify("Archive count",length(unique(q$archive_sha256[!startsWith(q$code,"M")]))==18)
    dest <- file.path(paste0("T",q$family),q$file)
    for(i in 1:8){
      di <- path_new(file.path(base,paste0("T",i)))
      verify(paste("Complete group",i),file.copy(file.path(inp,q$file[q$family==i]),di))
    }
    verify("All electronic tables byte-verified",as.vector(tools::md5sum(file.path(inp,q$file)))==as.vector(tools::md5sum(file.path(base,dest))))
    export_csv(cbind(path=dest,q),file.path(base,"Sources.csv"))
    export_csv(unique(q[,c("archive","archive_sha256")]),file.path(audit,"Archive_fingerprints.csv"))
    p <- data.frame(panel=names(facets),files=c("A06_Sort A06_15 A06_16","A06_01 A06_02 A06_03","A12_18","A14_12",
                      "A14_43 A14_49","A14_47 A14_53 A14_57"),
                    table=c("T7b","T7b","T7d","T7a","T7c","T7c"))
    verify("All figure source links",unlist(strsplit(p$files," "))%in%q$code)
    export_csv(p,file.path(audit,"FigureS6_sources.csv"))
    top <- c("Samples and state labels","All-state and regional contrasts","ROSMAP donor pairs",
      "Paired metabolic contrasts","Diagnosis and composition","Spatial and lineage evidence",
      "Functional programs and sorting","Exploratory analyses")
    html <- c('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
       '<title>Supplementary tables | AD9</title><style>body{margin:3% auto;padding:0 3%;max-width:1020px;font:16px/1.55 Arial;color:#142F47}a{color:#00695E;text-decoration-thickness:1px;text-underline-offset:3px}nav{display:flex;gap:18px;flex-wrap:wrap}h2{border-top:2px solid #b1cacc;padding-top:18px}div{padding:9px}div:nth-child(odd){background:#f0f5f7}summary{cursor:pointer;color:#305f9a;font-weight:bold;padding:12px 0}small{color:#395468}table{border-collapse:collapse;width:100%;font-size:14px}tr:nth-child(even){background:#f0f5f7}th,td{padding:7px;text-align:left}th{color:white;background:#142f47}</style>',
       '<h1 id="top">Supplementary tables T1–T8</h1>',
       '<p>Open a numbered CSV to view the corresponding Word table. Expand a source list for the archived results and manuscript extracts. Follow the source register for file hashes, worksheet selections and column restrictions.</p>',
       '<nav>',sprintf('<a href="#T%d">T%d</a>',1:8,1:8),'<a href="Sources.csv">Source register</a><a href="../Word/AD9_Stage6_6_Supplement.docx">Word supplement</a><a href="../Figures/FigureS6.pdf">Figure S6</a></nav>')
    for(i in 1:8){
      li <- subset(L,type=="table" & substr(page,1,2)==paste0("T",i))
      v <- which(q$family==i)
      html <- c(html,sprintf('<h2 id="T%d">T%d &nbsp; %s</h2>',i,i,top[i]),
        sprintf('<div><a href="../Tables/%s.csv"><b>%s</b> &nbsp; %s</a><br><small>%s</small></div>',
                 li$code,li$code,xmlsafe(li$title),xmlsafe(li$source)),
        sprintf('<details><summary>Show %d source files</summary><table><tr><th>CSV</th><th>Content</th><th>Rows</th><th>Scope</th></tr>',length(v)),
        sprintf('<tr><td><a href="%s">%s</a></td><td>%s</td><td>%d</td><td>%s</td></tr>',
                 dest[v],q$code[v],xmlsafe(q$title[v]),q$rows[v],xmlsafe(q$selection[v])),
        '</table></details><a href="#top">Back to contents</a>')
    }
    writeLines(enc2utf8(c(html,'</html>')),file.path(base,"Index.html"),useBytes=TRUE)
  }
  audit_sources <- function(){
    u <- rd("A06_16")
    verify("Sorting permutations retained",identical(as.integer(u$assignments),c(576L,5184L)) &&
      all(u$min_positive==c(0,12)) && all(u$max_positive==c(1,13)))
    v <- rd("A06_Sort")
    verify("Sorting library counts",all(table(factor(v$study,levels=study))==c(16,26)))
    u <- rd("A06_03")
    verify("Six acute strata",identical(u$block[u$analysis=="Acute"],paste0(rep(c("A","C"),each=3),"_APOE",rep(c(22,33,44),2))))
    verify("Proximity pairs",sum(u$analysis=="Proximity")==8)
    verify("Acute hosts",nrow(rd("A06_01"))==18)
    verify("Correlation sources",nrow(rd("A14_12"))==4 && nrow(rd("A12_18"))==20)
    v <- rd("A14_49")
    verify("219 records with equal donor totals",nrow(v)==219 && abs(sum(v$weight)-165)<1e-6)
    verify("Uptake plot bounds",abs(v$x)<=1.1 & v$y>=-2.4 & v$y<=4 & v$weight>0)
    v <- one(rd("A14_44"),phenotype="Phag",predictor="B")
    verify("Primary uptake model",v$records==219 && v$donors==165 && abs(v$Holm-.203)<.0005)
    v <- one(rd("A14_53"),phenotype="Phag",predictor="Beq",model="joint")
    verify("Extended sensitivity record",abs(v$q-.609)<.0005)
    verify("Sensitivity family of 16",nrow(rd("A14_47"))==16)
    v <- one(rd("A14_47"),phenotype="Phag",predictor="Beq")
    verify("Equal log weights",abs(v$q-.00188)<.000005)
    v <- rd("M3_04")
    verify("Ten external hypotheses",nrow(v)==5 && v[3,6]=="0.0917")
    verify("Spatial source contrast",rd("M5_06")[3,5]=="0.00391")
  }

  # The final manuscript numbers the same tables in order of citation.
  # The ordered numerical contents matched uniquely for all 66 tables.
  # Keep the original files for the legacy electronic index. Export a
  # second set of the same CSV files using the manuscript numbers.
  export_submission_tables <- function(layout) {
    original <- c(
      "T1a.1",  # Table S1
      "T1a.2",  # Table S2
      "T1b.1",  # Table S3
      "T2a.1",  # Table S4
      "T2a.2",  # Table S5
      "T2a.3",  # Table S6
      "T2b.1",  # Table S7
      "T2b.2",  # Table S8
      "T2b.3",  # Table S9
      "T3a.1",  # Table S10
      "T4e.2",  # Table S11
      "T3b.1",  # Table S12
      "T3a.2",  # Table S13
      "T1b.2",  # Table S14
      "T5a.1",  # Table S15
      "T4a.1",  # Table S16
      "T4a.2",  # Table S17
      "T4a.3",  # Table S18
      "T8a.1",  # Table S19
      "T8a.2",  # Table S20
      "T8a.3",  # Table S21
      "T4e.1",  # Table S22
      "T4e.3",  # Table S23
      "T3b.2",  # Table S24
      "T3b.3",  # Table S25
      "T4b.1",  # Table S26
      "T4b.2",  # Table S27
      "T4c.4",  # Table S28
      "T1b.3",  # Table S29
      "T4c.1",  # Table S30
      "T4c.3",  # Table S31
      "T4c.2",  # Table S32
      "T5c.2",  # Table S33
      "T4d.1",  # Table S34
      "T4d.2",  # Table S35
      "T4d.3",  # Table S36
      "T5a.2",  # Table S37
      "T5a.3",  # Table S38
      "T5c.1",  # Table S39
      "T5b.1",  # Table S40
      "T3b.4",  # Table S41
      "T5b.2",  # Table S42
      "T5b.3",  # Table S43
      "T5b.4",  # Table S44
      "T8c.1",  # Table S45
      "T8c.2",  # Table S46
      "T7a.2",  # Table S47
      "T7a.1",  # Table S48
      "T8b.1",  # Table S49
      "T8b.2",  # Table S50
      "T6a.1",  # Table S51
      "T6a.2",  # Table S52
      "T6b.1",  # Table S53
      "T6b.2",  # Table S54
      "T6b.3",  # Table S55
      "T6a.3",  # Table S56
      "T7b.1",  # Table S57
      "T7b.2",  # Table S58
      "T7b.3",  # Table S59
      "T7d.1",  # Table S60
      "T7d.2",  # Table S61
      "T7a.3",  # Table S62
      "T7c.1",  # Table S63
      "T7c.2",  # Table S64
      "T7c.3",  # Table S65
      "T7c.4"  # Table S66

    )
    stopifnot(length(original)==66L, !anyDuplicated(original),
              setequal(original,layout$code[layout$type=="table"]))
    d <- path_new(file.path(out,"Submission_tables"))
    src <- file.path(out,"Tables",paste0(original,".csv"))
    dst <- file.path(d,paste0("Table_S",seq_along(original),".csv"))
    stopifnot(all(file.exists(src)),all(file.copy(src,dst,overwrite=FALSE)),
              identical(unname(tools::md5sum(src)),unname(tools::md5sum(dst))))
    invisible(dst)
  }

  inp <- NULL
  run <- function(){
    inp <<- use_data()
    audit_sources()
    x <- build_tables()
    verify("Word table count and fields",sum(x$layout$type=="table")==66 && length(x$cells)==3024L)
    export_submission_tables(x$layout)
    electronic(x$layout)
    for(ext in c("pdf","svg","png","tiff"))export_plate("FigureS6",figS6,ext)
    panel_exports()
    write_doc(x$cells)
    export_csv(checks,file.path(audit,"Checks.csv"))
    writeLines(capture.output(sessionInfo()),file.path(audit,"sessionInfo.txt"))
    cat("Rebuild complete. Output directory\n",out,"\n",sep="")
    invisible(out)
  }


  index_hash <- "7f5eccb301a38dda0fcba46e20931f98"
  run()
})
