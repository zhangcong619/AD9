# AD9  |  R source only  |  F3
# Local input directory: AD9_Stage6_3_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_3_v2.zip
# Archive SHA-256: a60d3a27173ac102719bfcdf34f04b8902736b8ae28f8095369e8168abe3f802
# Original R SHA-256: e5c915ea24187d0c558e6472c5461bd4d696b68d97720e610f0a9b37e878b2f5
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 Stage 6.3 v2   |   Frozen Result 3   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_3_v2.R", encoding="UTF-8")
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
  project <- file.path(root,"AD9_Stage6_3_v2")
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
  # 1. Data loading and integrity checks. Input CSV names preserve their
  # source archive names. No threshold is selected during this process.
  get_map <- function(){
    m <- read.csv(file.path(inp,"Panel_sources.csv"),check.names=FALSE,stringsAsFactors=FALSE)
    setNames(paste0(m$panel,"_",m$key),m$key)
  }
  load_data <- function(){
    data_key <<- get_map()
    setNames(lapply(names(data_key),function(k)read.csv(file.path(inp,paste0(k,".csv")),
         fileEncoding="UTF-8-BOM",na.strings=c("NA",""),stringsAsFactors=FALSE,check.names=FALSE)),
         names(data_key))
  }
  data_key <- NULL
  labs <- c(Fresh="FreshMG",Frozen="PsychAD",DLPFC="SEA-AD DLPFC",MTG="SEA-AD MTG")
  prep <- c("Fresh","Frozen")
  met <- c("HAAO","QPRT","NAMPT","D","B")
  k2 <- c("NAMPT","KYNU")
  # Select the panel 3a rows by name. One value per donor and setting.
  a3 <- function(z,g){
     f <- if(g=="NAMPT") z$nam else z$kyn
     ids <- c("Sun","SEA","MSSM")
     cols <- c("set","gene","n","lower","higher","ties","median","med_lo","med_hi")
     v <- rbind(z$ref[z$ref$gene==g,cols],f[f$set%in%ids,cols])
     v[match(ids,v$set),]
  }
  commonD <- function(def){
    a <- z$compare[z$compare$metric=="D" & z$compare$definition==def,]
    a[match(names(labs),a$cohort),]
  }
  # No refitting. Reconcile published numbers with their original denominators.
  reconcile <- function(z){
    test <- verify
    test("Frozen input count",length(z)==28)
    for(g in k2){
      v <- a3(z,g)
      sets <- list(z$donor,z$sea,z$mss)
      for(i in seq_along(sets)){
        d <- sets[[i]][[g]]
        test(paste(g,v$set[i],"n, signs and median"), length(d)==v$n[i] &&
          sum(d>0)==v$higher[i] && sum(d<0)==v$lower[i] && close_to(median(d),v$median[i]))
      }
    }
    test("Mapped KYNU comparison",close_to(z$kyn$holm2,c(4.49511880464827e-5,.492645066486503)))
    test("Marker score has two sets of five, outcomes excluded",all(table(z$markers$set)==5) &&
      !any(z$markers$gene%in%met) && !anyDuplicated(z$markers$gene))
    test("QC partition",with(z$qc,all(T+H+tie==qc)))
    test("Matched inclusion rule",all(z$mk$overlap>=10 & z$mk$n_bins>=1))
    test("Only AD and high pathology in marker panel",all(z$mk$diagnosis%in%c("AD","High","Alzheimer disease")))
    for (nm in c("prim","mk","native")){
      f <- z[[nm]]
      test(paste(nm,"no duplicate keys"),!anyDuplicated(f$id))
      for(g in met){
        test(paste(nm,g,"within-donor differences"),close_to(f[[paste0("T_",g)]]-f[[paste0("H_",g)]],f[[g]]))
      }
      test(paste(nm,"arithmetic mean"),close_to(f$D,(f$HAAO+f$QPRT)/2))
    }
    pub <- rbind(z$prim[c("cohort","id",met)],z$native[c("cohort","id",met)])
    matched <- z$mk
    key <- intersect(pub$id,matched$id)
    p <- pub[match(key,pub$id),]; m <- matched[match(key,matched$id),]
    test("Shared donor keys and analysis strata",identical(p$id,m$id) && identical(p$cohort,m$cohort) &&
      all(table(p$cohort)[names(labs)]==c(47,109,27,29)))
    for(cc in names(labs)){
      for(def in c("published","marker","marker_minus_published")){
        a <- subset(z$compare,cohort==cc & definition==def)
        df <- switch(def,published=p[met],marker=m[met],marker_minus_published=m[met]-p[met])
        df <- df[m$cohort==cc,]
        test(paste("Same donors",cc,def),all(a$n==nrow(df)) && close_to(a$avg,colMeans(df[,a$metric])))
      }
    }
    test("Shared-donor BH family",nrow(z$compare)==60 && close_to(z$compare$q,p.adjust(z$compare$p,"BH")))
    test("Marker BH family",sum(!is.na(z$means$p))==25 &&
      close_to(na.omit(z$means$q),na.omit(p.adjust(z$means$p,"BH"))))
    for(cc in unique(z$means$cohort)){
       a <- subset(z$means,cohort==cc)
       b <- subset(matched,cohort==cc)
       test(paste(cc,"matched estimates"),nrow(b)==a$n[1] && close_to(a$avg,colMeans(b[,a$metric])))
       h <- subset(z$eligible,policy=="matched" & cohort==cc & diagnosis%in%c("AD","High","Alzheimer disease"))
       test(paste(cc,"flow"),h$n10==nrow(b))
    }
    for(cc in prep){
       v <- z$mk[z$mk$cohort==cc,]
       v$direction <- sign(v$NAMPT)
       q <- subset(z$means,cohort==cc & metric=="NAMPT")
       test(paste("All dots",cc),nrow(v)==q$n && sum(v$direction>0)==q$up &&
         sum(v$direction==0)==q$ties)
    }
    j <- z$ext
    ok <- !is.na(j$p)
    test("Ten external hypotheses and ten descriptive slots",nrow(j)==20 && sum(ok)==10 &&
           identical(j$n>=10,ok) && all(is.na(j$Holm_testable[!ok])))
    for(def in c("published","marker")){
      s <- if(def=="published")pub else matched
      for(cc in unique(j$cohort[j$definition==def])){
        r <- subset(j,definition==def & cohort==cc)
        f <- s[s$cohort==cc,]
        test(paste("External pair means",def,cc),nrow(r)==2 && all(r$n==nrow(f)) &&
          close_to(unlist(r[1,c("HAAO","QPRT","S","D","B")]),colMeans(f[,met])))
      }
    }
    test("Holm families of 10 and 20",close_to(j$Holm_testable[ok],p.adjust(j$p[ok],"holm")) &&
         close_to(j$Holm_all[ok],p.adjust(j$p[ok],"holm",n=20)))
    for(cc in c("internal","SEA","GEO")){
       a <- subset(z$tests,class==cc & !is.na(p))
       test(paste("Separate Holm family",cc),close_to(a$Holm,p.adjust(a$p,"holm")))
    }
    for(g in z$genes$gene){
       a <- subset(z$genes,gene==g)
       v <- z$long$delta[z$long$gene==g]
       test(paste("ROSMAP summary",g),length(v)==113 && sum(v>0)==a$positive &&
         close_to(unname(quantile(v,c(.25,.5,.75))),c(a$Q1,a$median,a$Q3)))
    }
    test("Ridge traces",all(table(z$den$gene)==300) && all(z$den$height>=0 & z$den$height<=1.00001))
    a <- z$joint; b <- z$donor
    code <- function(x)ifelse(x>0,"MG2","MG0")
    key <- paste(code(b$NAMPT),code(b$KYNU))
    test("Joint donor totals",all(a$observed==as.numeric(table(key)[paste(a$NAMPT_higher,a$KYNU_higher)])) &&
      close_to(a$expected_under_independence[1],96*70/113))
    test("Selection counts",nrow(z$sel)==24 && all(with(subset(z$sel,stratum=="All"),n_in==113 & n_out==265)))
    test("Reassignment counts",with(z$slots,all(orig==lost+kept & oof==gained+kept) &&
         sum(orig)==113 && sum(oof)==57 && sum(kept)==52))
    test("Sign retention",with(z$signs,all(both_positive+both_negative==same_sign &
      same_sign+original_positive_only+reassigned_positive_only==n & n==52)))
    test("Models and 95% intervals",nrow(z$fit)==16 && all(z$fit$lo<0 & z$fit$hi>0))
    for(g in k2){
      a <- subset(z$influence,gene==g)
      s <- subset(z$fit,term==g & model=="Base")
      test(paste("Variance contributions",g),nrow(a)==113 && close_to(a$beta_minus_i-s$beta,a$shift) &&
          close_to(a$variance_fraction,a$shift^2/sum(a$shift^2)))
      test(paste("Common rank order",g),close_to(cumsum(a$variance_fraction[match(z$cum$id,a$id)]),z$cum[[g]]))
    }
    test("Contribution shares",close_to(round(100*c(z$cum$NAMPT[10],z$cum$KYNU[10]),1),c(63.9,14.9)))
    for (cc in prep) {
      raw <- subset(z$alignment,tag==cc)
      cnt <- tapply(raw$Freq,raw$gate,sum)
      test(paste(cc,"marker gates across all labels agree with QC"),
        all(cnt[c("T","H","tie")]==unlist(z$qc[z$qc$tag==cc,c("T","H","tie")])))
      counts <- subset(bcross(),tag==cc)
      test(paste(cc,"three categories per published label"), nrow(counts)==6 &&
        all(abs(tapply(counts$share,counts$state,sum)-1)<1e-8))
      sw <- swarmframe(cc)
      test(paste(cc,"dot coordinates invert to unbinned CPM"),
        close_to(sinh((sw$x_pt-283)/214*8.1-3.42)*20,sw$NAMPT) &&
        all(abs(sw$offset_pt)<11) && all(sw$x_pt>278 & sw$x_pt<502))
    }
    h <- commonD("marker_minus_published")
    for(cc in names(labs)){
      r <- donorcalc(cc)
      test(paste(cc,"ordered shifts and exact mean"),nrow(r)==h$n[h$cohort==cc] &&
        !is.unsorted(r$change) && close_to(mean(r$change),h$avg[h$cohort==cc]))
    }
    invisible(TRUE)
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



  # 3. Main plate. The three blocks use distinct units and distinct samples.
  fmtp <- function(x) vapply(x,function(t){
     if(is.na(t))return("\u2014")
     if(t==1)return("1.000")
     if(t<.001)return("<0.001")
     sprintf(if(t<.01)"%.5f"else if(t<.1)"%.4f"else"%.3f",t)
  },character(1),USE.NAMES=FALSE)
  extorder <- c("DLPFC","MTG","DLPFC","MTG","GSE204702","GEO174","GEO243","GSE157827","GSE160936_EC","GSE160936_SSC")
  extdef <- rep(c("published","marker","published","marker"),c(2,3,2,3))
  exttab <- function(testname) {
    a <- subset(z$ext,test==testname)
    a[match(paste(extdef,extorder),paste(a$definition,a$cohort)),]
  }
  tri <- function(x,y,w,up,col){
     poly(x+w*c(-1,1,0),y+c(.68,.68,-1)*w*if(up)1 else -1,col)
  }

  # Observations are carried through one-to-one. Only the stacking coordinate
  # in panel d is artificial. Exact transformed expression sets the abscissa.
  bcross <- function() {
    a <- subset(z$alignment,tag%in%prep & state%in%c("ADAM","Homeo"))
    a <- a[order(match(a$tag,prep),a$state,match(a$gate,c("T","tie","H"))),]
    a$total <- ave(a$Freq,a$state,a$tag,FUN=sum)
    a$share <- a$Freq/a$total
    a
  }
  donorcalc <- function(cc) {
    a <- if(cc%in%prep)z$prim else z$native
    u <- subset(a,cohort==cc & id%in%z$mk$id)
    v <- z$mk[match(u$id,z$mk$id),]
    e <- data.frame(cohort=cc,id=u$id,published=u$D,marker=v$D,change=v$D-u$D)
    e <- e[order(e$change,e$id),]
    e$order <- seq_len(nrow(e))
    e
  }
  Xd <- function(v) tr(asinh(v/20),c(-3.42,4.68),c(283,497))
  swarmframe <- function(cc) {
    a <- subset(z$mk,cohort==cc)[c("cohort","id","NAMPT")]
    a <- a[order(a$NAMPT,a$id),]
    x <- Xd(a$NAMPT)
    r <- if(cc=="Fresh")1.50 else 1.09
    dist <- 2*r+.125
    y <- numeric(nrow(a))
    for(i in seq_along(x)){
      j <- which(x<=x[i] & seq_along(x)<i & abs(x-x[i])<dist)
      if(!length(j))next
      d <- sqrt(pmax(0,dist^2-(x[i]-x[j])^2))
      choices <- c(0,y[j]+d,y[j]-d)
      for(l in choices[order(abs(choices))]){
        if(all((x[i]-x[j])^2+(l-y[j])^2 >= dist^2-1e-7)){y[i]<-l;break}
      }
    }
    a$x_pt <- x;a$offset_pt <- y;a$radius_pt <- r
    a
  }
  serieskey <- function(x,y,cl,i,lab){
    L(x,y,x+13,y,cl,1.36)
    Tt(x+17,y,lab,6.98,cl,TRUE)
  }
  # a. Empirical CDF of each frozen set of donor contrasts. The signs
  # and centre summaries refer to the untransformed log2 CPM difference.
  ecdf3 <- function(){
    titlep(4,8,"a","MG2 versus MG0 across datasets",9.0)
    R(262,8,"Paired donors",7.04,grey,TRUE)
    cols <- c(blue,teal,violet)
    nm <- c("ROSMAP","SEA-AD","MSSM")
    src <- list(z$donor,z$sea,z$mss)
    for(i in 1:3)serieskey(c(6,97,185)[i],21,cols[i],i,paste0(nm[i],"  (",nrow(src[[i]]),")"))
    C(8.2,66,"Cumulative share",6.94,grey,TRUE,rot=90)
    Y <- function(w)tr(w,c(0,1),c(92,39))
    R(30,Y(c(0,.25,.5,.75,1)),c("0","25","50","75","100%"),6.67,grey)
    for(j in 1:2){
      gene <- k2[j]
      x <- c(35,155)[j]
      xx <- x+105
      lim <- list(c(-1.48,3.5),c(-2.32,1.33))[[j]]
      X <- function(v)tr(v,lim,c(x,xx))
      tick <- list(-1:3,-2:1)[[j]]
      C(x+52.5,31.4,if(j==1)"NAMPT" else "KYNU",8.03,if(j==1)rust else sea,TRUE,TRUE)
      for(t in seq(0,1,.25))L(x,Y(t),xx,Y(t),if(t==.5)mute else rule,.59,if(t==.5)"32"else 1)
      L(X(0),36.7,X(0),92.8,grey,.99,"43")
      L(x,39,x,92,grey,.68)
      L(x,92,xx,92,grey,.66)
      a <- a3(z,gene)
      for(i in 1:3){
        v <- sort(src[[i]][[gene]]);n <- length(v)
        stopifnot(min(v)>=lim[1],max(v)<=lim[2])
        pl(X(c(lim[1],rep(v,each=2),lim[2])), Y(rep((0:n)/n,each=2)),cols[i],1.05)
      }
      C(X(tick),98.5,dx(tick),6.9,grey)
      x1 <- if(j==1)c(43,77,111) else c(170,207,244)
      C(x1,119.2,paste0(if(j==1)a$higher else a$lower,"/",a$n),6.91,cols,TRUE)
      C(x1,130.4,pm(a$median),7.12,cols,TRUE)
    }
    Tt(5,119.2,"Higher",6.89,rust,TRUE)
    Tt(132,119.2,"Lower",6.89,sea,TRUE)
    Tt(5,130.4,"Median",6.88,grey,TRUE)
    Tt(132,130.4,"Median",6.88,grey,TRUE)
    C(144,108.4,"\u0394 = MG2 \u2212 MG0  (log\u2082 CPM)",7.02,grey,TRUE)
    L(5,137,262,137)
    Tt(5,144.4,"KYNU   Holm P",7,ink,TRUE)
    C(134,144.4,paste0("SEA-AD   ",sprintf("%.2f",z$kyn$holm2[1]*1e5)," \u00d7 10\u207b\u2075"),7.11,sea,TRUE)
    R(262,144.4,paste("MSSM  ",fmtp(z$kyn$holm2[2])),7.08,violet,TRUE)
  }
  # b. Published annotations are rows. Markers are the column categories.
  align3 <- function(){
    titlep(272,8,"b","Classification by marker detection",8.87)
    C(389,21,"Profiles after quality control, all diagnoses",7.12,grey)
    labs0 <- c("Reactive","Tied","Homeostatic")
    co <- c(teal,"#DCE5EB",blue)
    for(j in 1:3){
       x <- c(276,352,407)[j]
       bar(x,29,6.2,5.9,co[j])
       Tt(x+9.3,31.9,labs0[j],7.14,if(j==2)grey else co[j],TRUE)
    }
    a <- bcross()
    for(i in 1:4){
      r <- a[(i-1)*3+1:3,];y <- c(46,60,78,92)[i]
      if(i%in%c(1,3))C(289,y+7,if(i==1)"FreshMG"else"PsychAD",7.15,ink,TRUE)
      Tt(310,y,r$state[1],6.85,grey,TRUE)
      u <- 338+c(0,cumsum(r$share))*167.5
      for(j in 1:3){
        bar(u[j],y-5.5,u[j+1]-u[j]-.35,11,co[j])
        C((u[j]+u[j+1])/2,y,format(r$Freq[j],big.mark=","),6.56,
          if(j==2)ink else white,TRUE)
      }
    }
    L(274,69,505,69,rule,.64)
    Tt(273,108,"GPNMB    LPL    APOE    ITGAX    SPP1",7.08,sea,TRUE,it=TRUE)
    Tt(273,119,"P2RY12    TMEM119    GPR34    SALL1    OLFML3",7.06,blue,TRUE,it=TRUE)
    L(273,126,505,126)
    Tt(273,133.5,"Assignment follows the larger marker count. Ties are excluded.",7.05,grey)
    Tt(273,144.4,"Depth bins   0.5 log\u2082 counts",6.99,ink,TRUE)
    R(505,144.4,"Total matched weight \u2265 10",7,ink,TRUE)
  }
  # c. Each rectangular step is a single donor. Horizontal order is
  # independent for each source. The two schemes compare the same donors.
  horizon3 <- function(){
    titlep(4,162,"c","Change in \u0394D for the same donors",8.91)
    R(261,162,"D = (HAAO + QPRT) / 2",6.95,grey,TRUE)
    Tt(5,175,"Marker \u2212 published  (CPM)",7.04,ink,TRUE)
    bar(131,172,6,6,teal);Tt(140,175,"More positive",6.85,sea,TRUE)
    bar(201,172,6,6,blue);Tt(210,175,"More negative",6.85,blue,TRUE)
    a <- commonD("published");b <- commonD("marker");h <- commonD("marker_minus_published")
    Y <- function(v)tr(v,c(-55,46),c(248,196))
    R(19,Y(c(40,20,0,-20,-40)),dx(c(40,20,0,-20,-40)),6.74,grey)
    for(i in 1:4){
      cc <- names(labs)[i];v <- donorcalc(cc); n <- nrow(v)
      x <- 23+60.8*(i-1);w <- 55.3
      C(x+w/2,186.5,c("FreshMG","PsychAD","DLPFC","MTG")[i],7.65,ink,TRUE)
      C(x+w/2,195.6,paste("n =",n),6.91,grey)
      for(t in c(-40,-20,0,20,40))L(x,Y(t),x+w,Y(t),if(t==0)grey else rule,.68)
      u <- x+seq(0,w,length.out=n+1)
      for(k in 1:n){
        y <- Y(v$change[k])
        bar(u[k],min(y,Y(0)),w/n+.018,abs(y-Y(0)),if(y<Y(0))teal else blue)
      }
      L(x,Y(0),x+w,Y(0),grey,.64)
      C(x+w/2,254,paste0(pm(a$avg[i],2)," \u2192 ",pm(b$avg[i],2)),6.95,ink,TRUE)
      C(x+w/2,266,pm(h$avg[i],2),7.93,if(h$avg[i]>0)sea else blue,TRUE)
      C(x+w/2,277,paste0("q = ",fmtp(h$q[i])),6.9,if(h$q[i]<.05)sea else grey,h$q[i]<.05)
    }
    L(141.4,181,141.4,281)
    L(5,285,262,285)
    Tt(5,293,"Mean \u0394D   published \u2192 marker",7.13,ink,TRUE)
    R(262,293,"BH q for the change",6.99,grey)
    Tt(5,304,"One step per donor, ordered within each source",7.04,grey)
  }
  # d. Greedy nonoverlapping beeswarms, anchored to the actual value in CPM.
  swarm3 <- function(){
    titlep(272,162,"d","NAMPT in marker-defined states",8.91)
    R(505,162,"AD donors",7,grey,TRUE)
    ts <- c(-200,-50,-15,0,15,50,200,800)
    gx <- Xd(ts)
    for(i in 1:2){
      cc <- prep[i];v <- swarmframe(cc)
      a <- subset(z$means,cohort==cc & metric=="NAMPT")
      t <- subset(z$tests,cohort==cc)
      y <- c(190,235)[i]
      Tt(273,y-15.5,paste0(labs[i],"   ",a$up,"/",a$n," higher"),7.27,ink,TRUE)
      R(505,y-15.5,paste0("Mean ",pm(a$avg,2),"   q < 0.001"),7.13,rust,TRUE)
      L(gx,y-9.4,gx,y+11.4,rule,.55)
      L(Xd(0),y-10.5,Xd(0),y+12,ink,.97,"32")
      L(278,y,502,y,"#E1E9EB",.62)
      pt(v$x_pt,y+v$offset_pt,v$radius_pt,ifelse(v$NAMPT>0,rust,ifelse(v$NAMPT<0,blue,ink)),white,.18)
      L(Xd(a$lo),y+14.1,Xd(a$hi),y+14.1,ink,1.37)
      L(Xd(c(a$lo,a$hi)),y+12.5,Xd(c(a$lo,a$hi)),y+15.7,ink,.93)
      dia(Xd(a$avg),y+14.1,2.38,ink)
    }
    C(gx,258.5,dx(ts),6.74,grey)
    Tt(273,269.5,"Reactive \u2212 homeostatic  (CPM)",7.08,grey,TRUE)
    L(429,269.5,443,269.5,ink,1.22);dia(436,269.5,2.16,ink)
    Tt(447,269.5,"Mean, 95% CI",6.84,ink)
    L(273,277,505,277)
    Tt(273,285.3,"Joint Holm P",7.0,grey,TRUE)
    C(c(388,464),285.3,c("FreshMG","PsychAD"),7.03,ink,TRUE)
    h <- subset(z$tests,class=="internal")
    for(i in 1:2){
       x <- c(388,464)[i];w <- h[h$cohort==prep[i],]
       C(x,c(295,304),fmtp(w$Holm),7.05,ink)
    }
    Tt(273,295,"Mean rule",6.96,grey);Tt(273,304,"Strict rule",6.96,grey)
  }
  # e. Display the two component genes at their actual signed differences.
  # D is computed in CPM before axis transformation. NAMPT has a linear axis.
  external3 <- function(){
    titlep(4,322,"e","External state comparisons",8.87)
    R(361,322,"Holm P  (10 tests)",7.13,grey,TRUE)
    pt(94,335,2.06,teal);Tt(98,335,"HAAO",6.98,sea,TRUE,it=TRUE)
    dia(128,335,2.59,blue);Tt(132,335,"QPRT",7,blue,TRUE,it=TRUE)
    L(161,332,161,338,ink,1.5);Tt(165,335,"D",7.06,ink,TRUE)
    C(240,335,"NAMPT",7.09,rust,TRUE,TRUE)
    C(c(312,347),335,c("Mean","Strict"),7.01,grey,TRUE)
    Tt(5,335,"Source",7,grey,TRUE);C(77,335,"n",6.97,grey,TRUE)
    a <- exttab("D vs S"); b <- exttab("H and Q vs S")
    yy <- c(347+11.4*(0:4),414+10.7*(0:4))
    X <- function(v)tr(asinh(v/2.7),asinh(c(-66,5)/2.7),c(94,188))
    U <- function(v)tr(v,c(-30,240),c(205,289))
    t <- c(-60,-15,-5,0,4);u <- c(0,100,200)
    src <- c("DLPFC","MTG","DLPFC","MTG","GSE204702","GSE174367","GSE243292","GSE157827","GSE160936 EC","GSE160936 SSC")
    for(i in 1:10){
      y <- yy[i]
      if(i==3)bar(4,y-5.55,357,11.1,"#E4F3F0")
      if(i==6){
        L(5,398.2,361,398.2)
        Tt(5,404,"Descriptive only   \u00b7   n < 10",6.74,grey,TRUE)
      }
      op <- if(extdef[i]=="published")blue else sea
      if(extdef[i]=="published")pt(8,y,1.96,white,op,1.18) else dia(8,y,2.4,op)
      Tt(14,y,src[i],6.89,if(i==3)sea else if(i<6)ink else grey,i<=5)
      C(77,y,a$n[i],7.02,if(i<=5)ink else grey,i<=5)
      L(94,y,188,y,"#E3EAEE",.58)
      L(205,y,289,y,"#E3EAEE",.58)
      L(X(t),y-5,X(t),y+5,ifelse(t==0,ink,rule),.55)
      L(U(u),y-5,U(u),y+5,ifelse(u==0,ink,rule),.55)
      # Stagger components vertically to show exact coincidences.
      L(X(a$HAAO[i]),y-1.86,X(a$QPRT[i]),y+1.86,mute,1.03)
      pt(X(a$HAAO[i]),y-1.86,2.03,teal,white,.42)
      dia(X(a$QPRT[i]),y+1.86,2.38,blue)
      L(X(a$D[i]),y-3.83,X(a$D[i]),y+3.83,white,1.8)
      L(X(a$D[i]),y-3.83,X(a$D[i]),y+3.83,ink,1.09)
      v <- a$S[i]
      L(U(0),y,U(v),y,if(v>0)tint(rust,.62) else blue,2.24)
      pt(U(v),y,2.17,if(v>0)rust else blue)
      C(c(312,347),y,fmtp(c(a$Holm_testable[i],b$Holm_testable[i])),7.03,
         if(i==3)sea else if(i<=5)ink else grey,i==3)
    }
    C(X(t),465,dx(t),6.59,grey)
    C(U(u),465,u,6.6,grey)
    pt(7,474.5,1.94,white,blue,1.2);Tt(12,474.5,"Original",6.86,blue,TRUE)
    dia(46,474.5,2.27,sea);Tt(51,474.5,"Marker",6.86,sea,TRUE)
    C(186,474.5,"Mean difference  (CPM)",7.02,grey,TRUE)
    R(361,474.5,"DLPFC and MTG   SEA-AD",6.83,grey)
  }
  # f. Same two directional tests, changing only the adjustment scope.
  multiplicity3 <- function(){
    titlep(370,322,"f","DLPFC joint tests",8.62)
    Tt(371,335,"Marker definition    n = 36",7.04,grey,TRUE)
    a <- exttab("D vs S")[3,]; b <- exttab("H and Q vs S")[3,]
    r <- subset(z$tests,cohort=="DLPFC")
    mk <- function(v,i)c(v$p,r$Holm[i],v$Holm_testable,v$Holm_all)
    m <- mk(a,1);s <- mk(b,2)
    xx <- c(392,425,459,492)
    Y <- function(p)tr(log10(p),c(-2.25,.055),c(404,350))
    t <- c(.01,.05,.2,1)
    L(388,Y(t),502,Y(t),rule,.62)
    R(385,Y(t),c(".01",".05",".2","1"),6.57,grey)
    L(388,Y(.05),503,Y(.05),ink,1.02,"32")
    L(xx,Y(.006),xx,Y(1),rule,.61)
    pl(xx,Y(s),violet,1.32);pl(xx,Y(m),sea,1.42)
    pt(xx,Y(m),2.49,teal,white,.72)
    for(i in 1:4)dia(xx[i],Y(s[i]),2.88,violet)
    Tt(372,344.5,"P",6.92,ink,TRUE,it=TRUE)
    C(xx,410,c("Raw","4","10","20"),6.95,ink,TRUE)
    C(xx,421,fmtp(m),6.8,sea,TRUE)
    C(xx,431,fmtp(s),6.8,violet,TRUE)
    pt(375,442,2.04,teal);Tt(380,442,"Mean rule",6.94,sea,TRUE)
    dia(443,442,2.51,violet);Tt(448,442,"Strict rule",6.94,violet,TRUE)
    for(i in 1:3){
      y <- c(453,464,475)[i]
      C(377,y,c(4,10,20)[i],7.03,ink,TRUE)
      Tt(388,y,c("SEA-AD marker tests","Testable external hypotheses","All candidate hypotheses")[i],6.89,if(i==2)ink else grey,i==2)
    }
  }
  fig3 <- function(){
    ecdf3();align3();L(267,3,267,149)
    L(4,152,506,152)
    horizon3();swarm3();L(267,157,267,307)
    L(4,312,506,312)
    external3();multiplicity3();L(366,317,366,479)
  }



  # 4. Supplement. All panels use ROSMAP results.
  # a. Reflect the archived density paths. No bandwidth is re-estimated.
  viol3 <- function() {
    titlep(4,8,"a","Metabolic genes in ROSMAP",8.94)
    R(302,8,"113 paired donors",7.23,grey,TRUE)
    Tt(5,21,"MG2 \u2212 MG0  (log\u2082 CPM)",7.12,grey,TRUE)
    L(121,21,136,21,ink,3.1);pt(128.5,21,1.9,white,ink,.83)
    Tt(141,21,"Median and IQR",7.05,grey)
    R(302,21,"Ranked by |median \u0394|",7.06,grey)
    a <- z$genes[order(z$genes$rank_abs_median_metabolic),]
    xx <- 40+33.28*(0:7)
    Y <- function(v)tr(v,c(-3.58,3.58),c(117,33))
    R(20,Y(-3:3),dx(-3:3),6.93,grey)
    L(24,Y(-3:3),296,Y(-3:3),rule,.63)
    L(24,Y(0),296,Y(0),ink,.94,"42")
    for(i in 1:8){
      x <- xx[i];g <- a$gene[i];v <- subset(z$den,gene==g)
      co <- c(rust,sea,rep(blue,6))[i]
      u <- v$height*12.63
      poly(c(x-u,x+rev(u)),Y(c(v$value,rev(v$value))),tint(co,.32),co,.93)
      L(x,Y(a$Q1[i]),x,Y(a$Q3[i]),ink,3.26)
      pt(x,Y(a$median[i]),2.04,white,ink,.99)
      C(x,123.2,g,if(nchar(g)>6)6.56 else 7.07,if(i<3)co else ink,TRUE,TRUE)
      C(x,135.9,pm(a$median[i]),7.1,if(i<3)co else ink,i<3)
      C(x,147.6,a$positive[i],7.19,ink,i<3)
    }
    C(12,135.9,"\u0394",7.1,grey,TRUE)
    C(12,147.6,"n+",7.03,grey,TRUE)
    R(301,158.5,"n+   donors with higher expression in MG2",6.95,grey)
  }
  # b. An alluvial diagram whose bands reproduce a 2 x 2 sign table.
  alluv3 <- function(){
    titlep(311,8,"b","Joint directions within donors",8.86)
    C(355,22,"NAMPT",7.97,rust,TRUE,TRUE);C(465,22,"KYNU",7.97,sea,TRUE,TRUE)
    y0 <- 33; step <- .70; gap <- 10
    a <- z$joint
    n <- a$observed
    ln <- c(n[1]+n[3],n[2]+n[4]);rn <- c(sum(n[1:2]),sum(n[3:4]))
    yl <- y0+c(0,ln[1]*step+gap);yr <- y0+c(0,rn[1]*step+gap)
    le <- c(yl[1],yl[2],yl[1]+n[1]*step,yl[2]+n[2]*step)
    ri <- c(yr[1],yr[1]+n[1]*step,yr[2],yr[2]+n[3]*step)
    cl <- c(rust,blue,teal,violet)
    x0 <- 354; x1 <- 465
    for(i in c(3,4,1,2)){
      tx <- seq(0,1,length.out=100)
      f <- tx^2*(3-2*tx)
      h <- n[i]*step;xx <- x0+(x1-x0)*tx
      yy <- le[i]+(ri[i]-le[i])*f
      poly(c(xx,rev(xx)),c(yy,rev(yy)+h),shade(cl[i],if(i==1).89 else .72),white,.54)
      t0 <- if(i==2).14 else if(i==3).80 else if(i==4).38 else .52
      x <- x0+(x1-x0)*t0
      y <- le[i]+(ri[i]-le[i])*t0^2*(3-2*t0)+h/2
      if(i%in%c(2,4))pt(x,y,5.63,white,cl[i],.98)
      C(x,y,n[i],if(i%in%c(2,4))6.97 else 9.66,if(i%in%c(2,4))cl[i] else white,TRUE)
    }
    for(j in 1:2){
      bar(x0-4.4,yl[j],4.4,ln[j]*step,c(rust,blue)[j])
      bar(x1,yr[j],4.4,rn[j]*step,c(tea=teal,violet)[j])
      c1 <- yl[j]+ln[j]*step/2;c2 <- yr[j]+rn[j]*step/2
      R(345,c1-4,c("Higher","Lower")[j],7.17,ink,TRUE)
      R(345,c1+5.15,ln[j],7.44,grey,TRUE)
      Tt(474,c2-4,c("Lower","Higher")[j],7.17,ink,TRUE)
      Tt(474,c2+5.15,rn[j],7.44,grey,TRUE)
    }
    L(312,130,505,130)
    Tt(312,138.7,"Higher NAMPT and lower KYNU in MG2",7.35,rust,TRUE)
    Tt(312,152.8,paste(n[1],"observed"),7.92,ink,TRUE)
    R(505,152.8,paste(sprintf("%.1f",a$expected_under_independence[1]),"expected under independence"),6.99,grey)
  }
  sel3 <- function(){
    titlep(4,175,"c","Selection of paired donors",8.68)
    Tt(5,188,"113 paired versus 265 other donors",7.13,grey)
    x <- c(61,102,143,184)
    co <- c(blue,teal,violet,ink)
    y <- seq(215,285,by=14)
    Tt(5,202,"Feature",6.94,grey,TRUE)
    C(x,202,c("nonAD","earlyAD","lateAD","All"),6.94,co,TRUE)
    Tt(5,y,c("Age","Male","PMI","Nuclei","Depth","Batches"),7.09,ink)
    for(i in 1:4){
      q <- z$sel$SMD[z$sel$stratum==c("nonAD","earlyAD","lateAD","All")[i]]
      xx <- x[i]-6.8; X <- function(a)xx+a*14.25
      if(i<4)L(X(-.5),y,X(1.5),y,"#DAE3E8",.7)
      if(i<4)L(xx,208,xx,291,mute,.76)
      for(j in 1:6){
        b <- X(q[j])
        if(i==4){
          C(x[i],y[j],pm(q[j],2),7.07,ink,TRUE)
        } else {
          bar(min(xx,b),y[j]-2.46,abs(xx-b),4.92,co[i])
          if(abs(q[j])<.03)pt(b,y[j],1.19,co[i])
        }
      }
      if(i<4){
        C(X(c(-.5,1.5)),297,c("\u2212.5","1.5"),6.36,grey)
        L(X(c(-.5,1.5)),289,X(c(-.5,1.5)),292,mute,.57)
      }
    }
    Tt(5,310,"Standardized mean difference",7.06,grey,TRUE)
  }
  # Areas, including the overlap, are proportional to the archived counts.
  lens <- function(d,a,b) {
    a^2*acos(pmin(1,pmax(-1,(d^2+a^2-b^2)/(2*d*a))))+
    b^2*acos(pmin(1,pmax(-1,(d^2+b^2-a^2)/(2*d*b))))-
    .5*sqrt(max(0,(-d+a+b)*(d+a-b)*(d-a+b)*(d+a+b)))
  }
  euler3 <- function(){
    titlep(211,175,"d","Paired eligibility",8.68)
    Tt(211,188,"Fivefold reassignment",7.04,grey)
    f <- colSums(z$slots[,-1]); a <- 39.7;b <- a*sqrt(f["oof"]/f["orig"])
    d <- uniroot(function(d)lens(d,a,b)-pi*a^2*f["kept"]/f["orig"],c(a-b+.0001,a+b-.0001),tol=1e-10)$root
    x <- 254;y <- 236.5
    pt(x,y,a,tint(blue,.25),blue,1.23)
    pt(x+d,y,b,tint(violet,.38),violet,1.29)
    th <- acos((d^2+a^2-b^2)/(2*d*a))
    ph <- acos((d^2+b^2-a^2)/(2*d*b))
    u <- seq(-th,th,length.out=141)
    v <- seq(pi-ph,pi+ph,length.out=141)
    poly(x+c(a*cos(u),d+b*cos(v)),y+c(a*sin(u),b*sin(v)),teal,white,.78)
    C(x-27,y-4,f["lost"],10.14,blue,TRUE);C(x-27,y+5.5,"lost",6.9,grey)
    C(x+14,y-4,f["kept"],10.34,white,TRUE);C(x+14,y+5.5,"shared",7.04,white,TRUE)
    pl(c(x+d+b-2.3,311,311),c(y-1,220,213),violet,.97)
    C(311,202,f["gained"],9.01,violet,TRUE)
    C(311,210.2,"new",6.84,violet,TRUE)
    L(211,283,321,283)
    for(j in 1:2){
      y <- c(292,306)[j];cl <- c(blue,violet)[j]
      pt(216,y,2.62,tint(cl,.3),cl,.93)
      Tt(223,y,c("Original","Reassigned")[j],7.08,cl,TRUE)
      R(319,y,f[c("orig","oof")][j],7.25,ink,TRUE)
    }
  }
  signmat3 <- function(){
    titlep(331,175,"e","Direction after reassignment",8.5)
    Tt(332,188,"Same 52 donors under both definitions",7.07,grey)
    for(i in 1:2){
      x <- 386+84*(i-1)
      a <- z$signs[i,]
      C(x,201,a$gene,7.96,c(rust,sea)[i],TRUE,TRUE)
      C(x+c(-14,14),212,c("+","\u2212"),8.18,ink,TRUE)
      yy <- c(230,258)
      for(j in 1:2)for(k in 1:2){
        X <- x+c(-14,14)[k];Y <- yy[j]
        val <- as.numeric(a[c("both_positive","original_positive_only","reassigned_positive_only","both_negative")][(j-1)*2+k])
        cl <- if(j==k)teal else violet
        bar(X-13.7,Y-13.7,27.4,27.4,tint(cl,.075))
        r <- sqrt(val/52)*14.8
        pt(X,Y,r,if(val>=8)cl else tint(cl,.24))
        C(X,Y,val,7.46,if(val>=8)white else cl,TRUE)
      }
      C(x,281,paste0(a$same_sign,"/52 same"),7.38,sea,TRUE)
      C(x,307,paste0(pm(a$published_common_median)," \u2192 ",pm(a$remap_median)),6.77,ink,TRUE)
    }
    C(335,244,"Original sign",6.89,grey,TRUE,rot=90)
    C(351,c(230,258),c("+","\u2212"),8.3,ink,TRUE)
    L(332,290,505,290,rule,.75)
    C(418,297.3,"Median \u0394   original \u2192 reassigned",6.9,grey)
  }
  # Paired mini-plots use the same interval axis in all eight cells.
  specs3 <- function(){
    titlep(4,331,"f","Sensitivity of the lateAD \u2212 nonAD contrast",8.72)
    pt(8,344,2.18,rust);Tt(13,344,"NAMPT",7.19,rust,TRUE,it=TRUE)
    dia(58,344,2.63,teal);Tt(63,344,"KYNU",7.19,sea,TRUE,it=TRUE)
    R(281,344,"Adjusted estimate and 95% HC3 CI",7.04,grey)
    nm <- c("Base","Inflammatory","Antiviral","Phagocytic","Paired batch","Single batch","Yield","No batch")
    for(i in 1:8){
      a <- z$fit[(i-1)*2+1:2,]
      x <- 5+69.6*((i-1)%%4); y <- if(i<5)357 else 413
      C(x+32,y,nm[i],7.07,ink,TRUE)
      C(x+32,y+9,paste0("n = ",a$n[1]),6.78,grey)
      X <- function(v)tr(v,c(-1.04,.43),c(x+3,x+62))
      for(k in c(-1,-.5,0,.4)) L(X(k),y+15,X(k),y+40,if(k==0)grey else rule,if(k==0).99 else .55,if(k==0)"32" else 1)
      for(j in 1:2){
        Y <- y+c(21,34)[j]
        cc <- c(rust,teal)[j]
        L(X(a$lo[j]),Y,X(a$hi[j]),Y,cc,1.25)
        L(X(c(a$lo[j],a$hi[j])),Y-2,X(c(a$lo[j],a$hi[j])),Y+2,cc,.99)
        if(j==1)pt(X(a$beta[j]),Y,2.45,cc,white,.61) else dia(X(a$beta[j]),Y,2.82,cc)
      }
      if(i>4)C(X(c(-1,-.5,0,.4)),y+47,c("\u22121","\u2212.5","0",".4"),6.57,grey)
    }
    L(5,404,282,404)
    C(144,473,"Difference in mean \u0394  (log\u2082 CPM)",7.1,grey,TRUE)
  }
  influence3 <- function(){
    titlep(294,331,"g","Influence of individual donors",8.73)
    Tt(295,344,"Cumulative share of HC3 variance",7.06,grey,TRUE)
    X <- function(v)tr(v,c(0,113),c(322,501))
    Y <- function(v)tr(v,c(0,1),c(399,352))
    h <- z$cum; cl <- c(rust,teal)
    bar(322,352,X(10)-322,47,"#FAEDE8")
    L(322,Y(c(0,.5,1)),501,Y(c(0,.5,1)),rule,.59)
    R(318,Y(c(0,.5,1)),c("0","50%","100%"),6.74,grey)
    L(322,399,501,352,mute,.99,"42")
    for(j in 1:2){
      v <- h[[k2[j]]]
      pl(X(0:113),Y(c(0,v)),cl[j],1.49)
      pt(X(10),Y(v[10]),2.08,cl[j],white,.73)
    }
    L(295,405,505,405,rule,.66)
    Tt(295,412,"First 10 donors",6.96,grey,TRUE)
    for(j in 1:2)C(c(396,469)[j],412,paste0(k2[j],"  ",sprintf("%.1f%%",100*h[[k2[j]]][10])),7.04,cl[j],TRUE)
    Tt(295,424,"Change after donor omission  (log\u2082 CPM)",6.99,grey,TRUE)
    MY <- function(v)tr(v,c(-.15,.092),c(458,430))
    L(322,MY(c(-.1,0,.08)),501,MY(c(-.1,0,.08)),rule,.63)
    R(318,MY(c(-.1,0,.08)),c("\u2212.10","0",".08"),6.68,grey)
    for(i in 1:2){
      v <- z$influence[z$influence$gene==k2[i],]
      u <- v$shift[match(h$id,v$id)]
      x <- X(h$rank)+c(-.33,.33)[i]
      L(x,MY(0),x,MY(u),cl[i],.8)
      pt(x,MY(u),.58,shade(cl[i],.8))
    }
    L(X(10),352,X(10),399,grey,.75,"32")
    L(X(10),429,X(10),458,grey,.79,"32")
    C(X(c(0,10,30,60,90,113)),464,c(0,10,30,60,90,113),6.74,grey)
    C(410,475,"Rank by NAMPT variance contribution",7.03,grey,TRUE)
  }
  figS3 <- function(){
    viol3();alluv3();L(306,3,306,160)
    L(4,165,506,165)
    sel3();euler3();signmat3()
    L(206,171,206,314);L(326,171,326,314)
    L(4,321,506,321)
    specs3();influence3();L(288,326,288,479)
  }



  # 5. Files for each figure and independent machine-readable extracts.
  write_table <- function(x,name,directory=audit){
    write.csv(x,file.path(directory,paste0(name,".csv")),row.names=FALSE,
              fileEncoding="UTF-8",na="NA")
  }
  publish_data <- function(){
    dat <- path_new(file.path(out,"SourceData"))
    save_panel <- function(df,tag) write_table(df,tag,dat)
    for(k in names(z))save_panel(z[[k]],data_key[k])
    write_table(do.call(rbind,lapply(prep,swarmframe)),"Plot_3d_swarm_positions")
    write_table(do.call(rbind,lapply(names(labs),donorcalc)),"Plot_3c_donor_shifts")
    write_table(bcross(),"Plot_3b_count_bands")
    write_table(rbind(a3(z,k2[1]),a3(z,k2[2])),"Plot_3a_directions")
    write_table(data.frame(label=rep(c("Original","Marker","Change"),each=4),
      do.call(rbind,lapply(c("published","marker","marker_minus_published"),commonD))),"Plot_3c_effects")
    write_table(rbind(exttab("D vs S"),exttab("H and Q vs S")),"Plot_3e_external")
    write_table(data.frame(object=names(z),filename=paste0(unname(data_key[names(z)]),".csv"),rows=vapply(z,nrow,integer(1))),"Panel_files")
    file.copy(file.path(inp,c("Panel_sources.csv","Freeze.txt")),audit)
    write_table(data.frame(figure=c("Figure3","FigureS3"),width_mm=180,height_mm=170,
         ratio="18:17",width_png=round(180*300/25.4),height_png=round(170*300/25.4),
         width_tif=round(180*600/25.4),height_tif=round(170*600/25.4),font_requested=fontname),"Dimensions")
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
  make_figures <- function(){
    verify("18:17 trim",abs(W/H-18/17)<1e-12)
    for(ext in c("pdf","png","tiff","svg")){
      export_plate("Figure3",fig3,ext)
      export_plate("FigureS3",figS3,ext)
    }
  }


  # 6. Portable Word reconstruction. The only attached template is a set
  # of OOXML text/layout parts with the two plate images removed. No
  # PowerShell, Office, Pandoc, R package or external zip program needed.
  readbytes <- function(fn) readBin(fn,"raw",n=file.size(fn))
  # Write a standard ZIP32 file using the native gzip stream's compressed
  # data and integrity trailer. This is only for the small Office package.
  make_docx <- function(base,target) {
    files <- list.files(base,recursive=TRUE,all.files=TRUE,include.dirs=FALSE)
    stopifnot(length(files)<1000,all(c("[Content_Types].xml","_rels/.rels",
                 "word/document.xml","word/media/image1.png","word/media/image2.png")%in%files))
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
  make_word <- function(){
    ws <- tempfile("word_")
    dir.create(ws)
    on.exit(unlink(ws,recursive=TRUE),add=TRUE)
    unzip(file.path(inp,"Word_layout.zip"),exdir=ws)
    md <- path_new(file.path(ws,"word","media"))
    pngs <- file.path(figs,c("Figure3_300dpi.png","FigureS3_300dpi.png"))
    verify("Word media",file.copy(pngs,file.path(md,c("image1.png","image2.png"))))
    fn <- file.path(word,"AD9_Stage6_3_v2_Result3.docx")
    make_docx(ws,fn)
    fresh <- tempfile()
    dir.create(fresh)
    on.exit(unlink(fresh,recursive=TRUE),add=TRUE)
    unzip(fn,exdir=fresh)
    ff <- list.files(ws,all.files=TRUE,recursive=TRUE)
    verify("Every Word XML part and image survives ZIP verification",
        unname(tools::md5sum(file.path(ws,ff)))==unname(tools::md5sum(file.path(fresh,ff))))
  }
  # 7. Execute without changing the user's working directory or source data.
  run <- function(){
    inp <<- use_data()
    z <<- load_data()
    reconcile(z)
    publish_data()
    make_figures()
    make_word()
    write_table(checks,"Checks")
    writeLines(capture.output(sessionInfo()),file.path(audit,"SessionInfo.txt"))
    files <- list.files(out,recursive=TRUE)
    mt <- data.frame(file=files,md5=unname(tools::md5sum(file.path(out,files))))
    write_table(mt,"Generated_files")
    cat("\nCompleted",nrow(checks),"checks. Rebuilt figures, source tables and Word document.\n",out,"\n")
    invisible(out)
  }
  inp <- NULL
  z <- NULL


  index_hash <- "95062dea11f0a667746e0313aab42b66"
  run()
})
